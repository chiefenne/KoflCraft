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
//!
//!    *A swept tail.* A sharp tail (its two sides, read over the ring's
//!    thickness, stand at less than 60°) swept back between curved cut
//!    lines gets its own layout, 21 blocks, wherever that layout fits at
//!    every station (on the made-up swept vane from a sweep of 15°; its
//!    scaled Jacobian is no worse than that of the ring and ten H blocks
//!    from there on, and from 30° clearly better with wall layers).
//!    Lines that meet
//!    both cut lines at the same `m′` cannot all stand square on a cut
//!    line that leans: the line square from the trailing edge to the cut
//!    line the tail leans away from, carried on to the other cut line's
//!    end, cuts a triangle off the passage behind the tail. So the ring
//!    ends at the trailing edge, where four blocks meet, each of the
//!    ring's two lines across there half way between its side and the
//!    wake line; the wake line runs from the edge straight down the
//!    passage and meets the outlet square; the tail's line stands square
//!    on its cut line, and from its twin at the same `m′` on the other
//!    cut line a line crosses to the ring on the vane's far side. The
//!    triangle left between the wake line, the outlet and the other cut
//!    line's end is filled by three blocks round a centre point (three
//!    quadrilaterals round a point of valence 3 fill a triangle, as in
//!    the tri-center split of this crate), below the wake line's
//!    middle; the centre point's line runs from the outlet
//!    through that point across the wake line to the cut line, and its
//!    twin crosses to the ring as well. Four blocks, two by two, lie
//!    between the wake line and the tail's cut line. Cut lines that fall
//!    along the passage get the same layout turned over. A passage
//!    whose stations do not all take it (a round tail, no room on the
//!    far side, an outlet so far behind the tail that the other cut line
//!    has passed the tail's `θ`) keeps the ring and ten H blocks.
//!
//!    *A swept nose.* Ahead of the nose the same holds turned round. The
//!    lines the two layouts above have there run from the ring to feet at
//!    the same `m′` on both cut lines: beside a nose swept back by 60°
//!    they run nearly along the vane, and the first grid folds. Where the
//!    cut lines lean by 40° or more at the nose (the mean of the
//!    stations) and the layout fits every station, the passage gets the
//!    layout of a swept nose: that of a swept tail behind the nose's
//!    feet, and ahead of them its own lines, 40 blocks in all. The
//!    nose's line stands square on both cut lines, so its foot on the
//!    second lies further up the passage than its foot on the first. A
//!    line across the passage that joins twins stands at one `m′`, and
//!    the corner it leaves with a cut line is 90° less the lean there;
//!    so the cross line, where the four blocks from the inlet end,
//!    stands up the passage from the nose, and between it and the nose's
//!    line the blocks are set off by one: the twin of the nose's foot on
//!    the first cut line is the corner of a triangle whose other two are
//!    the cross line's ends, three blocks round a centre point as behind
//!    the tail. Between the triangle and the nose's line the three lines
//!    from the ring's corners at the nose run up the passage to the
//!    triangle's third side and on through it to the cross line and the
//!    inlet; the centre point's line ends on the first cut line, the
//!    line from its twin crosses those three to a foot on the first cut
//!    line further down, and from that foot's twin and from the twin of
//!    the nose's foot a line crosses to the ring on the vane's second
//!    side. The cross line stands where the triangle's third side leaves
//!    the second cut line half way between that line and the cross line
//!    (the two blocks beside it there get the same angle): between cut
//!    lines that lean evenly the triangle has two sides alike, and where
//!    they lose their lean ahead of the nose the cross line stands where
//!    they lean less. The centre point's line ends where the first cut
//!    line turns between the triangle's corners (the mean of its points
//!    weighed by the fourth power of their distance from the straight
//!    line between the corners, each distance raised by 2 % of that
//!    line's length, so the middle where the line hardly turns). The
//!    layout needs a tail that takes the layout of a swept tail, room on the
//!    vane's second side for its two lines, and room for the cross line
//!    within the first 80 % of the way from the nose to the inlet; below
//!    40° the layout of a swept tail does as well or better with 21
//!    blocks (benchmark: research/automatic-rough-blocking.md, step 1c part 15).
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
//! turning back along the passage, and with the ring and ten H blocks the
//! cells at it lean by about the vane's sweep (a made-up vane swept back
//! by 55° is flagged by the gate with that layout, and good with the
//! layout of a swept tail, where the worst cells are those at the nose);
//! where a cut face meets the inlet or the outlet at a constant radius
//! the corner is 90° less the sweep with any layout, so no cell there
//! has a scaled Jacobian over the sweep's cosine; the inlet lies off the
//! axis, as `m′` has no end there; the vane
//! reaches from the hub to the shroud and has one section at every
//! station; the
//! nose and the tail are where the wall turns by 45° either side of the
//! point farthest up and down the passage. A vane staggered so far that
//! its nose comes near a cut line (a made-up vane of camber 50° and more)
//! leaves the lines to the inlet too little room to bend in. With wall layers
//! the first cells on the vane are thin at a sharp tail, and where the
//! smoother has to square cells that lean with a sweep it turns them: the
//! made-up vane swept back by 45° is flagged with layers when it is given
//! the ring and ten H blocks. A strongly swept vane with a round or a cut
//! off tail has no layout of its own yet, and so none for its nose
//! either: the layout of a swept nose carries that of a swept tail.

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
/// The names of the layouts in a proposal: the ring and ten H blocks, and
/// the layout of a vane swept back at a sharp tail.
pub const LAYOUT: &str = "ring_h";
pub const LAYOUT_SWEPT: &str = "ring_h_swept_tail";
/// The layout of a vane swept back at its nose and at a sharp tail.
pub const LAYOUT_SWEPT_NOSE: &str = "ring_h_swept_nose_tail";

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
/// A tail is sharp where its two sides, each read from the trailing edge
/// to its point the ring's thickness along it, stand at less than this to
/// each other (radians).
const SHARP_WEDGE: f64 = std::f64::consts::FRAC_PI_3;
/// Behind a swept tail the centre point's line meets the wake line at
/// this share of the way from the trailing edge to the outlet.
const BEHIND: f64 = 0.5;
/// Ahead of a swept nose: the shares of the way across the passage, from
/// the first cut line, at which the cross line and the triangle's third
/// side are met by the lines from the ring's corner on the first side,
/// at the leading edge and on the second side.
const ACROSS: [f64; 3] = [0.3, 0.45, 0.6];
/// The centre point's line ahead of a swept nose ends where the first
/// cut line is furthest from the straight line between the triangle's
/// corners on it; this share of that line's length is added to every
/// distance, so that a cut line that hardly turns has the end in the
/// middle.
const KNEE_FLOOR: f64 = 0.02;
/// The cross line ahead of a swept nose lies no further up the passage
/// than this share of the way from the nose's foot to the inlet.
const AHEAD: f64 = 0.8;
/// The stack takes the layout of a swept nose by itself from this lean
/// of the cut lines at the nose (radians).
const SWEPT_NOSE: f64 = 40.0 * std::f64::consts::PI / 180.0;
/// The pieces of the vane's far side between the lines of a swept tail's
/// layout are at least this share of the ring's thickness long.
const ROOM: f64 = 0.5;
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
    /// The layout; None: that of a swept tail where it fits at every
    /// station (a sharp tail swept back between curved cut lines), and
    /// the ring and ten H blocks elsewhere.
    pub layout: Option<Kind>,
}

impl Default for StackOptions {
    fn default() -> Self {
        Self {
            cells_around: 16,
            max_growth: 1.25,
            stations: 9,
            first_height: None,
            layout: None,
        }
    }
}

/// The layout of one station in its plane.
#[derive(Clone, Debug)]
pub struct Plane {
    /// The span share of the station.
    pub t: f64,
    /// Its layout, and whether it is read turned over, from the second
    /// cut line to the first (a swept tail between cut lines that fall
    /// along the passage): the section then runs clockwise, and the
    /// blocks turn the other way round.
    pub kind: Kind,
    pub turned: bool,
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
    /// The layout, and the layouts the passage can have.
    pub layout: Kind,
    pub alternatives: Vec<Kind>,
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
#[cfg(test)]
const VERTICES: usize = 26;
// the vertices the layout of a swept tail has besides: two more on the
// vane's first side and on the ring out from them, the feet of the line
// from the centre point on the two cut lines, the centre point, and the
// points where that line crosses the wake line and the line from the
// ring's corner on the second side. (It has no `TEL`, `TEU` and `O + TE`:
// its ring ends at the trailing edge, `O + TEL` out from it on the first
// side and `O + TEU` on the second.)
const XB: usize = 26;
const XC: usize = 27;
const O_XB: usize = 28;
const O_XC: usize = 29;
const B_M: usize = 30;
const T_M: usize = 31;
const CENTRE: usize = 32;
const WAKE: usize = 33;
const KNEE: usize = 34;
// the vertices the layout of a swept nose has besides: two more on the
// vane's second side and on the ring out from them (across from the
// twin of the nose's foot and from the next one up the passage); on the
// two cut lines the feet of the line across the blocks between the
// triangle and the nose's line (B_N, T_N), the ends of the cross line
// (VB, VT), the twin of the nose's foot on the second cut line and that
// foot (WB, WT) and the foot of the centre point's line and its twin
// (UB, UT); the three points between on the cross line (V_), on the
// triangle's third side (W_) and on the line across (A_); the centre
// point, and the two points where its line to the first cut line is
// crossed (STAG, KNEE_N).
const XF: usize = 35;
const XD: usize = 36;
const O_XF: usize = 37;
const O_XD: usize = 38;
const B_N: usize = 39;
const T_N: usize = 40;
const VB: usize = 41;
const VT: usize = 42;
const V_LO: usize = 43;
const V_MID: usize = 44;
const V_UP: usize = 45;
const CENTRE_N: usize = 46;
const STAG: usize = 47;
const KNEE_N: usize = 48;
const WB: usize = 49;
const WT: usize = 50;
const UB: usize = 51;
const UT: usize = 52;
const W_LO: usize = 53;
const W_MID: usize = 54;
const W_UP: usize = 55;
const A_LO: usize = 56;
const A_MID: usize = 57;
const A_UP: usize = 58;
/// The places a vertex of a layout can have.
const SLOTS: usize = 59;

/// The layouts of a station.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// The ring round the vane and ten H blocks ([`LAYOUT`]).
    RingH,
    /// The layout of a vane swept back at a sharp tail ([`LAYOUT_SWEPT`]).
    SweptTail,
    /// The layout of a vane swept back at its nose and at a sharp tail
    /// ([`LAYOUT_SWEPT_NOSE`]).
    SweptNose,
}

impl Kind {
    /// The name of the layout in a proposal.
    pub fn name(self) -> &'static str {
        match self {
            Kind::RingH => LAYOUT,
            Kind::SweptTail => LAYOUT_SWEPT,
            Kind::SweptNose => LAYOUT_SWEPT_NOSE,
        }
    }

    /// Every layout.
    pub const ALL: [Kind; 3] = [Kind::RingH, Kind::SweptTail, Kind::SweptNose];

    /// The layout of that name.
    pub fn named(name: &str) -> Option<Kind> {
        Kind::ALL.into_iter().find(|k| k.name() == name)
    }

    /// Whether the layout has the lines of a swept tail, and those of a
    /// swept nose.
    fn swept_tail(self) -> bool {
        matches!(self, Kind::SweptTail | Kind::SweptNose)
    }

    fn swept_nose(self) -> bool {
        self == Kind::SweptNose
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
    /// Behind a swept tail: along the wake line as far as the centre
    /// point's line, and the edges across the blocks from those.
    Back,
    /// Ahead of a swept nose: along the lines from the ring's corners at
    /// the nose up the passage as far as the line across them, and the
    /// edges across the blocks from those.
    Front,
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
    Class::Back,
    Class::Front,
];

/// How an edge's points are made.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Shape {
    /// The vane's section from the place of one vertex to the next's
    /// (the places of [`Layout::ring`]).
    Vane(usize, usize),
    /// The ring's outer side out from the same two.
    Outer(usize, usize),
    /// A straight line, or the line of the station's plane between the
    /// two vertices where it has one (a line that bends from the ring to
    /// the inlet, the outlet or a cut line; a piece of a cut line).
    Straight,
    /// A line along the passage between curved cut lines: as far from
    /// the first cut line all along as its two ends are.
    Along,
}

/// One edge of a layout.
#[derive(Clone, Copy, Debug)]
struct Edge {
    ends: [usize; 2],
    class: Class,
    shape: Shape,
    /// Whether the edge's length counts for the cells of its class. (The
    /// others take the count as it comes across their blocks.)
    lead: bool,
    /// With wall layers: the end the edge's first cell lies at (0 or 1)
    /// and the place in [`Layout::ring`] of the ring's line across whose
    /// last cell it carries on from.
    from_ring: Option<(usize, usize)>,
}

/// The blocks, edges and vertices of a layout, the same at every station.
#[derive(Clone, Debug)]
struct Layout {
    kind: Kind,
    /// The ring's places counter-clockwise from the leading edge: a
    /// vertex of the vane, the ring's vertex out from it, and the place
    /// of the vane's vertex in the section (`TEL` and `TEU` are the
    /// trailing edge of a sharp tail seen from its two sides).
    ring: Vec<(usize, usize, usize)>,
    edges: Vec<Edge>,
    /// The blocks, counter-clockwise in the plane but for the ring's,
    /// which come first.
    quads: Vec<[usize; 4]>,
    ring_blocks: usize,
    /// The pieces of the vane's wall.
    wall: Vec<[usize; 2]>,
    /// The pieces of the inlet, the outlet and the two cut lines.
    inlet: Vec<[usize; 2]>,
    outlet: Vec<[usize; 2]>,
    cut_first: Vec<[usize; 2]>,
    cut_second: Vec<[usize; 2]>,
    /// The places in use, rising, and each place's number among them.
    used: Vec<usize>,
    number: [usize; SLOTS],
}

impl Layout {
    fn new(kind: Kind) -> Self {
        let mut edges: Vec<Edge> = Vec::new();
        let mut add = |a: usize, b: usize, class: Class, shape: Shape, lead: bool| {
            edges.push(Edge {
                ends: [a, b],
                class,
                shape,
                lead,
                from_ring: None,
            });
        };
        let straight = Shape::Straight;
        let (ring, quads, ring_blocks, inlet, outlet, cut_first, cut_second);
        match kind {
            Kind::RingH => {
                ring = (0..6).map(|k| (k, O + k, k)).collect::<Vec<_>>();
                let side = [
                    Class::Nose,
                    Class::Side,
                    Class::Tail,
                    Class::Tail,
                    Class::Side,
                    Class::Nose,
                ];
                for (k, &class) in side.iter().enumerate() {
                    let next = (k + 1) % 6;
                    add(k, next, class, Shape::Vane(k, next), true);
                    add(O + k, O + next, class, Shape::Outer(k, next), true);
                    add(k, O + k, Class::Ring, straight, true);
                }
                for (a, b, c) in [
                    (IB, B_F, Class::In),
                    (B_F, B_B, Class::Side),
                    (B_B, EB, Class::Out),
                    (IT, T_F, Class::In),
                    (T_F, T_B, Class::Side),
                    (T_B, ET, Class::Out),
                    (IB, I_LO, Class::GapLow),
                    (I_LO, I_MID, Class::Nose),
                    (I_MID, I_UP, Class::Nose),
                    (I_UP, IT, Class::GapUp),
                    (EB, E_LO, Class::GapLow),
                    (E_LO, E_MID, Class::Tail),
                    (E_MID, E_UP, Class::Tail),
                    (E_UP, ET, Class::GapUp),
                    (I_LO, O + LOW, Class::In),
                    (I_MID, O + LE, Class::In),
                    (I_UP, O + UP, Class::In),
                    (B_F, O + LOW, Class::GapLow),
                    (T_F, O + UP, Class::GapUp),
                    (B_B, O + TEL, Class::GapLow),
                    (T_B, O + TEU, Class::GapUp),
                    (O + TEL, E_LO, Class::Out),
                    (O + TE, E_MID, Class::Out),
                    (O + TEU, E_UP, Class::Out),
                ] {
                    add(a, b, c, straight, true);
                }
                let mut q: Vec<[usize; 4]> = (0..6)
                    .map(|k| {
                        let next = (k + 1) % 6;
                        [k, next, O + next, O + k]
                    })
                    .collect();
                ring_blocks = q.len();
                q.extend([
                    [IB, B_F, O + LOW, I_LO],
                    [I_LO, O + LOW, O + LE, I_MID],
                    [I_MID, O + LE, O + UP, I_UP],
                    [I_UP, O + UP, T_F, IT],
                    [B_F, B_B, O + TEL, O + LOW],
                    [O + UP, O + TEU, T_B, T_F],
                    [B_B, EB, E_LO, O + TEL],
                    [O + TEL, E_LO, E_MID, O + TE],
                    [O + TE, E_MID, E_UP, O + TEU],
                    [O + TEU, E_UP, ET, T_B],
                ]);
                quads = q;
                inlet = vec![[IB, I_LO], [I_LO, I_MID], [I_MID, I_UP], [I_UP, IT]];
                outlet = vec![[EB, E_LO], [E_LO, E_MID], [E_MID, E_UP], [E_UP, ET]];
                cut_first = vec![[IB, B_F], [B_F, B_B], [B_B, EB]];
                cut_second = vec![[IT, T_F], [T_F, T_B], [T_B, ET]];
            }
            Kind::SweptTail => {
                let (ol, ou) = (O + TEL, O + TEU);
                ring = vec![
                    (LE, O + LE, LE),
                    (LOW, O + LOW, LOW),
                    (XB, O_XB, XB),
                    (XC, O_XC, XC),
                    (TE, ol, TEL),
                    (TE, ou, TEU),
                    (UP, O + UP, UP),
                ];
                // round the vane: the first side in three pieces, no
                // piece round the tail
                let pieces = [
                    (0, 1, Class::Nose, true),
                    (1, 2, Class::Side, true),
                    (2, 3, Class::Back, false),
                    (3, 4, Class::GapLow, false),
                    (5, 6, Class::Side, true),
                    (6, 0, Class::Nose, true),
                ];
                for (a, b, class, lead) in pieces {
                    let ((va, oa, pa), (vb, ob, pb)) = (ring[a], ring[b]);
                    add(va, vb, class, Shape::Vane(pa, pb), lead);
                    add(oa, ob, class, Shape::Outer(pa, pb), lead);
                }
                for &(v, o, _) in &ring {
                    add(v, o, Class::Ring, straight, true);
                }
                for (a, b, c, shape, lead) in [
                    // the two cut lines
                    (IB, B_F, Class::In, straight, true),
                    (B_F, B_B, Class::Side, straight, true),
                    (B_B, B_M, Class::Back, straight, false),
                    (B_M, EB, Class::GapLow, straight, false),
                    (IT, T_F, Class::In, straight, true),
                    (T_F, T_B, Class::Side, straight, true),
                    (T_B, T_M, Class::Back, straight, false),
                    (T_M, ET, Class::GapLow, straight, true),
                    // the inlet and the outlet
                    (IB, I_LO, Class::GapLow, straight, true),
                    (I_LO, I_MID, Class::Nose, straight, true),
                    (I_MID, I_UP, Class::Nose, straight, true),
                    (I_UP, IT, Class::GapUp, straight, true),
                    (EB, E_LO, Class::Back, straight, true),
                    (E_MID, E_LO, Class::Ring, straight, false),
                    (E_MID, E_UP, Class::Ring, straight, false),
                    (E_UP, ET, Class::GapUp, straight, true),
                    // from the ring to the inlet and the cut lines
                    (I_LO, O + LOW, Class::In, straight, true),
                    (I_MID, O + LE, Class::In, straight, true),
                    (I_UP, O + UP, Class::In, straight, true),
                    (B_F, O + LOW, Class::GapLow, straight, true),
                    (T_F, O + UP, Class::GapUp, straight, true),
                    (B_B, O_XB, Class::GapLow, straight, true),
                    (B_M, O_XC, Class::GapLow, straight, true),
                    (EB, ol, Class::GapLow, straight, true),
                    (T_B, ou, Class::GapUp, straight, true),
                    // behind the tail: along the wake as far as the
                    // centre point's line, that line, and on to the outlet
                    (ol, CENTRE, Class::Back, straight, true),
                    (TE, WAKE, Class::Back, straight, true),
                    (ou, KNEE, Class::Back, straight, true),
                    (WAKE, CENTRE, Class::Ring, straight, false),
                    (WAKE, KNEE, Class::Ring, straight, false),
                    (KNEE, T_M, Class::GapUp, straight, true),
                    (CENTRE, E_LO, Class::GapLow, straight, false),
                    (WAKE, E_MID, Class::GapLow, straight, false),
                    (KNEE, E_UP, Class::GapLow, straight, false),
                ] {
                    add(a, b, c, shape, lead);
                }
                let mut q: Vec<[usize; 4]> = [(0, 1), (1, 2), (2, 3), (3, 4), (5, 6), (6, 0)]
                    .into_iter()
                    .map(|(a, b)| [ring[a].0, ring[b].0, ring[b].1, ring[a].1])
                    .collect();
                ring_blocks = q.len();
                q.extend([
                    [IB, B_F, O + LOW, I_LO],
                    [I_LO, O + LOW, O + LE, I_MID],
                    [I_MID, O + LE, O + UP, I_UP],
                    [I_UP, O + UP, T_F, IT],
                    [B_F, B_B, O_XB, O + LOW],
                    [O + UP, ou, T_B, T_F],
                    [B_B, B_M, O_XC, O_XB],
                    [B_M, EB, ol, O_XC],
                    // the three blocks round the centre point
                    [ol, CENTRE, WAKE, TE],
                    [EB, E_LO, CENTRE, ol],
                    [CENTRE, E_LO, E_MID, WAKE],
                    // and the four between the wake line and the second
                    // cut line
                    [TE, WAKE, KNEE, ou],
                    [ou, KNEE, T_M, T_B],
                    [WAKE, E_MID, E_UP, KNEE],
                    [KNEE, E_UP, ET, T_M],
                ]);
                quads = q;
                inlet = vec![[IB, I_LO], [I_LO, I_MID], [I_MID, I_UP], [I_UP, IT]];
                outlet = vec![[EB, E_LO], [E_LO, E_MID], [E_MID, E_UP], [E_UP, ET]];
                cut_first = vec![[IB, B_F], [B_F, B_B], [B_B, B_M], [B_M, EB]];
                cut_second = vec![[IT, T_F], [T_F, T_B], [T_B, T_M], [T_M, ET]];
            }
            Kind::SweptNose => {
                let (ol, ou) = (O + TEL, O + TEU);
                // round the vane: the second side in three pieces ahead
                // of the nose's corner; behind, the ring of the tail's
                // layout
                ring = vec![
                    (LE, O + LE, LE),
                    (LOW, O + LOW, LOW),
                    (XB, O_XB, XB),
                    (XC, O_XC, XC),
                    (TE, ol, TEL),
                    (TE, ou, TEU),
                    (XF, O_XF, XF),
                    (XD, O_XD, XD),
                    (UP, O + UP, UP),
                ];
                let pieces = [
                    (0, 1, Class::Nose, true),
                    (1, 2, Class::Side, true),
                    (2, 3, Class::Back, false),
                    (3, 4, Class::GapLow, false),
                    (5, 6, Class::Side, true),
                    (6, 7, Class::Front, false),
                    (7, 8, Class::GapUp, false),
                    (8, 0, Class::Nose, true),
                ];
                let rings: Vec<(usize, usize)> = pieces.iter().map(|p| (p.0, p.1)).collect();
                for &(a, b, class, lead) in &pieces {
                    let ((va, oa, pa), (vb, ob, pb)) = (ring[a], ring[b]);
                    add(va, vb, class, Shape::Vane(pa, pb), lead);
                    add(oa, ob, class, Shape::Outer(pa, pb), lead);
                }
                for &(v, o, _) in &ring {
                    add(v, o, Class::Ring, straight, true);
                }
                let along = Shape::Along;
                // ahead of the nose
                for (a, b, c, shape) in [
                    // the two cut lines as far as the nose's feet
                    (IB, VB, Class::In, straight),
                    (VB, UB, Class::GapUp, straight),
                    (UB, WB, Class::Front, straight),
                    (WB, B_N, Class::GapUp, straight),
                    (B_N, B_F, Class::Front, straight),
                    (IT, VT, Class::In, straight),
                    (VT, UT, Class::GapUp, straight),
                    (UT, WT, Class::Front, straight),
                    (WT, T_N, Class::GapUp, straight),
                    (T_N, T_F, Class::Front, straight),
                    // the inlet and the cross line
                    (IB, I_LO, Class::GapLow, straight),
                    (I_LO, I_MID, Class::Nose, straight),
                    (I_MID, I_UP, Class::Nose, straight),
                    (I_UP, IT, Class::Front, straight),
                    (VB, V_LO, Class::GapLow, straight),
                    (V_LO, V_MID, Class::Nose, straight),
                    (V_MID, V_UP, Class::Nose, straight),
                    (V_UP, VT, Class::Front, straight),
                    // from the inlet to the cross line
                    (I_LO, V_LO, Class::In, along),
                    (I_MID, V_MID, Class::In, along),
                    (I_UP, V_UP, Class::In, along),
                    // the triangle's third side
                    (WB, W_LO, Class::GapLow, straight),
                    (W_LO, W_MID, Class::Nose, straight),
                    (W_MID, W_UP, Class::Nose, straight),
                    (W_UP, VT, Class::GapUp, straight),
                    // the three lines from the centre point to the
                    // triangle's sides, and the two lines across them
                    (UB, KNEE_N, Class::GapLow, straight),
                    (KNEE_N, STAG, Class::Nose, straight),
                    (STAG, CENTRE_N, Class::Nose, straight),
                    (CENTRE_N, V_UP, Class::GapUp, straight),
                    (STAG, V_MID, Class::GapUp, straight),
                    (KNEE_N, V_LO, Class::GapUp, straight),
                    (CENTRE_N, W_UP, Class::Front, straight),
                    (STAG, W_MID, Class::Front, straight),
                    (KNEE_N, W_LO, Class::Front, straight),
                    // between the triangle and the nose's line: the line
                    // across and the three lines from the ring
                    (B_N, A_LO, Class::GapLow, straight),
                    (A_LO, A_MID, Class::Nose, straight),
                    (A_MID, A_UP, Class::Nose, straight),
                    (A_UP, UT, Class::GapUp, straight),
                    (W_LO, A_LO, Class::GapUp, straight),
                    (W_MID, A_MID, Class::GapUp, straight),
                    (W_UP, A_UP, Class::GapUp, straight),
                    (A_LO, O + LOW, Class::Front, straight),
                    (A_MID, O + LE, Class::Front, straight),
                    (A_UP, O + UP, Class::Front, straight),
                    // from the ring to the cut lines
                    (B_F, O + LOW, Class::GapLow, straight),
                    (WT, O + UP, Class::GapUp, straight),
                    (T_N, O_XD, Class::GapUp, straight),
                    (T_F, O_XF, Class::GapUp, straight),
                ] {
                    add(a, b, c, shape, true);
                }
                let mut q: Vec<[usize; 4]> = rings
                    .iter()
                    .map(|&(a, b)| [ring[a].0, ring[b].0, ring[b].1, ring[a].1])
                    .collect();
                ring_blocks = q.len();
                q.extend([
                    // from the inlet to the cross line
                    [IB, VB, V_LO, I_LO],
                    [I_LO, V_LO, V_MID, I_MID],
                    [I_MID, V_MID, V_UP, I_UP],
                    [I_UP, V_UP, VT, IT],
                    // the triangle: at the cross line's foot on the first
                    // cut line,
                    [KNEE_N, V_LO, VB, UB],
                    [STAG, V_MID, V_LO, KNEE_N],
                    [CENTRE_N, V_UP, V_MID, STAG],
                    // at its corner further along the first cut line,
                    [W_LO, KNEE_N, UB, WB],
                    [W_MID, STAG, KNEE_N, W_LO],
                    [W_UP, CENTRE_N, STAG, W_MID],
                    // and at the cross line's end on the second
                    [VT, V_UP, CENTRE_N, W_UP],
                    // between the triangle and the nose's line
                    [WB, B_N, A_LO, W_LO],
                    [W_LO, A_LO, A_MID, W_MID],
                    [W_MID, A_MID, A_UP, W_UP],
                    [W_UP, A_UP, UT, VT],
                    [B_N, B_F, O + LOW, A_LO],
                    [A_LO, O + LOW, O + LE, A_MID],
                    [A_MID, O + LE, O + UP, A_UP],
                    [A_UP, O + UP, WT, UT],
                    // and the two from the second cut line to the ring
                    [T_N, WT, O + UP, O_XD],
                    [T_F, T_N, O_XD, O_XF],
                ]);
                inlet = vec![[IB, I_LO], [I_LO, I_MID], [I_MID, I_UP], [I_UP, IT]];
                // behind the nose's feet, the layout of a swept tail
                for (a, b, c, shape, lead) in [
                    (B_F, B_B, Class::Side, straight, true),
                    (B_B, B_M, Class::Back, straight, false),
                    (B_M, EB, Class::GapLow, straight, false),
                    (T_F, T_B, Class::Side, straight, true),
                    (T_B, T_M, Class::Back, straight, false),
                    (T_M, ET, Class::GapLow, straight, true),
                    (EB, E_LO, Class::Back, straight, true),
                    (E_MID, E_LO, Class::Ring, straight, false),
                    (E_MID, E_UP, Class::Ring, straight, false),
                    (E_UP, ET, Class::GapUp, straight, true),
                    (B_B, O_XB, Class::GapLow, straight, true),
                    (B_M, O_XC, Class::GapLow, straight, true),
                    (EB, ol, Class::GapLow, straight, true),
                    (T_B, ou, Class::GapUp, straight, true),
                    (ol, CENTRE, Class::Back, straight, true),
                    (TE, WAKE, Class::Back, straight, true),
                    (ou, KNEE, Class::Back, straight, true),
                    (WAKE, CENTRE, Class::Ring, straight, false),
                    (WAKE, KNEE, Class::Ring, straight, false),
                    (KNEE, T_M, Class::GapUp, straight, true),
                    (CENTRE, E_LO, Class::GapLow, straight, false),
                    (WAKE, E_MID, Class::GapLow, straight, false),
                    (KNEE, E_UP, Class::GapLow, straight, false),
                ] {
                    add(a, b, c, shape, lead);
                }
                q.extend([
                    [B_F, B_B, O_XB, O + LOW],
                    [O_XF, ou, T_B, T_F],
                    [B_B, B_M, O_XC, O_XB],
                    [B_M, EB, ol, O_XC],
                    [ol, CENTRE, WAKE, TE],
                    [EB, E_LO, CENTRE, ol],
                    [CENTRE, E_LO, E_MID, WAKE],
                    [TE, WAKE, KNEE, ou],
                    [ou, KNEE, T_M, T_B],
                    [WAKE, E_MID, E_UP, KNEE],
                    [KNEE, E_UP, ET, T_M],
                ]);
                cut_first = vec![
                    [IB, VB],
                    [VB, UB],
                    [UB, WB],
                    [WB, B_N],
                    [B_N, B_F],
                    [B_F, B_B],
                    [B_B, B_M],
                    [B_M, EB],
                ];
                cut_second = vec![
                    [IT, VT],
                    [VT, UT],
                    [UT, WT],
                    [WT, T_N],
                    [T_N, T_F],
                    [T_F, T_B],
                    [T_B, T_M],
                    [T_M, ET],
                ];
                quads = q;
                outlet = vec![[EB, E_LO], [E_LO, E_MID], [E_MID, E_UP], [E_UP, ET]];
            }
        }
        // With wall layers a line that leaves the ring's outer side for
        // the inlet, the outlet or a cut line carries on from the ring's
        // last cell at its corner.
        let outer_place = |v: usize| ring.iter().position(|r| r.1 == v);
        let on_vane = |v: usize| ring.iter().any(|r| r.0 == v);
        for e in &mut edges {
            if !matches!(e.shape, Shape::Straight) {
                continue;
            }
            let [a, b] = e.ends;
            e.from_ring = match (outer_place(a), outer_place(b)) {
                (Some(k), None) if !on_vane(b) => Some((0, k)),
                (None, Some(k)) if !on_vane(a) => Some((1, k)),
                _ => None,
            };
        }
        if kind.swept_tail() {
            // the lines behind the tail carry on from the ring's corners
            // there: along the wake from the trailing edge, and from the
            // centre point's line on as from the ring
            let first = ring.iter().position(|r| r.2 == TEL).unwrap_or(0);
            let second = first + 1;
            for e in &mut edges {
                let follows = match e.ends {
                    [TE, WAKE] => Some((0, first)),
                    [a, KNEE] if a == O + TEU => Some((0, second)),
                    [KNEE, T_M] => Some((0, second)),
                    [CENTRE, E_LO] | [WAKE, E_MID] | [KNEE, E_UP] => Some((0, first)),
                    _ => None,
                };
                if follows.is_some() {
                    e.from_ring = follows;
                }
            }
        }
        let mut used: Vec<usize> = quads.iter().flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        let mut number = [usize::MAX; SLOTS];
        for (i, &v) in used.iter().enumerate() {
            number[v] = i;
        }
        let wall = edges
            .iter()
            .filter(|e| matches!(e.shape, Shape::Vane(..)))
            .map(|e| e.ends)
            .collect();
        Self {
            kind,
            ring,
            edges,
            quads,
            ring_blocks,
            wall,
            inlet,
            outlet,
            cut_first,
            cut_second,
            used,
            number,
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
        &Layout::new(Kind::RingH),
    )
}

/// The point of the closed line `s` at the length `x` along it (`along`:
/// the length at each of its points and, last, its whole length).
fn at_arc_of(s: &[P2], along: &[f64], x: f64) -> P2 {
    let n = s.len();
    let x = x.rem_euclid(along[n]);
    let i = along.partition_point(|&a| a <= x).clamp(1, n) - 1;
    let piece = along[i + 1] - along[i];
    let f = if piece > 0.0 {
        (x - along[i]) / piece
    } else {
        0.0
    };
    lerp(s[i], s[(i + 1) % n], f)
}

/// Where the layout of a swept tail has its lines behind the tail.
struct Behind {
    /// `m′` of the feet of the tail's line and of the centre point's line
    /// on the cut lines.
    back: f64,
    mid: f64,
    /// The centre point and the point of the wake line across from it.
    centre: P2,
    wake: P2,
}

/// Where the layout of a swept nose has its lines ahead of the nose:
/// `m′` of the nose's feet on the cut lines, of the cross line and of the
/// feet of the centre point's line.
struct Ahead {
    front: f64,
    foot: f64,
    mid: f64,
    cross: f64,
    split: f64,
}

/// The layout `layout` of one station in its plane; that of a swept tail
/// or nose for cut lines that rise along the passage (the layout's blocks
/// behind the tail lie toward the second cut line, those ahead of the
/// nose toward the first).
fn plane_of(
    t: f64,
    section: Vec<P2>,
    inlet: f64,
    outlet: f64,
    pitch: f64,
    cut: Option<&CutLine>,
    layout: &Layout,
) -> Result<Plane, String> {
    let (swept, nose) = (layout.kind.swept_tail(), layout.kind.swept_nose());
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
    let at_arc = |x: f64| -> P2 { at_arc_of(&s, &along, x) };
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
    // Behind a swept tail: the tail's line stands square on the second
    // cut line, and the wake line runs from the trailing edge straight
    // down the passage, so it meets the outlet square. The triangle
    // between the wake line, the outlet and the line from the trailing
    // edge to the first cut line's end gets its centre point below the
    // wake line's point half way to the outlet (BEHIND), half way down
    // to the triangle's third side; the centre point's line runs square
    // from the outlet through that point to the wake line, and from
    // there to the second cut line, as far along it from the tail's foot
    // to its end as along the wake line.
    let behind = if swept {
        let edge = s[te];
        let back = match cut {
            Some(l) => l.nearest(edge, pitch)[0],
            None => edge[0],
        };
        let corner = [outlet, c(outlet)];
        let wake = lerp(edge, [outlet, edge[1]], BEHIND);
        let centre = lerp(wake, lerp(edge, corner, BEHIND), 0.5);
        let mid = back + (outlet - back) * BEHIND;
        // (the tail's foot on its cut line lies ahead of the tail: cut
        // lines that lean with the vane)
        if back >= edge[0] {
            return Err(format!(
                "the vane's tail at span share {t:.3} is not swept back between cut lines that lean with it, as the layout of a swept tail needs it"
            ));
        }
        Some(Behind {
            back,
            mid,
            centre,
            wake,
        })
    } else {
        None
    };
    let mut ahead: Option<Ahead> = None;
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
        // The layout of a swept tail: the tail is sharp (the ring ends
        // at the trailing edge, on either side), and the first side has
        // two vertices more, across from the feet the tail's line and
        // the centre point's line have on the first cut line.
        let mut inserts: Vec<(usize, (usize, f64))> = vec![(LOW, corners[0]), (UP, corners[3])];
        // the place along the section, between two of its points, nearest
        // to a point
        let nearest_on = |q: P2, from: usize, to: usize| -> f64 {
            (from..to)
                .map(|j| {
                    let (a, b) = (s[j], s[(j + 1) % n]);
                    let (d, w) = (sub(b, a), sub(q, a));
                    let l2 = d[0] * d[0] + d[1] * d[1];
                    let f = if l2 > 0.0 {
                        ((w[0] * d[0] + w[1] * d[1]) / l2).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    (
                        dist(q, lerp(a, b, f)),
                        along[j] + f * (along[j + 1] - along[j]),
                    )
                })
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map_or(0.0, |best| best.1)
        };
        // The layout of a swept nose: the nose's line stands square on
        // the first cut line, and the cross line ahead of the nose
        // starts where the line from the ring's corner on the second
        // side meets the second cut line square. The second side has two
        // vertices more, across from the feet the nose's line and the
        // centre point's line have on the second cut line.
        if nose {
            let Some(l) = cut else {
                return Err(format!(
                    "the cut faces are planes through the axis at span share {t:.3}: the layout of a swept nose is for cut lines that lean with the vane"
                ));
            };
            let out = |c: (usize, f64), by: f64| -> P2 {
                let (p, d) = (at_arc(at(c)), rotate(n_le, by));
                [p[0] + ring * d[0], p[1] + ring * d[1]]
            };
            let (low, up) = (out(corners[0], CORNER_TURN), out(corners[3], -CORNER_TURN));
            let front = l.nearest(low, 0.0)[0];
            let cross = l.nearest(up, pitch)[0];
            let mid = cross + (front - cross) * BEHIND;
            let xf = nearest_on([front, c(front) + pitch], te, n);
            let xd = nearest_on([mid, c(mid) + pitch], te, n);
            let room = ROOM * ring;
            let from = if swept { along[te] } else { at(corners[2]) };
            if !(xf - from >= room && xd - xf >= room && at(corners[3]) - xd >= room) {
                return Err(format!(
                    "the vane's section at span share {t:.3} has no room on its second side for the lines of a swept nose's layout"
                ));
            }
            for (slot, x) in [(XF, xf), (XD, xd)] {
                let i = along.partition_point(|&a| a <= x).clamp(1, n) - 1;
                let f = (x - along[i]) / (along[i + 1] - along[i]);
                inserts.push((slot, (i, f.clamp(CORNER_SNAP, 1.0 - CORNER_SNAP))));
            }
            // The cross line lies up the passage from the foot where the
            // triangle's third side, from the cross line's end on the
            // second cut line to the foot's twin on the first, leaves
            // that cut line half way between it and the cross line: the
            // two blocks beside it there get the same angle. Between cut
            // lines that lean evenly the triangle then has two sides
            // alike; where they lose their lean ahead of the nose the
            // cross line lies where they lean less. It keeps within the
            // first share AHEAD of the way to the inlet.
            let steps = 200;
            let step = AHEAD * (cross - inlet) / steps as f64;
            let window = 0.05 * pitch;
            let twin = [cross, l.at(cross)];
            let open = |m: f64| -> f64 {
                let lean = ((l.at(m + window) - l.at(m - window)) / (2.0 * window)).atan();
                let below = (l.at(m) + pitch - twin[1]).atan2(cross - m);
                below + 0.5 * lean - std::f64::consts::FRAC_PI_4
            };
            let Some(at_cross) = (1..=steps)
                .map(|i| cross - step * i as f64)
                .find(|&m| open(m) <= 0.0)
            else {
                return Err(format!(
                    "the vane's nose at span share {t:.3} leaves no room between the inlet and its line to the second cut face for the cross line of a swept nose's layout"
                ));
            };
            // The centre point's line ends on the first cut line where
            // that line turns between the cross line and the foot's twin:
            // at the place the line is furthest from the straight line
            // between the two, weighed so that a line that hardly turns
            // has it in the middle.
            let (from, to) = ([at_cross, l.at(at_cross)], twin);
            let chord = sub(to, from);
            let length = chord[0].hypot(chord[1]);
            let (mut sum, mut weight) = (0.0, 0.0);
            for i in 0..=steps {
                let m = at_cross + (cross - at_cross) * i as f64 / steps as f64;
                let w = sub([m, l.at(m)], from);
                let off = (w[0] * chord[1] - w[1] * chord[0]).abs() / length;
                let share = (off / length + KNEE_FLOOR).powi(4);
                sum += share * m;
                weight += share;
            }
            ahead = Some(Ahead {
                front,
                foot: cross,
                mid,
                cross: at_cross,
                split: sum / weight,
            });
        }
        if let Some(b) = &behind {
            let side = |to: f64| sub(at_arc(along[te] + to), s[te]);
            let (first, second) = (side(-ring), side(ring));
            let wedge = ((first[0] * second[0] + first[1] * second[1])
                / (first[0].hypot(first[1]) * second[0].hypot(second[1])))
            .clamp(-1.0, 1.0)
            .acos();
            if wedge.is_nan() || wedge > SHARP_WEDGE {
                return Err(format!(
                    "the vane's tail at span share {t:.3} is not sharp: the layout of a swept tail ends the ring at the trailing edge"
                ));
            }
            let xb = nearest_on([b.back, c(b.back)], 0, te);
            let xc = nearest_on([b.mid, c(b.mid)], 0, te);
            // room for the ring's blocks between them and to the ends
            let room = ROOM * ring;
            if !(xb - at(corners[0]) >= room && xc - xb >= room && along[te] - xc >= room) {
                return Err(format!(
                    "the vane's section at span share {t:.3} has no room on its first side for the lines of a swept tail's layout"
                ));
            }
            for (slot, x) in [(XB, xb), (XC, xc)] {
                let i = along.partition_point(|&a| a <= x).clamp(1, n) - 1;
                let f = (x - along[i]) / (along[i + 1] - along[i]);
                inserts.push((slot, (i, f.clamp(CORNER_SNAP, 1.0 - CORNER_SNAP))));
            }
        } else {
            inserts.extend([(TEL, corners[1]), (TEU, corners[2])]);
        }
        inserts.sort_by(|a, b| a.1.0.cmp(&b.1.0).then(a.1.1.total_cmp(&b.1.1)));
        let mut with: Vec<P2> = Vec::with_capacity(n + 6);
        let mut idx = [usize::MAX; SLOTS];
        for j in 0..n {
            if j == te {
                // a sharp tail's edge once for each of its two sides
                if swept {
                    idx[TEL] = with.len();
                    with.push(s[j]);
                    idx[TEU] = with.len();
                }
                idx[TE] = with.len();
            }
            with.push(s[j]);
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
        idx[LE] = 0;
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
    let mut normals = walls(&s, &along);
    // the ring's corners by their place in the section, the direction
    // the ring is set off along at each, and how the normals run from it
    // to the next: fanned by 45°, turned with the corners at both ends
    // (a side), or not at all (a sharp tail's edge)
    #[derive(Clone, Copy, PartialEq)]
    enum Run {
        Fan,
        Side,
        Edge,
    }
    let anchors: Vec<(usize, P2, Run)> = if swept {
        // At a sharp tail the ring ends at the edge on either side, and
        // four blocks meet there: the ring's last on each side and the
        // two either side of the wake line. The ring's line across leaves
        // the edge half way between its side and the wake line, so the
        // two blocks between them share the angle; and the normals of
        // the side turn to it from square over twice the ring's
        // thickness. A side's direction at the edge is that of the line
        // from the edge to the side's point the ring's thickness along
        // it, and so are the normals that far along the side (the wall's
        // own turn into the edge, a small round or a facet or two, would
        // turn the ring's outer side past its corner there).
        let own = |from: P2, to: P2| -> P2 {
            let d = sub(to, from);
            let l = d[0].hypot(d[1]);
            [d[1] / l, -d[0] / l]
        };
        let (first, second) = (idx[TEL], idx[TEU]);
        let square = [
            own(at_arc_of(&s, &along, along[first] - ring), s[first]),
            own(s[second], at_arc_of(&s, &along, along[second] + ring)),
        ];
        // the turn from square to half way to the wake line, which runs
        // down the passage: a side lies a quarter turn from its normal,
        // and the wake line `open` round the edge from the side
        let down = [1.0, 0.0];
        let turn_to = |a: P2, b: P2| (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1]);
        let quarter = std::f64::consts::FRAC_PI_2;
        let open = [
            turn_to(square[0], down) + quarter,
            turn_to(down, square[1]) + quarter,
        ];
        let tilt = [0.5 * open[0] - quarter, quarter - 0.5 * open[1]];
        let (n_first, n_second) = (rotate(square[0], tilt[0]), rotate(square[1], tilt[1]));
        let fade = |d: f64| (1.0 - d / (2.0 * ring)).max(0.0);
        for i in idx[LOW]..=first {
            let d = along[first] - along[i];
            if d < 2.0 * ring {
                let base = if d < ring { square[0] } else { normals[i] };
                normals[i] = rotate(base, tilt[0] * fade(d));
            }
        }
        for i in second..n {
            let d = along[i] - along[second];
            if d < 2.0 * ring {
                let base = if d < ring { square[1] } else { normals[i] };
                normals[i] = rotate(base, tilt[1] * fade(d));
            }
        }
        vec![
            (idx[LE], n_le, Run::Fan),
            (idx[LOW], rotate(n_le, CORNER_TURN), Run::Side),
            (first, n_first, Run::Edge),
            (second, n_second, Run::Side),
            (idx[UP], rotate(n_le, -CORNER_TURN), Run::Fan),
        ]
    } else {
        vec![
            (idx[LE], n_le, Run::Fan),
            (idx[LOW], rotate(n_le, CORNER_TURN), Run::Side),
            (idx[TEL], rotate(n_te, -CORNER_TURN), Run::Fan),
            (idx[TE], n_te, Run::Fan),
            (idx[TEU], rotate(n_te, CORNER_TURN), Run::Side),
            (idx[UP], rotate(n_le, -CORNER_TURN), Run::Fan),
        ]
    };
    let turn_to = |a: P2, b: P2| (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1]);
    let turns: Vec<f64> = anchors
        .iter()
        .map(|&(i, wanted, _)| turn_to(normals[i], wanted))
        .collect();
    for (k, &(a, wanted, run)) in anchors.iter().enumerate() {
        let b = anchors.get(k + 1).map_or(n, |next| next.0);
        let length = along[b] - along[a];
        for i in a + 1..b {
            let f = (along[i] - along[a]) / length;
            normals[i] = match run {
                Run::Side => rotate(
                    normals[i],
                    (1.0 - f) * turns[k] + f * turns[(k + 1) % turns.len()],
                ),
                Run::Fan => rotate(wanted, f * CORNER_TURN),
                Run::Edge => normals[i],
            };
        }
        normals[a] = wanted;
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
            // (not across a sharp tail's edge, one point for each side)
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
    for &(vane, out, place) in &layout.ring {
        v[vane] = s[idx[place]];
        v[out] = outer[idx[place]];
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
    let ends = |v: &[P2], mid: usize, sides: [usize; 2], across: P2, end: f64| -> [f64; 3] {
        let b = sides.map(|k| {
            let d = sub(v[O + k], v[O + mid]);
            d[0] * across[0] + d[1] * across[1]
        });
        let at = v[O + mid][1] - c(v[O + mid][0]) + c(end);
        [at + b[0], at, at + b[1]]
    };
    let front = match &ahead {
        None => {
            let at_inlet = ends(&v, LE, [LOW, UP], turn(n_le, -1.0), inlet);
            v[I_LO] = [inlet, at_inlet[0]];
            v[I_MID] = [inlet, at_inlet[1]];
            v[I_UP] = [inlet, at_inlet[2]];
            // the lines to the cut lines reach both at the same m′
            let front = 0.5 * (v[O + LOW][0] + v[O + UP][0]);
            v[B_F] = [front, c(front)];
            v[T_F] = [front, c(front) + pitch];
            front
        }
        // Ahead of a swept nose: the nose's line stands square on both
        // cut lines. The cut lines lean, so its foot on the second lies
        // further up the passage than its foot on the first, and the
        // twin of that foot on the first cut line is the corner of a
        // triangle whose other two are the ends of the cross line. The
        // triangle is three blocks round its centre point; between it
        // and the nose's line the three lines from the ring's corners
        // run straight to the triangle's third side, crossed by the line
        // from the twin of the foot the centre point's line has on the
        // first cut line. From the cross line to the inlet the lines
        // keep their place between the cut lines.
        Some(a) => {
            let on = |m: f64, shift: f64| [m, c(m) + shift];
            for (first, second, m) in [
                (B_F, T_F, a.front),
                (B_N, T_N, a.mid),
                (WB, WT, a.foot),
                (UB, UT, a.split),
                (VB, VT, a.cross),
            ] {
                v[first] = on(m, 0.0);
                v[second] = on(m, pitch);
            }
            let places = [
                (V_LO, W_LO, A_LO),
                (V_MID, W_MID, A_MID),
                (V_UP, W_UP, A_UP),
            ];
            for ((at_cross, at_side, across), share) in places.into_iter().zip(ACROSS) {
                v[at_cross] = lerp(v[VB], v[VT], share);
                v[at_side] = lerp(v[WB], v[VT], share);
                v[across] = lerp(v[B_N], v[UT], share);
                v[match at_cross {
                    V_LO => I_LO,
                    V_MID => I_MID,
                    _ => I_UP,
                }] = on(inlet, v[at_cross][1] - c(a.cross));
            }
            let third = |k: usize| (v[UB][k] + v[W_UP][k] + v[V_UP][k]) / 3.0;
            v[CENTRE_N] = [third(0), third(1)];
            v[KNEE_N] = lerp(v[UB], v[CENTRE_N], ACROSS[0] / ACROSS[2]);
            v[STAG] = lerp(v[UB], v[CENTRE_N], ACROSS[1] / ACROSS[2]);
            a.cross
        }
    };
    let back = match &behind {
        None => {
            let at_outlet = ends(&v, TE, [TEL, TEU], turn(n_te, 1.0), outlet);
            v[E_LO] = [outlet, at_outlet[0]];
            v[E_MID] = [outlet, at_outlet[1]];
            v[E_UP] = [outlet, at_outlet[2]];
            0.5 * (v[O + TEL][0] + v[O + TEU][0])
        }
        // Behind a swept tail: the wake line and the line from the
        // ring's corner on the second side run straight down the passage
        // to the outlet; the centre point's line runs straight from the
        // outlet through the centre point to the wake line and from
        // there, across the ring's line, to its foot on the second cut
        // line.
        Some(b) => {
            let ring_line = v[O + TEU][1];
            // (the centre point no lower than half way from the wake
            // line down to the ring's corner on the first side: the
            // block from that corner to the first cut line's end turns
            // in at a centre point below the corner, which a wide
            // triangle behind a thin ring would give)
            let level = b.centre[1].max(0.5 * (v[O + TEL][1] + b.wake[1]));
            v[CENTRE] = [b.centre[0], level];
            v[WAKE] = b.wake;
            v[B_M] = [b.mid, c(b.mid)];
            v[T_M] = [b.mid, c(b.mid) + pitch];
            v[E_LO] = [outlet, level];
            v[E_MID] = [outlet, b.wake[1]];
            v[E_UP] = [outlet, ring_line];
            // where the centre point's line crosses the ring's line
            let share = (ring_line - v[WAKE][1]) / (v[T_M][1] - v[WAKE][1]);
            v[KNEE] = lerp(v[WAKE], v[T_M], share);
            b.back
        }
    };
    v[B_B] = [back, c(back)];
    v[T_B] = [back, c(back) + pitch];
    // each line: from its corner, the direction it leaves in, its end and
    // the direction it arrives in
    let (up_passage, down_passage, down_cut, up_cut) =
        ([-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0]);
    let mut lines: Vec<(usize, P2, usize, P2)> = if nose {
        Vec::new()
    } else {
        vec![
            (O + LOW, n_le, I_LO, up_passage),
            (O + LE, n_le, I_MID, up_passage),
            (O + UP, n_le, I_UP, up_passage),
            (O + LOW, turn(n_le, 1.0), B_F, down_cut),
            (O + UP, turn(n_le, -1.0), T_F, up_cut),
        ]
    };
    if !swept {
        lines.extend([
            (O + TEL, n_te, E_LO, down_passage),
            (O + TE, n_te, E_MID, down_passage),
            (O + TEU, n_te, E_UP, down_passage),
            (O + TEL, turn(n_te, -1.0), B_B, down_cut),
            (O + TEU, turn(n_te, 1.0), T_B, up_cut),
        ]);
    }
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
    // the inlet's and the outlet's points in their order across the
    // passage, the feet on the cut lines in theirs along it
    let rising =
        |pieces: &[[usize; 2]], axis: usize| pieces.iter().all(|p| v[p[0]][axis] < v[p[1]][axis]);
    let order_ok = inlet < front
        && rising(&layout.cut_first, 0)
        && rising(&layout.cut_second, 0)
        && rising(&layout.inlet, 1)
        && rising(&layout.outlet, 1);
    if !order_ok {
        return Err(format!(
            "the blocks round the vane's section at span share {t:.3} do not fit between the inlet, the outlet and the cut faces"
        ));
    }
    let between = |pts: &[P2], from: usize, to: usize| -> Vec<P2> {
        let (a, b) = (idx[from], idx[to]);
        let end = if b == 0 { n } else { b };
        // (beside a sharp tail's edge without the points of the wall's
        // own turn into it, a small round or a facet or two much less
        // than the ring is thick: the side would leave the edge along
        // them, and not along itself)
        let near = |i: usize| {
            swept
                && [idx[TEL], idx[TEU]]
                    .iter()
                    .any(|&e| i != e && (along[i] - along[e]).abs() < 0.5 * ring)
        };
        let mut out: Vec<P2> = (a..end).filter(|&i| !near(i)).map(|i| pts[i]).collect();
        out.push(pts[b % n]);
        out
    };
    let on = |side: &[[usize; 2]], e: [usize; 2]| side.iter().any(|p| *p == e || [p[1], p[0]] == e);
    let edges: Vec<([usize; 2], Vec<P2>)> = layout
        .edges
        .iter()
        .map(|edge| {
            let e = edge.ends;
            let pts = match edge.shape {
                Shape::Vane(a, b) => between(&s, a, b),
                Shape::Outer(a, b) => between(&outer, a, b),
                Shape::Along => match cut {
                    Some(l) => {
                        let off = |k: usize| v[e[k]][1] - l.at(v[e[k]][0]);
                        (0..=BENT_POINTS)
                            .map(|i| {
                                let f = i as f64 / BENT_POINTS as f64;
                                let m = v[e[0]][0] + f * (v[e[1]][0] - v[e[0]][0]);
                                [m, l.at(m) + off(0) + f * (off(1) - off(0))]
                            })
                            .collect()
                    }
                    None => vec![v[e[0]], v[e[1]]],
                },
                Shape::Straight => {
                    // the pieces of the two cut lines follow a curved cut
                    let along = match cut {
                        Some(l) if on(&layout.cut_first, e) => Some((l, 0.0)),
                        Some(l) if on(&layout.cut_second, e) => Some((l, pitch)),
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
        kind: layout.kind,
        turned: false,
        vertices: v,
        edges,
        quads: layout.quads.clone(),
        section: s,
        ring,
        inlet,
        outlet,
        pitch,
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
        if !(if q < layout.ring_blocks {
            area < 0.0
        } else {
            area > 0.0
        }) {
            return Err(format!(
                "block {q} of the layout at span share {t:.3} turns the wrong way round"
            ));
        }
    }
    Ok(p)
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
    // The layout. A swept tail's blocks lie toward the cut line the tail
    // leans away from: the second where the cut lines rise along the
    // passage, and the first where they fall (the station's plane is then
    // read turned over, from the second cut line to the first).
    let planes_of = |kind: Kind, turned: bool| -> Result<Vec<Plane>, String> {
        let layout = Layout::new(kind);
        shares
            .iter()
            .zip(&read)
            .zip(&stations)
            .map(|((&t, (sec, cut)), st)| {
                if !turned {
                    return plane_of(
                        t,
                        sec.clone(),
                        0.0,
                        st.length(),
                        p.pitch,
                        cut.as_ref(),
                        &layout,
                    );
                }
                let over = |q: P2| [q[0], p.pitch - q[1]];
                let sec: Vec<P2> = sec.iter().map(|&q| over(q)).collect();
                let cut = cut.as_ref().map(|l| CutLine {
                    m: l.m.clone(),
                    theta: l.theta.iter().map(|a| -a).collect(),
                });
                let mut plane = plane_of(t, sec, 0.0, st.length(), p.pitch, cut.as_ref(), &layout)?;
                for q in plane
                    .vertices
                    .iter_mut()
                    .chain(plane.section.iter_mut())
                    .chain(plane.edges.iter_mut().flat_map(|e| e.1.iter_mut()))
                {
                    *q = over(*q);
                }
                plane.turned = true;
                Ok(plane)
            })
            .collect()
    };
    // (the cut lines' rise at the tail, summed over the stations)
    let rise: f64 = read
        .iter()
        .zip(&stations)
        .map(|((sec, cut), st)| {
            let Some(l) = cut else { return 0.0 };
            let tail = sec.iter().map(|q| q[0]).fold(f64::NEG_INFINITY, f64::max);
            l.at(tail) - l.at(tail - 0.02 * st.length())
        })
        .sum();
    let turned = rise < 0.0;
    let swept = planes_of(Kind::SweptTail, turned);
    let mut alternatives = vec![Kind::RingH];
    if swept.is_ok() {
        alternatives.push(Kind::SweptTail);
    }
    let nose = planes_of(Kind::SweptNose, turned);
    if nose.is_ok() {
        alternatives.push(Kind::SweptNose);
    }
    // The layout of a swept nose where the cut lines lean by SWEPT_NOSE
    // or more at the nose (the mean of the stations): below that the
    // lines the tail's layout has ahead of the nose do as well or better
    // with half the blocks.
    let lean = |planes: &[Plane]| -> f64 {
        planes
            .iter()
            .map(|p| {
                let d = sub(p.vertices[B_F], p.vertices[WB]);
                (d[1] / d[0]).abs().atan()
            })
            .sum::<f64>()
            / planes.len() as f64
    };
    let (kind, planes) = match (o.layout, swept, nose) {
        (Some(Kind::SweptTail), swept, _) => (Kind::SweptTail, swept?),
        (Some(Kind::SweptNose), _, nose) => (Kind::SweptNose, nose?),
        (None, _, Ok(planes)) if lean(&planes) >= SWEPT_NOSE => (Kind::SweptNose, planes),
        (None, Ok(planes), _) => (Kind::SweptTail, planes),
        _ => (Kind::RingH, planes_of(Kind::RingH, false)?),
    };
    let layout = Layout::new(kind);
    let nv = layout.used.len();
    let num = |v: usize| layout.number[v];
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
    for (e, edge) in list.iter().enumerate().filter(|(_, edge)| edge.lead) {
        for k in [0, k_last] {
            let l = polyline_length(&path(k, &planes[k].edges[e].1));
            longest[index(edge.class)] = longest[index(edge.class)].max(l);
        }
    }
    let mut count: Vec<usize> = longest
        .iter()
        .map(|&l| cells(l, size, [None, None], o.max_growth))
        .collect();
    // the cell across the ring at hub and shroud: the sides start from it
    // grown once
    let even_ring = count[RING_CLASS];
    let outer_cell = |k: usize| -> f64 {
        list.iter()
            .enumerate()
            .filter(|(_, edge)| edge.class == Class::Ring && edge.lead)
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
    // (the ring's lines across, in the order of its places)
    let ring_edges: Vec<usize> = (0..list.len())
        .filter(|&e| list[e].class == Class::Ring && list[e].lead)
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
    let ring_law = |length: f64| grown([vane_first, None], ring_cells, length, o.max_growth, None);
    // the ring's last cell at each of its outer corners (hub, shroud):
    // the lines that leave the ring there start from it grown once more
    let ring_last = |side_index: usize, corner: usize| -> Option<f64> {
        vane_first?;
        let e = ring_edges[corner];
        let length = length_of(side_index, e);
        let s = fractions(&ring_law(length), ring_cells, length).ok()?;
        Some((1.0 - s[ring_cells - 1]) * length * o.max_growth)
    };
    // the cell an edge starts from at the ring
    let leaving = |side_index: usize, e: usize| -> Option<(usize, f64)> {
        let (end, corner) = list[e].from_ring?;
        Some((end, ring_last(side_index, corner)?))
    };
    for (e, edge) in list.iter().enumerate().filter(|(_, edge)| edge.lead) {
        for s in 0..2 {
            if let Some((_, first)) = leaving(s, e) {
                let c = &mut count[index(edge.class)];
                *c = (*c).max(cells(
                    length_of(s, e),
                    size,
                    [Some(first), None],
                    o.max_growth,
                ));
            }
        }
    }
    let count = count;
    let class_of = |a: usize, b: usize| -> usize {
        list.iter()
            .find(|e| e.ends == [a, b] || e.ends == [b, a])
            .map_or(0, |e| index(e.class))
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
        for (e, edge) in list.iter().enumerate() {
            let class = &edge.class;
            let pts = path(k, &planes[k].edges[e].1);
            let (a, b) = (
                side_index * nv + num(edge.ends[0]),
                side_index * nv + num(edge.ends[1]),
            );
            let through = distinct(
                pts[1..pts.len() - 1].to_vec(),
                topo.vertices[a],
                topo.vertices[b],
            );
            let distribution = match class {
                // along the vane, its ring and the cut lines beside them
                Class::Side => {
                    let at = beyond[side_index];
                    if at * (count[side] as f64) < polyline_length(&pts) {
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
        let (a, b) = (v, nv + v);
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
    let quads: Vec<[usize; 4]> = layout.quads.iter().map(|q| q.map(num)).collect();
    let ring_block = |q: usize| q < layout.ring_blocks;
    let with_span = quads
        .iter()
        .enumerate()
        .map(|(q, quad)| {
            let pv = |i: usize| topo.vertices[quad[i]];
            let up: Vec3 = (0..4).fold(Vec3::ZERO, |s, i| s + topo.vertices[nv + quad[i]] - pv(i));
            let turn = (pv(2) - pv(0)).cross(pv(3) - pv(1));
            turn.dot(up) * if ring_block(q) { -1.0 } else { 1.0 }
        })
        .sum::<f64>()
        > 0.0;
    for (q, quad) in quads.iter().enumerate() {
        let q4 = if with_span != ring_block(q) {
            *quad
        } else {
            [quad[0], quad[3], quad[2], quad[1]]
        };
        let slots = layout.quads[q];
        let cells_of = |a: usize, b: usize| {
            let at = |v: usize| quad.iter().position(|x| *x == v).map_or(0, |i| slots[i]);
            count[class_of(at(a), at(b))]
        };
        topo.blocks.push(BlockSpec {
            vertices: [
                q4[0],
                q4[1],
                q4[2],
                q4[3],
                nv + q4[0],
                nv + q4[1],
                nv + q4[2],
                nv + q4[3],
            ],
            cells: [cells_of(q4[0], q4[1]), cells_of(q4[0], q4[3]), span_cells],
            domain: "fluid".into(),
        });
    }
    // the patches
    let side_face = |e: &[usize; 2]| {
        let (a, b) = (num(e[0]), num(e[1]));
        [a, b, nv + b, nv + a]
    };
    let hub_faces: Vec<[usize; 4]> = quads.clone();
    let shroud_faces: Vec<[usize; 4]> = hub_faces.iter().map(|q| q.map(|v| nv + v)).collect();
    let vane_faces: Vec<[usize; 4]> = layout.wall.iter().map(side_face).collect();
    let wall: Vec<[usize; 4]> = hub_faces
        .iter()
        .chain(&shroud_faces)
        .chain(&vane_faces)
        .copied()
        .collect();
    let faces =
        |pieces: &[[usize; 2]]| -> Vec<[usize; 4]> { pieces.iter().map(side_face).collect() };
    // (a plane read turned over has its first cut line on the second cut
    // face)
    let (on_first, on_second) = if planes[0].turned {
        (&layout.cut_second, &layout.cut_first)
    } else {
        (&layout.cut_first, &layout.cut_second)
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
            faces: faces(on_first),
        },
        PatchSpec {
            name: CUT_SECOND.into(),
            faces: faces(on_second),
        },
    ];
    let around_cells: usize = layout
        .wall
        .iter()
        .map(|e| count[class_of(e[0], e[1])])
        .sum();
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
        layout: kind,
        alternatives,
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
        stack_to(
            [-2.0, 2.0],
            points,
            triangles,
            cut_points,
            cut_triangles,
            options,
        )
    }

    /// The same with the passage's inlet and outlet at `ends` along the
    /// axis.
    fn stack_to(
        ends: [f64; 2],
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
            hub: &[[ends[0], 1.0], [ends[1], 1.0]],
            shroud: &[[ends[0], 2.0], [ends[1], 2.0]],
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

    /// A lens with sharp ends (chord 1.2 about (1, 0.5), half thickness
    /// 0.06 at mid chord, its sides parabolas), turned by `by` about its
    /// middle; `around` points round it.
    fn lens(around: usize, by: f64) -> Vec<P2> {
        let (sin, cos) = by.sin_cos();
        (0..around)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / around as f64;
                let x = 0.6 * a.cos();
                let y = 0.06 * (1.0 - (x / 0.6).powi(2)) * a.sin().signum();
                [1.0 + cos * x - sin * y, 0.5 + sin * x + cos * y]
            })
            .collect()
    }

    /// The layout of a swept tail round the lens swept back by 45°
    /// between the cut lines θ = m′ − 0.9 and that plus 0.8, from the
    /// inlet at 0.2 to the outlet at 1.65 (the line through the tail
    /// square to the cut lines meets the first one at 1.624).
    fn swept_tail_plane() -> Plane {
        let line = CutLine {
            m: vec![-1.0, 3.0],
            theta: vec![-1.9, 2.1],
        };
        plane_of(
            0.5,
            lens(96, std::f64::consts::FRAC_PI_4),
            0.2,
            1.65,
            0.8,
            Some(&line),
            &Layout::new(Kind::SweptTail),
        )
        .unwrap()
    }

    // Invariant: in every layout the two edges across a block from each
    // other carry one cell count (they are of one class), every side of a
    // block is an edge of the layout, and an edge lies between two blocks
    // or on the vane, the inlet, the outlet or a cut line, each of which
    // is covered once. Breaks if a line of the swept tail's or the swept
    // nose's layout is given the class of the line beside it (the grid
    // then does not conform across the block, which the stack's tests
    // would only show as a build error) or a block is left out behind
    // the tail or ahead of the nose.
    #[test]
    fn across_a_block_of_a_layout_the_edges_carry_one_cell_count() {
        for (kind, blocks) in [
            (Kind::RingH, 16),
            (Kind::SweptTail, 21),
            (Kind::SweptNose, 40),
        ] {
            let l = Layout::new(kind);
            assert_eq!(l.quads.len(), blocks);
            let find = |a: usize, b: usize| {
                l.edges
                    .iter()
                    .position(|e| e.ends == [a, b] || e.ends == [b, a])
                    .unwrap_or_else(|| panic!("{kind:?}: no edge {a}-{b}"))
            };
            let mut uses = vec![0; l.edges.len()];
            for q in &l.quads {
                let e: Vec<usize> = (0..4).map(|c| find(q[c], q[(c + 1) % 4])).collect();
                for &i in &e {
                    uses[i] += 1;
                }
                for c in 0..2 {
                    assert_eq!(
                        l.edges[e[c]].class,
                        l.edges[e[c + 2]].class,
                        "{kind:?}: block {q:?}"
                    );
                }
            }
            let rim: Vec<[usize; 2]> = [&l.wall, &l.inlet, &l.outlet, &l.cut_first, &l.cut_second]
                .into_iter()
                .flatten()
                .copied()
                .collect();
            for (i, e) in l.edges.iter().enumerate() {
                let on_rim = rim.iter().filter(|r| find(r[0], r[1]) == i).count();
                assert_eq!(uses[i] + on_rim, 2, "{kind:?}: edge {:?}", e.ends);
            }
        }
    }

    // Invariant: behind a sharp tail swept back by 45° the layout has the
    // tail's line square on the second cut line, the feet of its lines at
    // the same m′ on both cut lines, the wake line straight down the
    // passage (square to the outlet), and the ring's two lines across at
    // the trailing edge half way between their sides and the wake line:
    // 45°, the sweep, further apart from the wake line on the second side
    // than on the first. Its 21 blocks turn one way each (the layout
    // checks that). Breaks if the tail's foot is set at the tail's own m′
    // (the line then leans by the sweep, as the ring and ten H blocks
    // have it), if the feet of one cut line are set off from the other's
    // (no periodic pair), or if the ring's lines leave the edge square to
    // the sides (90° less twice the lens's half angle apart from each
    // other's mirror: the block between the first side's and the wake
    // line is then squeezed to 35°); the stack's tests see the grid, not
    // where the lines lie.
    #[test]
    fn a_sharp_swept_tail_gets_square_feet_and_a_wake_line_square_to_the_outlet() {
        let p = swept_tail_plane();
        let v = &p.vertices;
        assert_eq!(p.kind, Kind::SweptTail);
        assert_eq!(p.quads.len(), 21);
        // the tail's line: square on the cut line, which runs along (1, 1)
        let line = sub(v[T_B], v[TE]);
        assert!((line[0] + line[1]).abs() < 1e-9, "{line:?}");
        assert!((v[T_B][1] - (v[T_B][0] - 0.9 + 0.8)).abs() < 1e-12);
        for (first, second) in [(B_F, T_F), (B_B, T_B), (B_M, T_M), (EB, ET)] {
            assert_eq!(v[first][0], v[second][0]);
            assert!((v[second][1] - v[first][1] - 0.8).abs() < 1e-12);
        }
        // the wake line and the line from the ring's corner beside it
        assert_eq!(v[E_MID], [1.65, v[TE][1]]);
        assert_eq!(v[WAKE][1], v[TE][1]);
        assert_eq!(v[E_UP], [1.65, v[O + TEU][1]]);
        assert!((v[KNEE][1] - v[O + TEU][1]).abs() < 1e-12);
        // the centre point's line: half way along the wake line, and as
        // far along the second cut line from the tail's foot to its end
        assert!((v[WAKE][0] - 0.5 * (v[TE][0] + 1.65)).abs() < 1e-12);
        assert!((v[T_M][0] - 0.5 * (v[T_B][0] + 1.65)).abs() < 1e-12);
        assert_eq!(v[E_LO], [1.65, v[CENTRE][1]]);
        // the ring's lines across at the edge, from the wake line's
        // direction: counter-clockwise on the second side, clockwise on
        // the first
        let angle = |to: usize| {
            let d = sub(v[to], v[TE]);
            d[1].atan2(d[0]).abs().to_degrees()
        };
        let (first, second) = (angle(O + TEL), angle(O + TEU));
        assert!((second - first - 45.0).abs() < 1e-6, "{first} {second}");
        assert!(first > 55.0 && second < 115.0, "{first} {second}");
        for o in [O + TEL, O + TEU] {
            assert!((dist(v[o], v[TE]) - p.ring).abs() < 1e-12);
        }
    }

    // Invariant: the layout of a swept tail is for a sharp tail: the
    // ellipse of the other tests, whose tail is round at the ring's
    // thickness (its two sides 100° apart there), is refused by name.
    // Breaks if the tail's sharpness is not asked for (the ring would end
    // at a round tail's edge, its lines across leaving the wall at 40°);
    // the lens is sharp.
    #[test]
    fn the_layout_of_a_swept_tail_is_refused_at_a_round_tail() {
        let line = CutLine {
            m: vec![-1.0, 3.0],
            theta: vec![-1.9, 2.1],
        };
        let (sin, cos) = std::f64::consts::FRAC_PI_4.sin_cos();
        let ellipse: Vec<P2> = bow(96, 0.0, false)
            .iter()
            .map(|q| {
                let (x, y) = (q[0] - 1.0, q[1] - 0.5);
                [1.0 + cos * x - sin * y, 0.5 + sin * x + cos * y]
            })
            .collect();
        let why = plane_of(
            0.5,
            ellipse,
            0.2,
            1.65,
            0.8,
            Some(&line),
            &Layout::new(Kind::SweptTail),
        )
        .unwrap_err();
        assert!(why.contains("is not sharp"), "{why}");
    }

    // Invariant: the layout of a swept tail is for cut lines that lean
    // with the vane: the lens turned by 45° between cut lines that run
    // straight down the passage (planes through the axis) is refused by
    // name, though its far side has room for the layout's lines. Breaks
    // if the tail's foot may lie at the tail's own m′ (the layout is then
    // laid behind a staggered vane between plane cut faces, where no
    // triangle is cut off and no test part has measured it); the tests
    // above have cut lines that lean.
    #[test]
    fn the_layout_of_a_swept_tail_is_refused_between_cut_lines_that_do_not_lean() {
        let why = plane_of(
            0.5,
            lens(96, std::f64::consts::FRAC_PI_4),
            0.2,
            1.65,
            1.6,
            None,
            &Layout::new(Kind::SweptTail),
        )
        .unwrap_err();
        assert!(why.contains("is not swept back between cut lines"), "{why}");
    }

    /// A vane with sharp ends (the section of [`lens`], chord 1.2 along
    /// the axis, half thickness 0.06 rad) swept round the axis by `sweep`
    /// rad per unit of m′ = z / r (the same lean at every station), and
    /// the first cut face of a passage cut along it from z = −0.9 to 0.9.
    fn sharp_swept(sweep: f64) -> (Mesh, Mesh) {
        let grid = |rows: usize, columns: usize, wrap: bool, at: &dyn Fn(f64, usize) -> Vec3| {
            let across = if wrap { columns } else { columns + 1 };
            let mut points = Vec::new();
            for m in 0..=rows {
                let r = 1.0 + m as f64 / rows as f64;
                points.extend((0..across).map(|i| at(r, i)));
            }
            let mut triangles = Vec::new();
            for m in 0..rows {
                for i in 0..columns {
                    let (p, q) = (m * across + i, m * across + (i + 1) % across);
                    triangles.push([p, q, q + across]);
                    triangles.push([p, q + across, p + across]);
                }
            }
            (points, triangles)
        };
        let vane = grid(10, 96, true, &|r, i| {
            let a = std::f64::consts::TAU * i as f64 / 96.0;
            let z = 0.6 * a.cos();
            let theta = std::f64::consts::FRAC_PI_8
                + sweep * z / r
                + 0.06 * (1.0 - (z / 0.6).powi(2)) * a.sin().signum();
            Vec3::new(r * theta.cos(), r * theta.sin(), z)
        });
        let cut = grid(2, 36, false, &|r, j| {
            let z = -0.9 + 0.05 * j as f64;
            let theta = sweep * z / r;
            Vec3::new(r * theta.cos(), r * theta.sin(), z)
        });
        (vane, cut)
    }

    // Invariant: a passage whose vane has a sharp tail swept back between
    // curved cut faces (0.9 rad per unit of m′: 42°), with its inlet and
    // outlet close to the vane, is stacked with the layout of a swept
    // tail: 21 blocks without a folded cell whose cut faces match node
    // for node when turned. Chosen by name the ring and ten H blocks
    // stack it too, and both are named as its layouts. With the outlet
    // far behind the tail (the first cut line has passed the tail's θ
    // there: no triangle is left to fill) it keeps the ring and ten H
    // blocks. Breaks if the layout is not taken by itself, if a block
    // behind the tail is wound inside out or its edges are given cell
    // counts that do not conform, if the centre point lies half way down
    // the triangle whatever the ring's thickness (at the shroud, where
    // the triangle is wide, it then lies below the ring's corner and the
    // block from that corner to the first cut line's end turns in: no
    // right-handed block), or if the layout is taken wherever the cut
    // lines lean (far outlet: blocks behind the tail fold); the plane's
    // test sees one station with the outlet close by.
    #[test]
    fn a_sharp_swept_tail_is_stacked_with_its_own_layout() {
        let ((points, triangles), (cut_points, cut_triangles)) = sharp_swept(0.9);
        let stacked = |outlet: f64, layout: Option<Kind>| {
            stack_to(
                [-0.9, outlet],
                &points,
                &triangles,
                &cut_points,
                &cut_triangles,
                &StackOptions {
                    layout,
                    ..StackOptions::default()
                },
            )
        };
        let s = stacked(0.9, None);
        assert_eq!(s.layout, Kind::SweptTail);
        assert_eq!(s.alternatives, [Kind::RingH, Kind::SweptTail]);
        assert_eq!(s.topology.blocks.len(), 21);
        assert_eq!(s.vane_faces.len(), 6);
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0, "{q:?}");
        let worst = cut_faces_apart(&s, &g);
        assert!(worst < 1e-9, "{worst}");
        let chosen = stacked(0.9, Some(Kind::RingH));
        assert_eq!(chosen.layout, Kind::RingH);
        assert_eq!(chosen.topology.blocks.len(), 16);
        let far = stacked(2.0, None);
        assert_eq!(far.layout, Kind::RingH);
        assert_eq!(far.alternatives, [Kind::RingH]);
    }

    // Invariant: a tail swept the other way (the cut faces fall along
    // the passage) gets the same layout turned over: the mirror image of
    // the passage has the mirror image of every vertex of the hub
    // station's layout, its blocks behind the tail toward the first cut
    // line, and its cut faces still match when turned. Breaks if the
    // blocks behind the tail are laid toward the second cut line
    // whichever way the tail is swept (no layout: the tail's foot on
    // that line lies behind the outlet) or if the turned-over plane
    // keeps its cut lines' names (the two cut patches swapped: no
    // periodic pair); the other tests sweep the tail one way.
    #[test]
    fn a_tail_swept_the_other_way_gets_the_layout_turned_over() {
        let stacked = |sweep: f64| {
            let ((points, triangles), (cut_points, cut_triangles)) = sharp_swept(sweep);
            stack_to(
                [-0.9, 0.9],
                &points,
                &triangles,
                &cut_points,
                &cut_triangles,
                &StackOptions::default(),
            )
        };
        // (the lens is its own mirror image: the passage swept by −0.9
        // is the mirror image of the one swept by 0.9)
        let (home, s) = (stacked(0.9), stacked(-0.9));
        assert_eq!(s.layout, Kind::SweptTail);
        assert!(s.planes[0].turned && !home.planes[0].turned);
        for &v in &Layout::new(Kind::SweptTail).used {
            let (a, b) = (home.planes[0].vertices[v], s.planes[0].vertices[v]);
            let apart = (b[0] - a[0]).hypot(b[1] - (std::f64::consts::FRAC_PI_4 - a[1]));
            assert!(apart < 1e-6, "vertex {v}: {a:?} {b:?}");
        }
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0, "{q:?}");
        let worst = cut_faces_apart(&s, &g);
        assert!(worst < 1e-9, "{worst}");
    }

    /// The layout of a swept nose round the lens swept back by 45° from
    /// the inlet at −1.4 to the outlet at 1.65, between the first cut
    /// line `line` and that plus 0.8.
    fn swept_nose_plane(line: &CutLine) -> Plane {
        plane_of(
            0.5,
            lens(96, std::f64::consts::FRAC_PI_4),
            -1.4,
            1.65,
            0.8,
            Some(line),
            &Layout::new(Kind::SweptNose),
        )
        .unwrap()
    }

    // Invariant: ahead of a nose swept back by 45° between cut lines that
    // lean with it all the way (θ = m′ − 0.9 and that plus 0.8) the
    // layout has the nose's line square on both cut lines, its foot on
    // the second further up the passage than its foot on the first; the
    // twin of that foot on the first cut line, the foot of the centre
    // point's line and the cross line's ends at the same m′ on both cut
    // lines; the cross line as far up the first cut line from that twin
    // as it is long (the triangle has two sides alike, 0.8), the centre
    // point's line ending half way; and the lines to the second side of
    // the vane at its points nearest their feet. Its 40 blocks turn one
    // way each (the layout checks that). Breaks if the nose's feet are
    // set at one m′ (the lines then lean by the sweep, as the tail's
    // layout has them ahead of the nose), if the feet of one cut line
    // are set off from the other's (no periodic pair), or if the cross
    // line stands at the foot's twin (no triangle: the corner between
    // the cross line and the first cut line is 90° less the sweep); the
    // stack's test sees the grid, not where the lines lie.
    #[test]
    fn a_swept_nose_gets_a_line_square_on_both_cut_lines_and_a_cross_line_up_the_passage() {
        let p = swept_nose_plane(&CutLine {
            m: vec![-3.0, 3.0],
            theta: vec![-3.9, 2.1],
        });
        let v = &p.vertices;
        assert_eq!(p.kind, Kind::SweptNose);
        assert_eq!(p.quads.len(), 40);
        // the nose's line: square on the cut lines, which run along (1, 1)
        for (foot, corner) in [(B_F, O + LOW), (WT, O + UP)] {
            let line = sub(v[foot], v[corner]);
            assert!((line[0] + line[1]).abs() < 1e-9, "{line:?}");
        }
        assert!(v[WT][0] < v[LE][0] && v[LE][0] < v[B_F][0]);
        for (first, second) in [
            (IB, IT),
            (VB, VT),
            (UB, UT),
            (WB, WT),
            (B_N, T_N),
            (B_F, T_F),
        ] {
            assert_eq!(v[first][0], v[second][0]);
            assert!((v[second][1] - v[first][1] - 0.8).abs() < 1e-12);
            assert!((v[first][1] - (v[first][0] - 0.9)).abs() < 1e-12);
        }
        // the triangle: the cross line, and the first cut line from its
        // foot to the twin of the nose's foot (the cross line's place is
        // looked for in steps of 0.005)
        assert!(
            (dist(v[VB], v[WB]) - 0.8).abs() < 0.01,
            "{:?} {:?}",
            v[VB],
            v[WB]
        );
        assert!(dist(v[UB], lerp(v[VB], v[WB], 0.5)) < 1e-9);
        assert!((v[B_N][0] - 0.5 * (v[WB][0] + v[B_F][0])).abs() < 1e-12);
        for (at, share) in [(V_LO, ACROSS[0]), (V_MID, ACROSS[1]), (V_UP, ACROSS[2])] {
            assert!(dist(v[at], lerp(v[VB], v[VT], share)) < 1e-12);
        }
        for (foot, on_vane) in [(T_F, XF), (T_N, XD)] {
            let nearest = p
                .section
                .iter()
                .map(|q| dist(*q, v[foot]))
                .fold(f64::INFINITY, f64::min);
            assert!(dist(v[on_vane], v[foot]) <= nearest + 1e-5);
        }
    }

    // Invariant: the layout of a swept nose is refused where the two
    // lines that cross to the vane's second side have no room there (the
    // same lens in a wide passage, between the cut lines θ = m′ − 2.3
    // and that plus 2.0: the nose's foot on the first cut line lies down
    // the passage beside the tail, and the points of the second side
    // nearest the twins of the feet lie at the trailing edge). Breaks if
    // the room is not asked for: the layout is then laid out with those
    // lines less than half a ring thickness apart or from the tail's
    // edge, and the stack's check of the blocks is left to find it. The
    // passages of the other tests are narrow beside their vanes.
    #[test]
    fn the_layout_of_a_swept_nose_is_refused_without_room_on_the_second_side() {
        let line = CutLine {
            m: vec![-3.0, 4.0],
            theta: vec![-5.3, 1.7],
        };
        let why = plane_of(
            0.5,
            lens(96, std::f64::consts::FRAC_PI_4),
            -1.4,
            3.0,
            2.0,
            Some(&line),
            &Layout::new(Kind::SweptNose),
        )
        .unwrap_err();
        assert!(why.contains("no room on its second side"), "{why}");
    }

    // Invariant: between cut lines that lose their lean ahead of the nose
    // at once (they lie along the passage up to m′ = 0 and lean by 45°
    // from there) the cross line stands ahead of the turn, where the
    // triangle's third side leaves the second cut line half way between
    // it and the cross line (45° here: 0.454 ahead of the twin of the
    // nose's foot), and the centre point's line ends nearer the turn of
    // the first cut line than the middle of the triangle's side. Breaks
    // if the cross line is set by the length of the first cut line alone
    // (0.8 from the twin: it stands 0.4 ahead of the turn and the third
    // side leaves the second cut line at 35°, the block beside it thin),
    // or if the centre point's line ends half way (0.07 from the turn:
    // the turn of 45° then lies inside one block's side and the corner
    // of the second cut line across from it inside another's); the test
    // above has cut lines without a turn.
    #[test]
    fn the_cross_line_ahead_of_a_swept_nose_stands_where_the_cut_lines_lean_less() {
        let p = swept_nose_plane(&CutLine {
            m: vec![-3.0, 0.0, 3.0],
            theta: vec![-0.9, -0.9, 2.1],
        });
        let v = &p.vertices;
        assert!(v[VB][0] < 0.0 && v[VB][1] == -0.9, "{:?}", v[VB]);
        let third = sub(v[WB], v[VT]);
        let below = (-third[1]).atan2(third[0]).to_degrees();
        assert!((below - 45.0).abs() < 1.0, "{below}");
        assert!((v[WB][0] - v[VB][0] - 0.454).abs() < 0.01, "{:?}", v[VB]);
        let middle = 0.5 * (v[VB][0] + v[WB][0]);
        assert!(
            v[UB][0].abs() < 0.06 && v[UB][0] < middle - 0.05,
            "{:?}",
            v[UB]
        );
        assert_eq!(v[UB][0], v[UT][0]);
    }

    // Invariant: a passage whose vane has a nose swept back between
    // curved cut faces with room ahead of it (the lens of the tests
    // above, the inlet at z = −3.5) is stacked with the layout of a swept
    // nose from 40° of lean at the nose (0.9 rad per unit of m′: 42°): 40
    // blocks without a folded cell whose cut faces match node for node
    // when turned, eight faces on the vane; the two plainer layouts are
    // named as its others. At 35° (0.7) it keeps the layout of a swept
    // tail by itself and takes that of a swept nose by name; with the
    // inlet close to the nose (z = −0.9) it cannot have it. Breaks if a
    // block ahead of the nose is wound inside out or its edges are given
    // cell counts that do not conform, if the layout is taken wherever
    // it fits (below 40° the tail's layout does as well with half the
    // blocks) or never by itself, or if it is laid out without room for
    // the cross line (squeezed against the inlet: a sliver of a
    // triangle); the plane's tests see one station.
    #[test]
    fn a_swept_nose_is_stacked_with_its_own_layout_from_40_degrees() {
        let stacked = |sweep: f64, inlet: f64, layout: Option<Kind>| {
            let ((points, triangles), (cut_points, cut_triangles)) = sharp_swept(sweep);
            stack_to(
                [inlet, 0.9],
                &points,
                &triangles,
                &cut_points,
                &cut_triangles,
                &StackOptions {
                    layout,
                    ..StackOptions::default()
                },
            )
        };
        let all = [Kind::RingH, Kind::SweptTail, Kind::SweptNose];
        let s = stacked(0.9, -3.5, None);
        assert_eq!(s.layout, Kind::SweptNose);
        assert_eq!(s.alternatives, all);
        assert_eq!(s.topology.blocks.len(), 40);
        assert_eq!(s.vane_faces.len(), 8);
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0, "{q:?}");
        let worst = cut_faces_apart(&s, &g);
        assert!(worst < 1e-9, "{worst}");
        let below = stacked(0.7, -3.5, None);
        assert_eq!(below.layout, Kind::SweptTail);
        assert_eq!(below.alternatives, all);
        let chosen = stacked(0.7, -3.5, Some(Kind::SweptNose));
        assert_eq!(chosen.layout, Kind::SweptNose);
        assert_eq!(chosen.topology.blocks.len(), 40);
        let near = stacked(0.9, -0.9, None);
        assert_eq!(near.layout, Kind::SweptTail);
        assert_eq!(near.alternatives, [Kind::RingH, Kind::SweptTail]);
        let ((points, triangles), (cut_points, cut_triangles)) = sharp_swept(0.9);
        let why = stack(
            &Passage {
                origin: Vec3::ZERO,
                axis: Vec3::new(0.0, 0.0, 1.0),
                start: Vec3::new(1.0, 0.0, 0.0),
                pitch: std::f64::consts::FRAC_PI_4,
                hub: &[[-0.9, 1.0], [0.9, 1.0]],
                shroud: &[[-0.9, 2.0], [0.9, 2.0]],
                vane_points: &points,
                vane_triangles: &triangles,
                cut_points: &cut_points,
                cut_triangles: &cut_triangles,
            },
            &StackOptions {
                layout: Some(Kind::SweptNose),
                ..StackOptions::default()
            },
        )
        .err()
        .unwrap_or_default();
        assert!(why.contains("leaves no room between the inlet"), "{why}");
    }
}
