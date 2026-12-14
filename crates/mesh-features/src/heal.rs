//! Heal: what is broken in a triangle soup, before it is a [`Surface`]
//! (PM-14 to PM-20 of MurmelCraft, the hand-over of 2026-12-11).
//!
//! [`check`] takes the points and triangles as they are read from a file,
//! borrowed: open, non-manifold, unwelded or inward input is welcome
//! ([`Surface::new`] refuses some of it). It returns one [`HealReport`]
//! with one list per check; every [`HealItem`] says what and where it is,
//! the repair it gets by default and whether it stops the mesh, in a code
//! with the numbers that fill it ([`HealItem::words`]).
//!
//! The repairs are separate calls in [`crate::repair`].
//!
//! Methods (clean-room from the publications, `research/heal.md`):
//! points closer than the weld tolerance are joined on a uniform grid
//! (the vertex clustering of Rossignac and Borrel 1993, with a union-find
//! so a chain of near points is one place); edges are sorted by their two
//! points to find borders, inconsistent pairs and non-manifold edges
//! (as in the half-edge build of Botsch, Kobbelt, Pauly, Alliez and Lévy,
//! "Polygon Mesh Processing", 2010, chapter 2); triangles are oriented
//! by a breadth-first walk across manifold edges, and a closed shell is
//! inward when its volume sign disagrees with the parity of the shells
//! around it (Jacobson, Kavan and Sorkine-Hornung 2013 use the same
//! nesting rule in the generalized winding number).

use crate::bvh::Bvh;
use crate::surface::{NONE, Point, add, cross, dot, norm, scale, sub};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fmt;
use std::sync::atomic::{AtomicBool, Ordering};

/// The kinds of heal item, in the order of the report's lists.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HealKind {
    /// Points closer than the weld tolerance, but not equal.
    NearPoints,
    /// Triangles on the same three points as another.
    DuplicateTriangles,
    /// Triangles with no area (two corners on one point, or flat).
    ZeroArea,
    /// Triangles with an edge far shorter than the cell size.
    Needles,
    /// Neighbours wound against each other.
    Winding,
    /// A closed shell whose normals point to the wrong side.
    InwardShell,
    /// A closed loop of open edges.
    Hole,
    /// A chain of open edges that does not close.
    OpenBorder,
    /// Edges of more than two triangles.
    NonManifold,
    /// An open sheet hanging on non-manifold edges.
    Fin,
    /// A piece that touches no other.
    LoosePiece,
    /// Triangles that cross each other.
    SelfIntersection,
    /// A patch or opening that is almost, but not exactly, flat.
    AlmostPlanar,
    // STEP models (feature `step`, from `mesh_step::check`):
    /// An edge of a solid that only one CAD face uses.
    UnsharedEdge,
    /// Two edges of different CAD faces that lie on each other but are not
    /// one edge in the file.
    UnmatchedEdges,
    /// A CAD edge of more than two faces.
    NonManifoldEdge,
    /// A CAD edge farther from its face than the file's uncertainty.
    EdgeGap,
    /// A CAD face narrower than the cell size.
    SliverFace,
    /// A CAD edge shorter than a tenth of the cell size.
    TinyEdge,
    /// A solid whose faces do not close.
    OpenShell,
    /// A CAD face the tessellation could not mesh in its parameter plane.
    FaceNotMeshed,
    /// Something the STEP reader skipped.
    StepSkipped,
}

impl HealKind {
    pub const ALL: [HealKind; 22] = [
        Self::NearPoints,
        Self::DuplicateTriangles,
        Self::ZeroArea,
        Self::Needles,
        Self::Winding,
        Self::InwardShell,
        Self::Hole,
        Self::OpenBorder,
        Self::NonManifold,
        Self::Fin,
        Self::LoosePiece,
        Self::SelfIntersection,
        Self::AlmostPlanar,
        Self::UnsharedEdge,
        Self::UnmatchedEdges,
        Self::NonManifoldEdge,
        Self::EdgeGap,
        Self::SliverFace,
        Self::TinyEdge,
        Self::OpenShell,
        Self::FaceNotMeshed,
        Self::StepSkipped,
    ];

    /// A stable code; MurmelCraft shows the words of [`HealItem::words`].
    pub fn code(self) -> &'static str {
        match self {
            Self::NearPoints => "HEAL01",
            Self::DuplicateTriangles => "HEAL02",
            Self::ZeroArea => "HEAL03",
            Self::Needles => "HEAL04",
            Self::Winding => "HEAL05",
            Self::InwardShell => "HEAL06",
            Self::Hole => "HEAL07",
            Self::OpenBorder => "HEAL08",
            Self::NonManifold => "HEAL09",
            Self::Fin => "HEAL10",
            Self::LoosePiece => "HEAL11",
            Self::SelfIntersection => "HEAL12",
            Self::AlmostPlanar => "HEAL13",
            Self::UnsharedEdge => "HEAL14",
            Self::UnmatchedEdges => "HEAL15",
            Self::NonManifoldEdge => "HEAL16",
            Self::EdgeGap => "HEAL17",
            Self::SliverFace => "HEAL18",
            Self::TinyEdge => "HEAL19",
            Self::OpenShell => "HEAL20",
            Self::FaceNotMeshed => "HEAL21",
            Self::StepSkipped => "HEAL22",
        }
    }
}

/// How a hole is filled.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Fill {
    /// Flat cap triangles on the loop's best plane (an opening).
    Flat,
    /// Cap triangles that continue the walls around (a patch of surface).
    Smooth,
}

/// A repair (the calls of [`crate::repair`]), or none.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "repair")]
pub enum Repair {
    Weld {
        tol: f64,
    },
    Remove,
    Flip,
    OrientOutward,
    FillHole {
        fill: Fill,
    },
    SplitNonManifold,
    RemoveFin,
    RemovePieces,
    Flatten,
    RepairIntersections,
    /// Make two CAD edges that lie on each other one edge
    /// (`mesh_step::check::match_edges`, STEP models).
    MatchEdges,
    /// Leave it: it does no harm to the mesh.
    Keep,
    /// No automatic repair: a person fixes it in the CAD model.
    ByHand,
}

/// One thing the checks found.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HealItem {
    /// Its number in the report, from 1, in the order of the lists.
    pub number: u32,
    pub kind: HealKind,
    /// Its size: a distance, a length or an area, by kind (see `words`).
    pub size: f64,
    /// The cell size it is judged against.
    pub cell_size: f64,
    /// Where it is: a point on it and its box.
    pub at: Point,
    pub bounds: [Point; 2],
    /// Its triangles and points, numbered as in the input.
    pub triangles: Vec<u32>,
    pub points: Vec<u32>,
    /// Its lines: edges as their two input points.
    pub edges: Vec<[u32; 2]>,
    pub default_option: Repair,
    /// The option a person took; none until then.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub option: Option<Repair>,
    pub stops_mesh: bool,
    /// The numbers that fill the words of its code.
    pub numbers: Vec<f64>,
    /// The CAD faces and edges it lies on (STEP models).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cad_face: Vec<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cad_edge: Vec<u32>,
}

impl HealItem {
    pub fn code(&self) -> &'static str {
        self.kind.code()
    }

    /// What it is and why it matters, in words.
    pub fn words(&self) -> String {
        let n = |i: usize| self.numbers.get(i).copied().unwrap_or(f64::NAN);
        let list = |v: &[u32]| {
            v.iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(", ")
        };
        let stop = if self.stops_mesh {
            " The mesh cannot be made until it is repaired."
        } else {
            ""
        };
        let what = match self.kind {
            HealKind::NearPoints => format!(
                "{} points lie within {:.3e} of each other but are not one point.",
                n(0),
                n(1)
            ),
            HealKind::DuplicateTriangles => format!(
                "{} triangles lie on the same three points as another one.",
                n(0)
            ),
            HealKind::ZeroArea => format!(
                "{} triangles have no area (height under {:.3e} of their longest edge).",
                n(0),
                n(1)
            ),
            HealKind::Needles => format!(
                "{} triangles have an edge of {:.3e}, under {:.3e} of the cell size {:.3e}.",
                n(0),
                n(1),
                n(2),
                self.cell_size
            ),
            HealKind::Winding => format!(
                "{} of {} triangles of a piece are wound against their neighbours.",
                n(0),
                n(1)
            ),
            HealKind::InwardShell => format!(
                "A closed shell of {} triangles (volume {:.3e}) has its normals on the wrong side.",
                n(0),
                n(1)
            ),
            HealKind::Hole => format!(
                "A hole with {} border points, {:.3e} around, {:.3e} out of its plane.",
                n(0),
                n(1),
                n(2)
            ),
            HealKind::OpenBorder => format!(
                "An open border of {} edges, {:.3e} long, that does not close into a loop.",
                n(0),
                n(1)
            ),
            HealKind::NonManifold => format!(
                "{} edges are shared by more than two triangles (up to {}).",
                n(0),
                n(1)
            ),
            HealKind::Fin => format!(
                "An open sheet of {} triangles (area {:.3e}) hangs on edges of other triangles.",
                n(0),
                n(1)
            ),
            HealKind::LoosePiece => format!(
                "A loose piece of {} triangles, area {:.3e} ({:.1} % of the largest), {}.",
                n(0),
                n(1),
                100.0 * n(2),
                if n(3) > 0.5 { "closed" } else { "open" }
            ),
            HealKind::SelfIntersection => format!(
                "{} pairs of triangles cross each other along {:.3e}.",
                n(0),
                n(1)
            ),
            HealKind::AlmostPlanar => format!(
                "A patch of {} triangles is {:.3e} out of its plane ({:.2e} of its size): almost flat.",
                n(0),
                n(1),
                n(2)
            ),
            HealKind::UnsharedEdge => format!(
                "CAD edge {} is used by face {} only: the solid is open there ({:.3e} long).",
                list(&self.cad_edge),
                list(&self.cad_face),
                n(0)
            ),
            HealKind::UnmatchedEdges => format!(
                "CAD edges {} of faces {} lie on each other (within {:.3e}) but are not one edge; matching them closes the model.",
                list(&self.cad_edge),
                list(&self.cad_face),
                n(0)
            ),
            HealKind::NonManifoldEdge => format!(
                "CAD edge {} is used by {} faces ({}).",
                list(&self.cad_edge),
                n(0),
                list(&self.cad_face)
            ),
            HealKind::EdgeGap => format!(
                "CAD edge {} lies up to {:.3e} off face {}, more than the file's uncertainty {:.3e}.",
                list(&self.cad_edge),
                n(0),
                list(&self.cad_face),
                n(1)
            ),
            HealKind::SliverFace => format!(
                "CAD face {} is {:.3e} wide, narrower than the cell size {:.3e}.",
                list(&self.cad_face),
                n(0),
                n(1)
            ),
            HealKind::TinyEdge => format!(
                "CAD edge {} is {:.3e} long, shorter than a tenth of the cell size {:.3e}.",
                list(&self.cad_edge),
                n(0),
                n(1)
            ),
            HealKind::OpenShell => format!(
                "A solid of {} faces is not closed: {} of its edges are used by one face only.",
                self.cad_face.len(),
                n(0)
            ),
            HealKind::FaceNotMeshed => format!(
                "CAD face {} could not be triangulated in its parameter plane.",
                list(&self.cad_face)
            ),
            HealKind::StepSkipped => {
                "The STEP reader skipped a face or an edge without an exact form.".to_string()
            }
        };
        format!("{what}{stop}")
    }
}

/// The report of [`check`]: one list per check, numbered through.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct HealReport {
    pub points: usize,
    pub triangles: usize,
    /// Points that were exactly equal to another (an STL has three per
    /// triangle): joined without an item.
    pub equal_points: usize,
    /// The weld tolerance and the cell size used.
    pub weld_tol: f64,
    pub cell_size: f64,
    pub near_points: Vec<HealItem>,
    pub duplicate_triangles: Vec<HealItem>,
    pub zero_area: Vec<HealItem>,
    pub needles: Vec<HealItem>,
    pub winding: Vec<HealItem>,
    pub inward_shells: Vec<HealItem>,
    pub holes: Vec<HealItem>,
    pub open_borders: Vec<HealItem>,
    pub non_manifold: Vec<HealItem>,
    pub fins: Vec<HealItem>,
    pub loose_pieces: Vec<HealItem>,
    /// False when the self-intersection check was not asked for.
    pub intersections_checked: bool,
    pub self_intersections: Vec<HealItem>,
    pub almost_planar: Vec<HealItem>,
    /// The problems of a STEP model (kinds `UnsharedEdge` to `StepSkipped`,
    /// feature `step`), sorted by kind.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub step_problems: Vec<HealItem>,
}

impl HealReport {
    /// The list of one kind.
    pub fn list(&self, kind: HealKind) -> &[HealItem] {
        match kind {
            HealKind::NearPoints => &self.near_points,
            HealKind::DuplicateTriangles => &self.duplicate_triangles,
            HealKind::ZeroArea => &self.zero_area,
            HealKind::Needles => &self.needles,
            HealKind::Winding => &self.winding,
            HealKind::InwardShell => &self.inward_shells,
            HealKind::Hole => &self.holes,
            HealKind::OpenBorder => &self.open_borders,
            HealKind::NonManifold => &self.non_manifold,
            HealKind::Fin => &self.fins,
            HealKind::LoosePiece => &self.loose_pieces,
            HealKind::SelfIntersection => &self.self_intersections,
            HealKind::AlmostPlanar => &self.almost_planar,
            step => {
                let lo = self.step_problems.partition_point(|i| i.kind < step);
                let hi = self.step_problems.partition_point(|i| i.kind <= step);
                &self.step_problems[lo..hi]
            }
        }
    }

    /// The list of one triangle kind; the STEP kinds share
    /// [`Self::step_problems`].
    pub(crate) fn list_mut(&mut self, kind: HealKind) -> &mut Vec<HealItem> {
        match kind {
            HealKind::NearPoints => &mut self.near_points,
            HealKind::DuplicateTriangles => &mut self.duplicate_triangles,
            HealKind::ZeroArea => &mut self.zero_area,
            HealKind::Needles => &mut self.needles,
            HealKind::Winding => &mut self.winding,
            HealKind::InwardShell => &mut self.inward_shells,
            HealKind::Hole => &mut self.holes,
            HealKind::OpenBorder => &mut self.open_borders,
            HealKind::NonManifold => &mut self.non_manifold,
            HealKind::Fin => &mut self.fins,
            HealKind::LoosePiece => &mut self.loose_pieces,
            HealKind::SelfIntersection => &mut self.self_intersections,
            HealKind::AlmostPlanar => &mut self.almost_planar,
            _ => &mut self.step_problems,
        }
    }

    /// Every item, in number order.
    pub fn items(&self) -> impl Iterator<Item = &HealItem> {
        HealKind::ALL.into_iter().flat_map(|k| self.list(k).iter())
    }

    pub fn len(&self) -> usize {
        self.items().count()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// True when an item stops the mesh.
    pub fn stops_mesh(&self) -> bool {
        self.items().any(|i| i.stops_mesh)
    }

    /// Numbers the items 1, 2, ... in list order.
    pub(crate) fn number(&mut self) {
        let mut n = 0;
        for k in HealKind::ALL {
            if k >= HealKind::UnsharedEdge {
                break;
            }
            for item in self.list_mut(k) {
                n += 1;
                item.number = n;
            }
        }
        self.step_problems.sort_by_key(|i| i.kind);
        for item in &mut self.step_problems {
            n += 1;
            item.number = n;
        }
    }
}

/// A cancel flag and a progress callback (share done, 0 to 1).
#[derive(Clone, Copy, Default)]
pub struct Control<'a> {
    pub cancel: Option<&'a AtomicBool>,
    pub progress: Option<&'a (dyn Fn(f64) + Sync)>,
}

impl fmt::Debug for Control<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Control")
            .field("cancel", &self.cancel.is_some())
            .field("progress", &self.progress.is_some())
            .finish()
    }
}

impl Control<'_> {
    pub(crate) fn step(&self, done: f64) -> Result<(), HealError> {
        if let Some(p) = self.progress {
            p(done.clamp(0.0, 1.0));
        }
        if self.cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
            return Err(HealError::Cancelled);
        }
        Ok(())
    }
}

/// The options of [`check`]. Distances are absolute; `None` takes the
/// default from the size of the input.
#[derive(Clone, Copy, Debug)]
pub struct HealOptions<'a> {
    /// The cell size items are judged against; default: the box
    /// diagonal / 50.
    pub cell_size: Option<f64>,
    /// Points closer than this are one point; default: 1e-6 of the box
    /// diagonal.
    pub weld_tol: Option<f64>,
    /// A triangle has no area when its height is under this share of its
    /// longest edge.
    pub zero_area: f64,
    /// A needle has an edge under this share of the cell size.
    pub needle: f64,
    /// A loose piece under this share of the largest piece's area is
    /// removed by default.
    pub small_piece: f64,
    /// A patch is almost flat when it is out of its plane by more than
    /// 1e-9 and less than this share of its size.
    pub almost_planar: f64,
    /// Run the self-intersection check (the slowest).
    pub self_intersections: bool,
    /// Join equal and near points before the topology checks (as a file
    /// read from an STL needs). Off: the triangles' point numbers are
    /// taken as they are, so points that `split_non_manifold` copied stay
    /// apart; no near-points item then.
    pub weld: bool,
    /// A patch number per triangle, for the almost-planar check.
    pub patches: Option<&'a [i32]>,
    /// A CAD face number per triangle (STEP), copied onto the items.
    pub cad_faces: Option<&'a [u32]>,
    pub control: Control<'a>,
}

impl Default for HealOptions<'_> {
    fn default() -> Self {
        Self {
            cell_size: None,
            weld_tol: None,
            zero_area: 1e-6,
            needle: 1e-3,
            small_piece: 0.01,
            almost_planar: 0.01,
            self_intersections: true,
            weld: true,
            patches: None,
            cad_faces: None,
            control: Control::default(),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum HealError {
    /// A triangle names a point the input does not have.
    PointIndex { triangle: usize },
    /// A coordinate is not a finite number.
    NotFinite { point: usize },
    /// More points or triangles than a `u32` counts.
    TooLarge,
    /// The cancel flag was set.
    Cancelled,
}

impl fmt::Display for HealError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PointIndex { triangle } => {
                write!(
                    f,
                    "triangle {triangle} names a point the input does not have"
                )
            }
            Self::NotFinite { point } => write!(f, "point {point} is not a finite number"),
            Self::TooLarge => write!(f, "more than 4 billion points or triangles"),
            Self::Cancelled => write!(f, "cancelled"),
        }
    }
}

impl std::error::Error for HealError {}

// ---------------------------------------------------------------- welding

/// A fast hasher for grid keys (the results do not depend on it: the
/// near pairs are sorted before they are used).
#[derive(Clone, Copy, Default)]
pub(crate) struct FastHash;

pub(crate) struct FastHasher(u64);

impl std::hash::BuildHasher for FastHash {
    type Hasher = FastHasher;
    fn build_hasher(&self) -> FastHasher {
        FastHasher(0)
    }
}

impl std::hash::Hasher for FastHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(u64::from(b));
        }
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    fn write_i64(&mut self, v: i64) {
        self.write_u64(v as u64);
    }
    fn write_u32(&mut self, v: u32) {
        self.write_u64(u64::from(v));
    }
    fn write_usize(&mut self, v: usize) {
        self.write_u64(v as u64);
    }
}

struct Dsu(Vec<u32>);

impl Dsu {
    fn new(n: usize) -> Self {
        Self((0..n as u32).collect())
    }
    fn find(&mut self, mut a: u32) -> u32 {
        while self.0[a as usize] != a {
            let up = self.0[self.0[a as usize] as usize];
            self.0[a as usize] = up;
            a = up;
        }
        a
    }
    /// Joins two sets; the smaller number stays the root.
    fn join(&mut self, a: u32, b: u32) {
        let (a, b) = (self.find(a), self.find(b));
        if a != b {
            let (lo, hi) = (a.min(b), a.max(b));
            self.0[hi as usize] = lo;
        }
    }
}

/// The weld of a point list: every point's representative (the smallest
/// input number of its group), the groups that hold points that are near
/// but not equal, and the count of exactly equal points.
pub(crate) struct Weld {
    pub rep: Vec<u32>,
    pub near_groups: Vec<Vec<u32>>,
    pub equal: usize,
}

pub(crate) fn weld_points(points: &[Point], tol: f64) -> Weld {
    let n = points.len();
    let mut dsu = Dsu::new(n);
    // exactly equal points first: the first point of each position (in
    // input order) is the one the others join
    let bits = |p: &Point| p.map(|c| if c == 0.0 { 0u64 } else { c.to_bits() });
    let mut first_at: HashMap<[u64; 3], u32, FastHash> =
        HashMap::with_capacity_and_hasher(n / 2 + 1, FastHash);
    let mut unique: Vec<u32> = Vec::with_capacity(n);
    let mut equal = 0;
    for p in 0..n as u32 {
        match first_at.entry(bits(&points[p as usize])) {
            std::collections::hash_map::Entry::Occupied(e) => {
                dsu.join(*e.get(), p);
                equal += 1;
            }
            std::collections::hash_map::Entry::Vacant(e) => {
                e.insert(p);
                unique.push(p);
            }
        }
    }
    drop(first_at);
    let mut near_pairs: Vec<(u32, u32)> = Vec::new();
    if tol > 0.0 {
        // a grid of cells of 16 tolerances: a point is compared with the
        // later points of its own cell and with the cells beside it only
        // where it lies within the tolerance of their wall, so most points
        // look at one cell (a grid of the tolerance itself looked at 14
        // cells a point and took most of the weld)
        let cell = 16.0 * tol;
        let key = |p: &Point| p.map(|c| (c / cell).floor() as i64);
        let mut keyed: Vec<([i64; 3], u32)> = unique
            .iter()
            .map(|&p| (key(&points[p as usize]), p))
            .collect();
        keyed.sort_unstable();
        // the points of a cell are a run of the sorted list
        let cell_of = |c: [i64; 3]| {
            let start = keyed.partition_point(|x| x.0 < c);
            let end = start + keyed[start..].partition_point(|x| x.0 == c);
            (start as u32, end as u32)
        };
        let cell_points = |r: (u32, u32)| keyed[r.0 as usize..r.1 as usize].iter().map(|x| x.1);
        let tol2 = tol * tol;
        // a little more than the tolerance, against rounding of the walls
        let margin = tol * (1.0 + 1e-9);
        let mut own_end = 0u32;
        for (idx, &(k, p)) in keyed.iter().enumerate() {
            let pp = points[p as usize];
            let mut near = |q: u32| {
                let d = sub(points[q as usize], pp);
                if dot(d, d) <= tol2 {
                    near_pairs.push((p.min(q), p.max(q)));
                }
            };
            if idx as u32 >= own_end {
                own_end = idx as u32 + 1;
                while (own_end as usize) < keyed.len() && keyed[own_end as usize].0 == k {
                    own_end += 1;
                }
            }
            for q in cell_points((idx as u32 + 1, own_end)) {
                near(q);
            }
            let mut steps = [[0i64; 3]; 3];
            let mut counts = [1usize; 3];
            for d in 0..3 {
                let low = k[d] as f64 * cell;
                if pp[d] - low <= margin {
                    steps[d][counts[d]] = -1;
                    counts[d] += 1;
                }
                if low + cell - pp[d] <= margin {
                    steps[d][counts[d]] = 1;
                    counts[d] += 1;
                }
            }
            if counts == [1, 1, 1] {
                continue;
            }
            for &dx in &steps[0][..counts[0]] {
                for &dy in &steps[1][..counts[1]] {
                    for &dz in &steps[2][..counts[2]] {
                        if (dx, dy, dz) == (0, 0, 0) {
                            continue;
                        }
                        for q in cell_points(cell_of([k[0] + dx, k[1] + dy, k[2] + dz])) {
                            near(q);
                        }
                    }
                }
            }
        }
        // a pair across a wall is found from both sides
        near_pairs.sort_unstable();
        near_pairs.dedup();
        near_pairs.sort_unstable();
        for &(p, q) in &near_pairs {
            dsu.join(p, q);
        }
    }
    let rep: Vec<u32> = (0..n as u32).map(|p| dsu.find(p)).collect();
    let mut near_groups: Vec<Vec<u32>> = Vec::new();
    if !near_pairs.is_empty() {
        let mut roots: Vec<u32> = near_pairs.iter().map(|&(p, _)| rep[p as usize]).collect();
        roots.sort_unstable();
        roots.dedup();
        let mut index: HashMap<u32, usize> = HashMap::new();
        for (i, &r) in roots.iter().enumerate() {
            index.insert(r, i);
        }
        near_groups = vec![Vec::new(); roots.len()];
        for p in 0..n as u32 {
            if let Some(&i) = index.get(&rep[p as usize]) {
                near_groups[i].push(p);
            }
        }
    }
    Weld {
        rep,
        near_groups,
        equal,
    }
}

// --------------------------------------------------------------- geometry

pub(crate) fn bounds_of(points: &[Point], ids: impl Iterator<Item = u32>) -> [Point; 2] {
    let mut b = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for p in ids {
        let p = points[p as usize];
        for k in 0..3 {
            b[0][k] = b[0][k].min(p[k]);
            b[1][k] = b[1][k].max(p[k]);
        }
    }
    b
}

/// The plane of a closed polygon by Newell's method: its centre, unit
/// normal and the largest distance of a corner from it.
pub(crate) fn loop_plane(points: &[Point], ids: &[u32]) -> (Point, Point, f64) {
    let m = ids.len().max(1);
    let mut c = [0.0; 3];
    for &p in ids {
        c = add(c, points[p as usize]);
    }
    c = scale(c, 1.0 / m as f64);
    let mut nrm = [0.0; 3];
    for i in 0..ids.len() {
        let a = sub(points[ids[i] as usize], c);
        let b = sub(points[ids[(i + 1) % ids.len()] as usize], c);
        nrm = add(nrm, cross(a, b));
    }
    let l = norm(nrm);
    if l == 0.0 {
        let (cc, nn, d) = best_plane(points, ids);
        return (cc, nn, d);
    }
    nrm = scale(nrm, 1.0 / l);
    let d = ids
        .iter()
        .map(|&p| dot(sub(points[p as usize], c), nrm).abs())
        .fold(0.0, f64::max);
    (c, nrm, d)
}

/// The unit eigenvector of the smallest eigenvalue of a symmetric 3x3
/// matrix (Jacobi rotations).
pub(crate) fn smallest_eigenvector(a: [[f64; 3]; 3]) -> Point {
    let (values, vectors) = eigen(a);
    let k = (0..3)
        .min_by(|&i, &j| values[i].total_cmp(&values[j]))
        .unwrap_or(2);
    vectors[k]
}

/// The eigenvalues and unit eigenvectors of a symmetric 3x3 matrix
/// (Jacobi rotations).
pub(crate) fn eigen(mut a: [[f64; 3]; 3]) -> ([f64; 3], [Point; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..50 {
        let off = a[0][1].abs() + a[0][2].abs() + a[1][2].abs();
        if off < 1e-300 {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q].abs() < 1e-300 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let sign = if theta >= 0.0 { 1.0 } else { -1.0 };
            let t = sign / (theta.abs() + (theta * theta + 1.0).sqrt());
            let cs = 1.0 / (t * t + 1.0).sqrt();
            let sn = t * cs;
            for row in &mut a {
                let (akp, akq) = (row[p], row[q]);
                row[p] = cs * akp - sn * akq;
                row[q] = sn * akp + cs * akq;
            }
            let (rp, rq) = (a[p], a[q]);
            for k in 0..3 {
                a[p][k] = cs * rp[k] - sn * rq[k];
                a[q][k] = sn * rp[k] + cs * rq[k];
            }
            for row in &mut v {
                let (vp, vq) = (row[p], row[q]);
                row[p] = cs * vp - sn * vq;
                row[q] = sn * vp + cs * vq;
            }
        }
    }
    let column = |k: usize| {
        let c = [v[0][k], v[1][k], v[2][k]];
        let l = norm(c);
        if l > 0.0 {
            scale(c, 1.0 / l)
        } else {
            [0.0, 0.0, 1.0]
        }
    };
    (
        [a[0][0], a[1][1], a[2][2]],
        [column(0), column(1), column(2)],
    )
}

/// The least-squares plane of a point set (smallest eigenvector of the
/// covariance, by Jacobi rotations): centre, unit normal, largest
/// distance.
pub(crate) fn best_plane(points: &[Point], ids: &[u32]) -> (Point, Point, f64) {
    let m = ids.len().max(1) as f64;
    let mut c = [0.0; 3];
    for &p in ids {
        c = add(c, points[p as usize]);
    }
    c = scale(c, 1.0 / m);
    let mut a = [[0.0f64; 3]; 3];
    for &p in ids {
        let d = sub(points[p as usize], c);
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += d[i] * d[j];
            }
        }
    }
    let nrm = smallest_eigenvector(a);
    let d = ids
        .iter()
        .map(|&p| dot(sub(points[p as usize], c), nrm).abs())
        .fold(0.0, f64::max);
    (c, nrm, d)
}

// ------------------------------------------------------------- the check

/// A welded triangle that takes part in the topology: its corners'
/// representatives.
pub(crate) struct Topology {
    /// Per input triangle: its welded corners, or none when it is
    /// collapsed or a duplicate of an earlier one.
    pub live: Vec<Option<[u32; 3]>>,
    /// Edge uses sorted by (a, b): (a, b, triangle, forward), a < b.
    pub uses: Vec<(u32, u32, u32, bool)>,
}

pub(crate) fn topology(triangles: &[[u32; 3]], rep: &[u32]) -> (Topology, Vec<Vec<u32>>) {
    let mut live: Vec<Option<[u32; 3]>> = triangles
        .iter()
        .map(|t| {
            let w = t.map(|v| rep[v as usize]);
            (w[0] != w[1] && w[1] != w[2] && w[0] != w[2]).then_some(w)
        })
        .collect();
    // duplicates: same three welded points, whatever the winding
    let mut keys: Vec<([u32; 3], u32)> = live
        .iter()
        .enumerate()
        .filter_map(|(t, w)| {
            w.map(|mut w| {
                w.sort_unstable();
                (w, t as u32)
            })
        })
        .collect();
    keys.sort_unstable();
    let mut dup_groups: Vec<Vec<u32>> = Vec::new();
    let mut i = 0;
    while i < keys.len() {
        let mut j = i + 1;
        while j < keys.len() && keys[j].0 == keys[i].0 {
            j += 1;
        }
        if j - i > 1 {
            let group: Vec<u32> = keys[i..j].iter().map(|k| k.1).collect();
            for &t in &group[1..] {
                live[t as usize] = None;
            }
            dup_groups.push(group);
        }
        i = j;
    }
    let mut uses = Vec::with_capacity(3 * triangles.len());
    for (t, w) in live.iter().enumerate() {
        if let Some(w) = w {
            for k in 0..3 {
                let (a, b) = (w[k], w[(k + 1) % 3]);
                uses.push((a.min(b), a.max(b), t as u32, a < b));
            }
        }
    }
    uses.sort_unstable();
    (Topology { live, uses }, dup_groups)
}

struct Builder<'a> {
    points: &'a [Point],
    triangles: &'a [[u32; 3]],
    cell: f64,
    cad_faces: Option<&'a [u32]>,
}

impl Builder<'_> {
    #[allow(clippy::too_many_arguments)]
    fn item(
        &self,
        kind: HealKind,
        size: f64,
        mut triangles: Vec<u32>,
        mut points: Vec<u32>,
        edges: Vec<[u32; 2]>,
        default_option: Repair,
        stops_mesh: bool,
        numbers: Vec<f64>,
    ) -> HealItem {
        triangles.sort_unstable();
        triangles.dedup();
        if points.is_empty() {
            points = triangles
                .iter()
                .flat_map(|&t| self.triangles[t as usize])
                .chain(edges.iter().flatten().copied())
                .collect();
        }
        points.sort_unstable();
        points.dedup();
        let bounds = bounds_of(self.points, points.iter().copied());
        let at = if let Some(&t) = triangles.first() {
            let [a, b, c] = self.triangles[t as usize].map(|v| self.points[v as usize]);
            scale(add(add(a, b), c), 1.0 / 3.0)
        } else if let Some(&p) = points.first() {
            self.points[p as usize]
        } else {
            [0.0; 3]
        };
        let mut cad_face: Vec<u32> = match self.cad_faces {
            Some(f) => triangles
                .iter()
                .filter_map(|&t| f.get(t as usize).copied())
                .collect(),
            None => Vec::new(),
        };
        cad_face.sort_unstable();
        cad_face.dedup();
        HealItem {
            number: 0,
            kind,
            size,
            cell_size: self.cell,
            at,
            bounds,
            triangles,
            points,
            edges,
            default_option,
            option: None,
            stops_mesh,
            numbers,
            cad_face,
            cad_edge: Vec::new(),
        }
    }
}

fn tri_area(points: &[Point], t: [u32; 3]) -> f64 {
    let [a, b, c] = t.map(|v| points[v as usize]);
    0.5 * norm(cross(sub(b, a), sub(c, a)))
}

/// Groups triangles joined by a shared welded edge into places.
fn group_by_edges(
    set: &[u32],
    uses: &[(u32, u32, u32, bool)],
    live: &[Option<[u32; 3]>],
    triangles: &[[u32; 3]],
    rep: &[u32],
) -> Vec<Vec<u32>> {
    // set may contain collapsed triangles (not in `uses`): join them by
    // shared welded points instead
    let mut index: HashMap<u32, usize> = HashMap::new();
    for (i, &t) in set.iter().enumerate() {
        index.insert(t, i);
    }
    let mut dsu = Dsu::new(set.len());
    let mut by_point: Vec<(u32, u32)> = Vec::new();
    for (i, &t) in set.iter().enumerate() {
        let w = live[t as usize].unwrap_or_else(|| triangles[t as usize].map(|v| rep[v as usize]));
        for v in w {
            by_point.push((v, i as u32));
        }
    }
    let _ = uses;
    by_point.sort_unstable();
    by_point.dedup();
    for w in by_point.windows(2) {
        if w[0].0 == w[1].0 {
            dsu.join(w[0].1, w[1].1);
        }
    }
    let mut groups: HashMap<u32, Vec<u32>> = HashMap::new();
    for i in 0..set.len() as u32 {
        groups.entry(dsu.find(i)).or_default().push(set[i as usize]);
    }
    let mut out: Vec<Vec<u32>> = groups.into_values().collect();
    for g in &mut out {
        g.sort_unstable();
    }
    out.sort_unstable_by_key(|g| g[0]);
    out
}

/// Checks a triangle soup. Nothing is copied but what the checks need.
pub fn check(
    points: &[Point],
    triangles: &[[u32; 3]],
    options: &HealOptions<'_>,
) -> Result<HealReport, HealError> {
    if points.len() >= NONE as usize || triangles.len() >= NONE as usize / 3 {
        return Err(HealError::TooLarge);
    }
    if let Some(point) = points.iter().position(|p| p.iter().any(|c| !c.is_finite())) {
        return Err(HealError::NotFinite { point });
    }
    if let Some(triangle) = triangles
        .iter()
        .position(|t| t.iter().any(|&v| v as usize >= points.len()))
    {
        return Err(HealError::PointIndex { triangle });
    }
    let control = options.control;
    let all = bounds_of(points, triangles.iter().flatten().copied());
    let diagonal = if triangles.is_empty() {
        0.0
    } else {
        norm(sub(all[1], all[0]))
    };
    let cell = options.cell_size.unwrap_or(diagonal / 50.0);
    let tol = options.weld_tol.unwrap_or(1e-6 * diagonal);
    let b = Builder {
        points,
        triangles,
        cell,
        cad_faces: options.cad_faces,
    };
    let mut report = HealReport {
        points: points.len(),
        triangles: triangles.len(),
        weld_tol: tol,
        cell_size: cell,
        ..HealReport::default()
    };
    control.step(0.0)?;

    // 1. near-equal points
    let weld = if options.weld {
        weld_points(points, tol)
    } else {
        Weld {
            rep: (0..points.len() as u32).collect(),
            near_groups: Vec::new(),
            equal: 0,
        }
    };
    let rep = &weld.rep;
    report.equal_points = weld.equal;
    for group in &weld.near_groups {
        let far = group
            .iter()
            .map(|&p| norm(sub(points[p as usize], points[group[0] as usize])))
            .fold(0.0, f64::max);
        // the points that are distinct positions
        let mut distinct = group.clone();
        distinct.sort_by(|&a, &c| {
            points[a as usize]
                .partial_cmp(&points[c as usize])
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        distinct.dedup_by(|a, c| points[*a as usize] == points[*c as usize]);
        report.near_points.push(b.item(
            HealKind::NearPoints,
            far,
            Vec::new(),
            group.clone(),
            Vec::new(),
            Repair::Weld { tol },
            false,
            vec![distinct.len() as f64, far],
        ));
    }
    control.step(0.15)?;

    // 2. duplicates (on welded points)
    let (topo, dup_groups) = topology(triangles, rep);
    for g in dup_groups {
        let area = tri_area(points, triangles[g[0] as usize]);
        let extra = g[1..].to_vec();
        report.duplicate_triangles.push(b.item(
            HealKind::DuplicateTriangles,
            area,
            g.clone(),
            Vec::new(),
            Vec::new(),
            Repair::Remove,
            true,
            vec![extra.len() as f64],
        ));
        // the triangles to remove are the extra ones: keep them first
        if let Some(item) = report.duplicate_triangles.last_mut() {
            item.triangles = extra;
        }
    }
    control.step(0.3)?;

    // 3. zero-area and needle triangles
    let mut zero = Vec::new();
    let mut needle = Vec::new();
    let mut shortest_of: HashMap<u32, f64> = HashMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        let w = tri.map(|v| rep[v as usize]);
        let collapsed = w[0] == w[1] || w[1] == w[2] || w[0] == w[2];
        let [p0, p1, p2] = tri.map(|v| points[v as usize]);
        let l = [norm(sub(p1, p0)), norm(sub(p2, p1)), norm(sub(p0, p2))];
        let longest = l[0].max(l[1]).max(l[2]);
        let shortest = l[0].min(l[1]).min(l[2]);
        let area = 0.5 * norm(cross(sub(p1, p0), sub(p2, p0)));
        let height = if longest > 0.0 {
            2.0 * area / longest
        } else {
            0.0
        };
        if collapsed || height <= options.zero_area * longest {
            zero.push(t as u32);
        } else if shortest < options.needle * cell {
            needle.push(t as u32);
            shortest_of.insert(t as u32, shortest);
        }
    }
    for g in group_by_edges(&zero, &topo.uses, &topo.live, triangles, rep) {
        let longest = g
            .iter()
            .map(|&t| {
                let [p0, p1, p2] = triangles[t as usize].map(|v| points[v as usize]);
                norm(sub(p1, p0))
                    .max(norm(sub(p2, p1)))
                    .max(norm(sub(p0, p2)))
            })
            .fold(0.0, f64::max);
        let n = g.len() as f64;
        report.zero_area.push(b.item(
            HealKind::ZeroArea,
            longest,
            g,
            Vec::new(),
            Vec::new(),
            Repair::Remove,
            false,
            vec![n, options.zero_area],
        ));
    }
    for g in group_by_edges(&needle, &topo.uses, &topo.live, triangles, rep) {
        let s = g
            .iter()
            .map(|t| shortest_of[t])
            .fold(f64::INFINITY, f64::min);
        let n = g.len() as f64;
        report.needles.push(b.item(
            HealKind::Needles,
            s,
            g,
            Vec::new(),
            Vec::new(),
            Repair::Weld { tol: s * 1.01 },
            false,
            vec![n, s, options.needle],
        ));
    }
    control.step(0.4)?;

    // 4. edges: borders, non-manifold, neighbours across manifold edges
    let uses = &topo.uses;
    let nt = triangles.len();
    let mut border: Vec<(u32, u32, u32)> = Vec::new(); // (a, b, triangle)
    let mut nm_edges: Vec<(u32, u32, usize)> = Vec::new();
    let mut nm_tris: Vec<u32> = Vec::new();
    // manifold neighbours: (t, s, same direction)
    let mut adjacency: Vec<(u32, u32, bool)> = Vec::new();
    let mut i = 0;
    while i < uses.len() {
        let mut j = i + 1;
        while j < uses.len() && uses[j].0 == uses[i].0 && uses[j].1 == uses[i].1 {
            j += 1;
        }
        let (a, bb) = (uses[i].0, uses[i].1);
        match j - i {
            1 => border.push((a, bb, uses[i].2)),
            2 => {
                let (t, s) = (uses[i].2, uses[i + 1].2);
                let same = uses[i].3 == uses[i + 1].3;
                adjacency.push((t, s, same));
                adjacency.push((s, t, same));
            }
            k => {
                nm_edges.push((a, bb, k));
                nm_tris.extend(uses[i..j].iter().map(|u| u.2));
            }
        }
        i = j;
    }
    adjacency.sort_unstable();
    let mut first = vec![0u32; nt + 1];
    for &(t, _, _) in &adjacency {
        first[t as usize + 1] += 1;
    }
    for k in 0..nt {
        first[k + 1] += first[k];
    }
    let neighbours = |t: usize| &adjacency[first[t] as usize..first[t + 1] as usize];
    control.step(0.5)?;

    // 5. sheets (across manifold edges): orientation by a walk
    let mut sheet = vec![NONE; nt];
    let mut flip = vec![false; nt];
    let mut sheets: Vec<Vec<u32>> = Vec::new();
    let mut conflict_edges: Vec<Vec<(u32, u32)>> = Vec::new();
    for start in 0..nt {
        if topo.live[start].is_none() || sheet[start] != NONE {
            continue;
        }
        let id = sheets.len() as u32;
        let mut members = vec![start as u32];
        let mut conflicts = Vec::new();
        sheet[start] = id;
        let mut k = 0;
        while k < members.len() {
            let t = members[k] as usize;
            k += 1;
            for &(_, s, same) in neighbours(t) {
                // two triangles wound alike use their edge in opposite
                // directions: `same` means one of them is turned
                let want = flip[t] ^ same;
                if sheet[s as usize] == NONE {
                    sheet[s as usize] = id;
                    flip[s as usize] = want;
                    members.push(s);
                } else if flip[s as usize] != want && (t as u32) < s {
                    conflicts.push((t as u32, s));
                }
            }
        }
        sheets.push(members);
        conflict_edges.push(conflicts);
    }
    // a sheet is closed when none of its triangles has a border edge or
    // a non-manifold edge
    let mut open_sheet = vec![false; sheets.len()];
    let mut nm_sheet = vec![false; sheets.len()];
    for &(_, _, t) in &border {
        open_sheet[sheet[t as usize] as usize] = true;
    }
    for &t in &nm_tris {
        nm_sheet[sheet[t as usize] as usize] = true;
    }
    control.step(0.6)?;

    // winding: the smaller side of each sheet is wound against the rest
    for (id, members) in sheets.iter().enumerate() {
        let turned: Vec<u32> = members
            .iter()
            .copied()
            .filter(|&t| flip[t as usize])
            .collect();
        let to_flip: Vec<u32> = if 2 * turned.len() <= members.len() {
            turned
        } else {
            members
                .iter()
                .copied()
                .filter(|&t| !flip[t as usize])
                .collect()
        };
        if to_flip.is_empty() && conflict_edges[id].is_empty() {
            continue;
        }
        let area: f64 = to_flip
            .iter()
            .map(|&t| tri_area(points, triangles[t as usize]))
            .sum();
        let n = to_flip.len() as f64;
        let mut item = b.item(
            HealKind::Winding,
            area,
            to_flip,
            Vec::new(),
            Vec::new(),
            if conflict_edges[id].is_empty() {
                Repair::Flip
            } else {
                Repair::ByHand
            },
            true,
            vec![n, members.len() as f64],
        );
        if !conflict_edges[id].is_empty() {
            // a one-sided sheet (Möbius): no flip makes it consistent
            item.numbers.push(conflict_edges[id].len() as f64);
        }
        report.winding.push(item);
    }

    // inward shells: closed, orientable sheets with no non-manifold edge
    let closed: Vec<usize> = (0..sheets.len())
        .filter(|&s| !open_sheet[s] && !nm_sheet[s] && conflict_edges[s].is_empty())
        .collect();
    if !closed.is_empty() {
        // volumes as wound after the walk's flips (the majority side)
        let volume = |s: usize| -> f64 {
            let members = &sheets[s];
            let turned = members.iter().filter(|&&t| flip[t as usize]).count();
            let majority_flipped = 2 * turned > members.len();
            members
                .iter()
                .map(|&t| {
                    let [a, bb, c] = triangles[t as usize].map(|v| points[v as usize]);
                    let v = dot(a, cross(bb, c)) / 6.0;
                    if flip[t as usize] != majority_flipped {
                        -v
                    } else {
                        v
                    }
                })
                .sum()
        };
        let in_closed: Vec<u32> = {
            let mut m = vec![NONE; sheets.len()];
            for (i, &s) in closed.iter().enumerate() {
                m[s] = i as u32;
            }
            m
        };
        let closed_tris: Vec<u32> = closed
            .iter()
            .flat_map(|&s| sheets[s].iter().copied())
            .collect();
        let sub_tris: Vec<[u32; 3]> = closed_tris.iter().map(|&t| triangles[t as usize]).collect();
        let bvh = if closed.len() > 1 {
            Bvh::build(points, &sub_tris)
        } else {
            Bvh::build(points, &[])
        };
        let direction = {
            // a skewed ray direction, not Euler's constant
            #[allow(clippy::approx_constant)]
            let d = [0.5772, 0.5774, 0.5776];
            scale(d, 1.0 / norm(d))
        };
        let single = closed.len() == 1;
        for (ci, &s) in closed.iter().enumerate() {
            let v = volume(s);
            // the shells around it: odd crossings of a ray from a point on it
            let t0 = sheets[s][0];
            let origin = {
                let [a, bb, c] = triangles[t0 as usize].map(|v| points[v as usize]);
                scale(add(add(a, bb), c), 1.0 / 3.0)
            };
            let hits = if single {
                Vec::new()
            } else {
                bvh.hits(points, &sub_tris, origin, direction, |k| {
                    in_closed[sheet[closed_tris[k as usize] as usize] as usize] as usize == ci
                })
            };
            let mut crossings: HashMap<u32, usize> = HashMap::new();
            for (_, k) in hits {
                *crossings
                    .entry(sheet[closed_tris[k as usize] as usize])
                    .or_default() += 1;
            }
            let depth = crossings.values().filter(|&&c| c % 2 == 1).count();
            let outward = v > 0.0;
            let should = depth % 2 == 0;
            if outward != should && v != 0.0 {
                let n = sheets[s].len() as f64;
                let area: f64 = sheets[s]
                    .iter()
                    .map(|&t| tri_area(points, triangles[t as usize]))
                    .sum();
                let mut item = b.item(
                    HealKind::InwardShell,
                    area,
                    sheets[s].clone(),
                    Vec::new(),
                    Vec::new(),
                    Repair::OrientOutward,
                    true,
                    vec![n, v, depth as f64],
                );
                item.size = area;
                report.inward_shells.push(item);
            }
        }
    }
    control.step(0.7)?;

    // 6. holes and open borders: chain the border edges
    if !border.is_empty() {
        let mut ends: Vec<(u32, u32)> = Vec::with_capacity(2 * border.len());
        for (e, &(a, bb, _)) in border.iter().enumerate() {
            ends.push((a, e as u32));
            ends.push((bb, e as u32));
        }
        ends.sort_unstable();
        let at = |p: u32| {
            let lo = ends.partition_point(|x| x.0 < p);
            let hi = ends.partition_point(|x| x.0 <= p);
            &ends[lo..hi]
        };
        let mut used = vec![false; border.len()];
        // start open chains at points of odd degree first, then loops
        let mut starts: Vec<u32> = Vec::new();
        {
            let mut k = 0;
            while k < ends.len() {
                let mut j = k + 1;
                while j < ends.len() && ends[j].0 == ends[k].0 {
                    j += 1;
                }
                if (j - k) % 2 == 1 {
                    starts.push(ends[k].1);
                }
                k = j;
            }
        }
        let odd_points: Vec<u32> = {
            let mut v = Vec::new();
            let mut k = 0;
            while k < ends.len() {
                let mut j = k + 1;
                while j < ends.len() && ends[j].0 == ends[k].0 {
                    j += 1;
                }
                if (j - k) % 2 == 1 {
                    v.push(ends[k].0);
                }
                k = j;
            }
            v
        };
        let mut order: Vec<(u32, Option<u32>)> = Vec::new();
        for &p in &odd_points {
            for &(_, e) in at(p) {
                order.push((e, Some(p)));
            }
        }
        for e in 0..border.len() as u32 {
            order.push((e, None));
        }
        let _ = starts;
        for (e0, from) in order {
            if used[e0 as usize] {
                continue;
            }
            let (a0, b0, _) = border[e0 as usize];
            // walk forward from b0 (or away from `from`)
            let (start, mut cur) = match from {
                Some(p) if p == b0 => (b0, a0),
                _ => (a0, b0),
            };
            used[e0 as usize] = true;
            let mut chain_pts = vec![start, cur];
            let mut chain_edges = vec![e0];
            let mut closed_loop = false;
            loop {
                if cur == start {
                    closed_loop = true;
                    chain_pts.pop();
                    break;
                }
                let next = at(cur).iter().map(|x| x.1).find(|&e| !used[e as usize]);
                let Some(e) = next else { break };
                used[e as usize] = true;
                let (a, bb, _) = border[e as usize];
                cur = if a == cur { bb } else { a };
                chain_pts.push(cur);
                chain_edges.push(e);
            }
            let length: f64 = chain_edges
                .iter()
                .map(|&e| {
                    let (a, bb, _) = border[e as usize];
                    norm(sub(points[bb as usize], points[a as usize]))
                })
                .sum();
            let tris: Vec<u32> = chain_edges.iter().map(|&e| border[e as usize].2).collect();
            let edges: Vec<[u32; 2]> = chain_edges
                .iter()
                .map(|&e| [border[e as usize].0, border[e as usize].1])
                .collect();
            if closed_loop && chain_pts.len() >= 3 {
                let (_, _, off) = loop_plane(points, &chain_pts);
                let flat = off <= options.almost_planar * length.max(1e-300) / std::f64::consts::PI;
                let mut item = b.item(
                    HealKind::Hole,
                    length,
                    tris,
                    chain_pts.clone(),
                    edges,
                    Repair::FillHole {
                        fill: if flat { Fill::Flat } else { Fill::Smooth },
                    },
                    true,
                    vec![chain_pts.len() as f64, length, off],
                );
                // keep the loop's points in walking order
                item.points = chain_pts;
                report.holes.push(item);
            } else {
                let n = chain_edges.len() as f64;
                let mut item = b.item(
                    HealKind::OpenBorder,
                    length,
                    tris,
                    chain_pts.clone(),
                    edges,
                    Repair::ByHand,
                    true,
                    vec![n, length],
                );
                item.points = chain_pts;
                report.open_borders.push(item);
            }
        }
    }
    control.step(0.8)?;

    // 7. non-manifold edges, grouped where they share a point
    if !nm_edges.is_empty() {
        let mut dsu = Dsu::new(nm_edges.len());
        let mut ends: Vec<(u32, u32)> = Vec::new();
        for (e, &(a, bb, _)) in nm_edges.iter().enumerate() {
            ends.push((a, e as u32));
            ends.push((bb, e as u32));
        }
        ends.sort_unstable();
        for w in ends.windows(2) {
            if w[0].0 == w[1].0 {
                dsu.join(w[0].1, w[1].1);
            }
        }
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut index: HashMap<u32, usize> = HashMap::new();
        for e in 0..nm_edges.len() {
            let r = dsu.find(e as u32);
            let g = *index.entry(r).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[g].push(e);
        }
        for g in groups {
            let length: f64 = g
                .iter()
                .map(|&e| {
                    norm(sub(
                        points[nm_edges[e].1 as usize],
                        points[nm_edges[e].0 as usize],
                    ))
                })
                .sum();
            let most = g.iter().map(|&e| nm_edges[e].2).max().unwrap_or(0);
            let edges: Vec<[u32; 2]> = g.iter().map(|&e| [nm_edges[e].0, nm_edges[e].1]).collect();
            let tris: Vec<u32> = uses
                .iter()
                .filter(|u| edges.binary_search(&[u.0, u.1]).is_ok())
                .map(|u| u.2)
                .collect();
            let n = edges.len() as f64;
            report.non_manifold.push(b.item(
                HealKind::NonManifold,
                length,
                tris,
                Vec::new(),
                edges,
                Repair::SplitNonManifold,
                true,
                vec![n, most as f64],
            ));
        }
    }
    // fins: open sheets that hang on a non-manifold edge
    for (s, members) in sheets.iter().enumerate() {
        if open_sheet[s] && nm_sheet[s] {
            let area: f64 = members
                .iter()
                .map(|&t| tri_area(points, triangles[t as usize]))
                .sum();
            let n = members.len() as f64;
            report.fins.push(b.item(
                HealKind::Fin,
                area,
                members.clone(),
                Vec::new(),
                Vec::new(),
                Repair::RemoveFin,
                true,
                vec![n, area],
            ));
        }
    }
    control.step(0.85)?;

    // 8. loose pieces: triangles joined by shared welded points
    {
        let mut dsu = Dsu::new(points.len());
        for w in topo.live.iter().flatten() {
            dsu.join(w[0], w[1]);
            dsu.join(w[0], w[2]);
        }
        let mut piece_of: HashMap<u32, usize> = HashMap::new();
        let mut pieces: Vec<Vec<u32>> = Vec::new();
        for (t, w) in topo.live.iter().enumerate() {
            if let Some(w) = w {
                let r = dsu.find(w[0]);
                let k = *piece_of.entry(r).or_insert_with(|| {
                    pieces.push(Vec::new());
                    pieces.len() - 1
                });
                pieces[k].push(t as u32);
            }
        }
        if pieces.len() > 1 {
            let areas: Vec<f64> = pieces
                .iter()
                .map(|p| {
                    p.iter()
                        .map(|&t| tri_area(points, triangles[t as usize]))
                        .sum()
                })
                .collect();
            let largest = (0..pieces.len())
                .max_by(|&i, &j| areas[i].total_cmp(&areas[j]).then(j.cmp(&i)))
                .unwrap_or(0);
            let open_tri: Vec<bool> = {
                let mut o = vec![false; nt];
                for &(_, _, t) in &border {
                    o[t as usize] = true;
                }
                o
            };
            for (k, p) in pieces.iter().enumerate() {
                if k == largest {
                    continue;
                }
                let share = areas[k] / areas[largest].max(1e-300);
                let closed_piece = !p.iter().any(|&t| open_tri[t as usize]);
                let small = share < options.small_piece;
                report.loose_pieces.push(b.item(
                    HealKind::LoosePiece,
                    areas[k],
                    p.clone(),
                    Vec::new(),
                    Vec::new(),
                    if small {
                        Repair::RemovePieces
                    } else {
                        Repair::Keep
                    },
                    false,
                    vec![
                        p.len() as f64,
                        areas[k],
                        share,
                        if closed_piece { 1.0 } else { 0.0 },
                    ],
                ));
            }
        }
    }
    control.step(0.9)?;

    // 9. almost planar patches
    if let Some(patches) = options.patches {
        let mut by_patch: Vec<(i32, u32)> = patches
            .iter()
            .enumerate()
            .take(nt)
            .map(|(t, &p)| (p, t as u32))
            .collect();
        by_patch.sort_unstable();
        let mut k = 0;
        while k < by_patch.len() {
            let mut j = k + 1;
            while j < by_patch.len() && by_patch[j].0 == by_patch[k].0 {
                j += 1;
            }
            let tris: Vec<u32> = by_patch[k..j].iter().map(|x| x.1).collect();
            let mut pts: Vec<u32> = tris.iter().flat_map(|&t| triangles[t as usize]).collect();
            pts.sort_unstable();
            pts.dedup();
            let bb = bounds_of(points, pts.iter().copied());
            let size = norm(sub(bb[1], bb[0]));
            let (_, _, off) = best_plane(points, &pts);
            if size > 0.0 && off > 1e-9 * size && off < options.almost_planar * size {
                let n = tris.len() as f64;
                let mut item = b.item(
                    HealKind::AlmostPlanar,
                    off,
                    tris,
                    pts,
                    Vec::new(),
                    Repair::Flatten,
                    false,
                    vec![n, off, off / size],
                );
                item.numbers.push(by_patch[k].0 as f64);
                report.almost_planar.push(item);
            }
            k = j;
        }
    }

    // 10. self-intersections
    if options.self_intersections {
        report.self_intersections =
            crate::intersect::intersection_items(points, triangles, &topo, &b_for(&b), control)?;
        report.intersections_checked = true;
    }

    report.number();
    control.step(1.0)?;
    Ok(report)
}

/// The parts of the builder the intersection check needs.
pub(crate) struct ItemMaker<'a> {
    pub points: &'a [Point],
    pub triangles: &'a [[u32; 3]],
    pub cell: f64,
    pub cad_faces: Option<&'a [u32]>,
}

fn b_for<'a>(b: &Builder<'a>) -> ItemMaker<'a> {
    ItemMaker {
        points: b.points,
        triangles: b.triangles,
        cell: b.cell,
        cad_faces: b.cad_faces,
    }
}

impl ItemMaker<'_> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn item(
        &self,
        kind: HealKind,
        size: f64,
        triangles: Vec<u32>,
        points: Vec<u32>,
        edges: Vec<[u32; 2]>,
        default_option: Repair,
        stops_mesh: bool,
        numbers: Vec<f64>,
    ) -> HealItem {
        Builder {
            points: self.points,
            triangles: self.triangles,
            cell: self.cell,
            cad_faces: self.cad_faces,
        }
        .item(
            kind,
            size,
            triangles,
            points,
            edges,
            default_option,
            stops_mesh,
            numbers,
        )
    }
}
