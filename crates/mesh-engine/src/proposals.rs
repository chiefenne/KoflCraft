//! Patch proposals on a bare closed STL (BC-03): KoflCraft splits the
//! surface into the faces an engineer would name, says what each one is
//! (plane, cylinder, sphere, freeform), which ones look like openings and
//! which lie on a side of the bounding box, and writes a patch map an agent
//! or a person only has to rename and give roles, instead of picking
//! triangles.
//!
//! Method (clean room, from the papers only):
//! 1. Regions: facets connected across smooth edges, the edges whose
//!    dihedral turn is at most the feature angle (sharp-edge segmentation,
//!    as in the feature-edge step of hierarchical face clustering, Garland,
//!    Willmott and Heckbert 2001).
//! 2. Primitive per region from the area-weighted Gauss map, the tensor
//!    N = Σ a n nᵀ of the facet normals (Attene, Falcidieno and Spagnuolo
//!    2006, "Hierarchical mesh segmentation based on fitting primitives";
//!    the normal-cone tests of Lukács, Martin and Marshall 1998):
//!    - plane: every normal within `plane_angle_deg` of the mean;
//!    - cylinder: the normals are perpendicular to one axis (the eigenvector
//!      of the smallest eigenvalue of N), the normal lines meet the axis and
//!      the corners keep one distance from it;
//!    - sphere: the normal lines meet in one point and the corners keep one
//!      distance from it;
//!    - otherwise freeform.
//!
//!    The axis and centre are the least-squares points of the normal lines,
//!    the radius the mean corner distance; the relative spread of the corner
//!    distances is the evidence of the fit.
//! 3. Openings are the planar regions the port detection (ports.rs) ranks as
//!    round pipe end caps (score at least 0.9), or planar caps whose whole
//!    rim turns away at 60° to 120° into one surrounding wall region (the
//!    end of a pipe of any section). Box sides are the other planes on a
//!    side of the bounding box. Both get no role: which opening is the
//!    inlet, and whether a box side is a wall, a symmetry plane or a far
//!    field, is the engineer's call.
//! 4. A sector: a part cut out of a body that repeats round an axis, as a
//!    bowl or a chamber meshed as one eighth. Its two cut faces are plane
//!    faces the whole part lies behind, they stand at a whole fraction of
//!    a turn (360° / n), they meet on the axis (the line their planes meet
//!    in), each is the other turned about it (the same area, centroid and
//!    extent along and across the axis), and the same faces of the part
//!    end on both, as the walls of such a body run from one cut to the
//!    other. The part is taken as a sector when exactly one pair of its
//!    faces is like that. Pipe ends are never cut faces, so the two ends
//!    of a bend stay openings; the outer walls of a mitred elbow fail the
//!    last test (each ends on its own pipe end). The two faces are
//!    proposed as `symmetry_1` and `symmetry_2` with the role symmetry,
//!    one patch per plane because a flow solver wants a symmetry patch
//!    flat. Two such faces that do not meet (a hub between them) are told
//!    from the two ends of a bent duct by a wall inside the part that
//!    touches neither of them and joins two of the faces that end on both:
//!    the vane of one passage of a vaned wheel, between its hub and its
//!    shroud. They are proposed as `periodic_1` and `periodic_2`, a
//!    periodic pair turned about the axis (BC-04), as a wheel's passage
//!    repeats; without such a wall the part (a ring, a bend) gets no
//!    proposal. A face of such a passage that ends on both cut faces and
//!    that the vane does not stand on is an opening, plane or not: the
//!    vane stands on the hub and the shroud, and the flow of a radial
//!    wheel leaves through its rim, a piece of a cylinder about the
//!    axis. A general symmetry search
//!    (Mitra, Guibas and Pauly 2006, "Partial and approximate symmetry
//!    detection for 3D geometry") is not needed for this: the cut planes
//!    are faces of the part, so the candidates are few and exact.
//!
//!    A passage whose vane is swept back is cut out of its wheel along
//!    curved faces that follow the vane, and two planes cannot be its
//!    cut faces. When no pair of planes was found, two curved faces are
//!    the cut faces of such a passage when all of this holds: the same
//!    faces end on both, they do not meet and a vane joins two of those
//!    faces between them (as above); about the axis of the part's faces
//!    of revolution (its hub, shroud and rim; the line their normals
//!    meet, [`mesh_algorithms::block::sector::axis_of_revolution`]) each
//!    looks away from the other; and the first, turned by the whole
//!    fraction of a turn nearest to the angle between their centroids,
//!    lies on the second, and the second turned back on the first (the
//!    axis of that turn fitted to the two faces, as the walls' facets
//!    give it only to their chord error). They are proposed as the same
//!    periodic pair, its turn given with the pair (no planes say it).
//! 5. A half model: a part of revolution cut by one plane through its
//!    axis, as half a tank or half a chamber with a bowl. When step 4
//!    found no sector, its cut face is a plane face the whole part lies
//!    behind, the other faces turn about a line in that plane (the axis,
//!    fitted to their normals; at least half of those that can tell must,
//!    [`mesh_algorithms::block::sector::half_model`]) and the face lies on
//!    both sides of that line. A face that looks like a pipe end may be
//!    the cut face (that of half a tank does, its whole rim turning into
//!    one wall); the part is taken as a half model when exactly one of
//!    its faces is like that. Half a ring, which does not reach its axis,
//!    has two faces in the plane, each on one side of the axis: it is not
//!    told from a pipe bent by half a turn and gets no proposal. The face
//!    is proposed as `symmetry` with the role symmetry.
//!
//! Every result is deterministic: regions are ordered by their lowest facet,
//! names by kind and then area.

use std::collections::BTreeSet;

use mesh_algorithms::block::sector::{PlaneFace, Sector, axis_of_revolution, half_model};
use mesh_core::geometry::{Vec3, symmetric_eigen};
use mesh_geometry::patches::{FacetGeometry, closest_point};
use mesh_io::handoff::Motion;
use serde::Serialize;

use crate::artifact::point;
use crate::patches::{PATCH_MAP_FORMAT, PatchDef, PatchMap, PatchRole, PatchSurface, version_of};
use crate::ports::PortOptions;
use crate::{EngineError, ErrorCode};

pub const PROPOSAL_FORMAT: &str = "koflcraft.patch-proposal";
pub const DEFAULT_FEATURE_ANGLE_DEG: f64 = 30.0;
pub const DEFAULT_PLANE_ANGLE_DEG: f64 = 1.0;
/// Largest relative spread of the corner distances of a cylinder or sphere.
pub const DEFAULT_FIT_TOLERANCE: f64 = 0.02;
/// Smallest port-detection score (circularity × pipe-end rim share) of an
/// opening that is not capped by a single surrounding wall: 0.9 keeps round
/// pipe ends (≈ 1) and leaves out squares (π/4).
const OPENING_SCORE: f64 = 0.9;
/// How far 360° / angle of two cut faces may be from a whole number,
/// relative: 0.045° at 45°.
const SECTOR_ANGLE_TOLERANCE: f64 = 1e-3;
/// A facet belongs to a surface of revolution about an axis when its
/// normal leaves the plane through the axis and its centroid by at most
/// this angle (a third of the angle one flat facet spans round the axis).
const REVOLVED_DEG: f64 = 5.0;
/// A curved cut face turned by the pitch lies on its partner within this
/// share of its diagonal: the facets of the two faces need not be one
/// another's copies, and each is off the curved face by its chord error.
const TURNED_COPY_TOLERANCE: f64 = 5e-3;
/// The corners of a curved cut face that are turned onto its partner, at
/// most: every k-th corner of a face with more.
const TURNED_SAMPLES: usize = 400;
/// Rounds of the fit of the turn that carries one curved cut face onto
/// the other ([`fitted_turn`]); it stops earlier once a round moves no
/// corner by more than 1e-13 of the face's size.
const TURN_ROUNDS: usize = 8;

/// Options of a proposal.
#[derive(Clone, Copy, Debug)]
pub struct ProposalOptions {
    pub feature_angle_deg: f64,
    pub plane_angle_deg: f64,
    pub fit_tolerance: f64,
    /// Join every region that is neither an opening nor a box side into
    /// one patch `walls`.
    pub merge_walls: bool,
}

impl Default for ProposalOptions {
    fn default() -> Self {
        Self {
            feature_angle_deg: DEFAULT_FEATURE_ANGLE_DEG,
            plane_angle_deg: DEFAULT_PLANE_ANGLE_DEG,
            fit_tolerance: DEFAULT_FIT_TOLERANCE,
            merge_walls: true,
        }
    }
}

/// What a region is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    Plane,
    Cylinder,
    Sphere,
    Freeform,
}

/// What the proposal thinks a region is for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Suggestion {
    /// A planar disc at the end of a pipe, or a face of a wheel's passage
    /// that its vane does not stand on: an inlet or an outlet.
    Opening,
    /// A plane on a side of the bounding box: a symmetry plane, a far
    /// field, an opening of a channel, or a wall.
    BoxSide,
    /// One of the two cut faces of a sector, or the cut face of a half
    /// model ([`SectorCuts`]): a symmetry plane.
    SectorCut,
    /// Everything else.
    Wall,
}

/// One region and its evidence.
#[derive(Clone, Debug, Serialize)]
pub struct Region {
    /// Index in file order of the lowest facet.
    pub id: usize,
    /// The patch the region was put in.
    pub patch: String,
    pub kind: Kind,
    pub suggestion: Suggestion,
    pub facets: usize,
    pub area: f64,
    /// Area-weighted centroid.
    pub centre: [f64; 3],
    /// Outward normal of a plane.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub normal: Option<[f64; 3]>,
    /// Unit axis of a cylinder.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// A point on the axis of a cylinder, the centre of a sphere.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis_point: Option<[f64; 3]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub radius: Option<f64>,
    /// Cylinder: length along the axis.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// Largest normal deviation (plane) or relative radius spread
    /// (cylinder, sphere): how well the primitive fits.
    pub fit_error: f64,
    /// `xmin` … `zmax` for a box side.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub box_side: Option<&'static str>,
    /// Port-detection score of an opening (1 for a round pipe end).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub opening_score: Option<f64>,
    pub bounds: [[f64; 3]; 2],
    /// Ids of the regions across its rim, in increasing order.
    pub neighbours: Vec<usize>,
    #[serde(skip)]
    pub members: Vec<usize>,
    /// The regions across its rim as positions in the list of regions.
    #[serde(skip)]
    pub around: Vec<usize>,
}

/// The sector a part is, when it is one: cut out of a body that repeats
/// round an axis, between two plane faces through that axis, or cut in
/// half by one plane through it (a half model: 180°, two to the whole
/// part, one patch).
#[derive(Clone, Debug, Serialize)]
pub struct SectorCuts {
    /// A point on the axis: the line the planes of the two cut faces meet
    /// in, the line one curved cut face of a passage is turned about onto
    /// the other, or the line in the cut plane of a half model that its
    /// walls turn about.
    pub axis_point: [f64; 3],
    /// Unit vector along the axis; the angle runs counter-clockwise about
    /// it from the first cut face to the second, through the part.
    pub axis: [f64; 3],
    pub angle_deg: f64,
    /// How many sectors make the whole part: 360° / angle.
    pub count: usize,
    /// The patches of the cut faces: two of a sector, one of a half model.
    pub patches: Vec<String>,
    /// The share of the other faces' area that is a surface of revolution
    /// about the axis: 1 for a body of revolution.
    pub revolved: f64,
    /// The cut faces do not meet and a wall inside the part joins two of
    /// the faces that end on both (a vane between hub and shroud): one
    /// passage of a vaned wheel, its cut faces a periodic pair.
    pub paired: bool,
}

/// The proposal: the regions and the map built from them.
#[derive(Clone, Debug, Serialize)]
pub struct Proposal {
    pub format: &'static str,
    pub feature_angle_deg: f64,
    pub regions: Vec<Region>,
    /// The sector the part is, when its two cut faces were found.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sector: Option<SectorCuts>,
    /// Patches whose role the proposal could not guess.
    pub needs_role: Vec<String>,
    #[serde(skip)]
    pub map: PatchMap,
}

fn invalid(m: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, m)
}

fn outer(u: Vec3, w: f64, m: &mut [[f64; 3]; 3]) {
    let u = [u.x, u.y, u.z];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] += w * u[i] * u[j];
        }
    }
}

fn solve(m: [[f64; 3]; 3], b: Vec3) -> Option<Vec3> {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(m);
    let scale = m.iter().flatten().map(|x| x.abs()).fold(0.0, f64::max);
    if d.is_nan() || d.abs() <= 1e-12 * scale.powi(3) {
        return None;
    }
    let b = [b.x, b.y, b.z];
    let mut x = [0.0; 3];
    for (k, xk) in x.iter_mut().enumerate() {
        let mut mk = m;
        for i in 0..3 {
            mk[i][k] = b[i];
        }
        *xk = det(mk) / d;
    }
    Some(Vec3::new(x[0], x[1], x[2]))
}

/// The point nearest (least squares, area-weighted) to the lines through
/// the facet centroids along the facet normals, restricted to the plane
/// perpendicular to `axis` when given (then the point is on the axis).
fn normal_line_point(
    surface: &PatchSurface,
    members: &[usize],
    axis: Option<Vec3>,
) -> Option<Vec3> {
    let g = &surface.geometry;
    let mut m = [[0.0; 3]; 3];
    let mut b = Vec3::ZERO;
    for &f in members {
        let n = g.normals[f];
        let a = g.areas[f];
        // projector I − n nᵀ (− d dᵀ)
        let mut p = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        outer(n, -1.0, &mut p);
        if let Some(d) = axis {
            outer(d, -1.0, &mut p);
        }
        let c = g.centroids[f];
        let pc = Vec3::new(
            p[0][0] * c.x + p[0][1] * c.y + p[0][2] * c.z,
            p[1][0] * c.x + p[1][1] * c.y + p[1][2] * c.z,
            p[2][0] * c.x + p[2][1] * c.y + p[2][2] * c.z,
        );
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += a * p[i][j];
            }
        }
        b = b + pc * a;
    }
    if let Some(d) = axis {
        // pin the free direction along the axis to the area centroid
        let total: f64 = members.iter().map(|&f| g.areas[f]).sum();
        let centre = members
            .iter()
            .fold(Vec3::ZERO, |s, &f| s + g.centroids[f] * g.areas[f])
            / total;
        outer(d, total, &mut m);
        b = b + d * (total * d.dot(centre));
    }
    solve(m, b)
}

fn vec3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// A cut face of a sector seen in its own half-plane through the axis:
/// area, centroid and extent in (distance from the axis, height along it).
#[derive(Clone, Copy)]
struct Meridian {
    area: f64,
    centroid: [f64; 2],
    lo: [f64; 2],
    hi: [f64; 2],
}

impl Meridian {
    fn of(g: &FacetGeometry, facets: impl Iterator<Item = usize>, s: &Sector) -> Self {
        let at = |x: Vec3| [s.radius(x), (x - s.origin).dot(s.axis)];
        let mut m = Meridian {
            area: 0.0,
            centroid: [0.0; 2],
            lo: [f64::INFINITY; 2],
            hi: [f64::NEG_INFINITY; 2],
        };
        for f in facets {
            let a = g.areas[f];
            let c = at(g.centroids[f]);
            m.area += a;
            for k in 0..2 {
                m.centroid[k] += a * c[k];
            }
            for v in g.corners(f) {
                let p = at(v);
                for k in 0..2 {
                    m.lo[k] = m.lo[k].min(p[k]);
                    m.hi[k] = m.hi[k].max(p[k]);
                }
            }
        }
        for k in 0..2 {
            m.centroid[k] /= m.area.max(f64::MIN_POSITIVE);
        }
        m
    }

    /// The two faces are the same within `fit`: of the area, and of the
    /// face's diagonal for the centroid and the extent.
    fn like(&self, o: &Meridian, fit: f64) -> bool {
        let size = (self.hi[0] - self.lo[0]).hypot(self.hi[1] - self.lo[1]);
        let near = |a: [f64; 2], b: [f64; 2]| (0..2).all(|k| (a[k] - b[k]).abs() <= fit * size);
        (self.area - o.area).abs() <= fit * self.area.max(o.area)
            && near(self.centroid, o.centroid)
            && near(self.lo, o.lo)
            && near(self.hi, o.hi)
    }
}

/// The share of the area of `facets` that is a surface of revolution about
/// the axis of `s`: facets whose normal lies in the plane through the axis
/// and their centroid, within [`REVOLVED_DEG`].
fn revolved_share(g: &FacetGeometry, facets: impl Iterator<Item = usize>, s: &Sector) -> f64 {
    let sin = REVOLVED_DEG.to_radians().sin();
    let (mut all, mut round) = (0.0, 0.0);
    for f in facets {
        let around = s.axis.cross(g.centroids[f] - s.origin);
        let l = around.length();
        all += g.areas[f];
        // a facet on the axis has no direction round it to lean in
        if l <= 0.0 || (g.normals[f].dot(around) / l).abs() <= sin {
            round += g.areas[f];
        }
    }
    if all > 0.0 { round / all } else { 1.0 }
}

/// Whether a wall inside the part touches neither of two cut faces (their
/// regions `a` and `b`) and joins two of the faces that end on both
/// (`rim`): the vane of a passage between its hub and its shroud. The
/// regions clear of the cut faces are taken together where they meet (a
/// vane is split at its sharp nose and tail).
fn vane_between(regions: &[Region], a: &[usize], b: &[usize], rim: &BTreeSet<usize>) -> bool {
    let inside = |r: usize| !a.contains(&r) && !b.contains(&r) && !rim.contains(&r);
    let mut seen = vec![false; regions.len()];
    for start in (0..regions.len()).filter(|&r| inside(r)) {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let (mut stack, mut joined) = (vec![start], BTreeSet::new());
        while let Some(r) = stack.pop() {
            for &q in &regions[r].around {
                if rim.contains(&q) {
                    joined.insert(q);
                } else if inside(q) && !seen[q] {
                    seen[q] = true;
                    stack.push(q);
                }
            }
        }
        if joined.len() >= 2 {
            return true;
        }
    }
    false
}

/// The faces of a passage that end on both cut faces (`rim`) and that no
/// wall inside the part touches (no region clear of the cut faces `a` and
/// `b` and of the rim): the vane stands on the hub and the shroud, so
/// these are the openings of the passage.
fn open_rim(regions: &[Region], a: &[usize], b: &[usize], rim: &BTreeSet<usize>) -> Vec<usize> {
    let inside = |r: usize| !a.contains(&r) && !b.contains(&r) && !rim.contains(&r);
    rim.iter()
        .copied()
        .filter(|&r| !regions[r].around.iter().any(|&q| inside(q)))
        .collect()
}

/// What [`sector_cuts`] finds: the sector, the regions of its first and
/// its second cut face, whether they are the cut faces of a passage of a
/// vaned wheel, which do not meet, and then the faces of the passage its
/// vane does not stand on ([`open_rim`]).
type FoundCuts = (Sector, [Vec<usize>; 2], bool, Vec<usize>);

/// The two cut faces of a sector (step 4 of the module's method). `None`
/// when no pair of plane faces is like the cut faces of a sector, or more
/// than one is.
fn sector_cuts(g: &FacetGeometry, regions: &[Region], tol: f64, fit: f64) -> Option<FoundCuts> {
    // the plane faces the whole part lies behind, the regions of one plane
    // together: unit normal, a point, Σ area × centroid, area, regions
    let mut planes: Vec<(Vec3, Vec3, Vec3, f64, Vec<usize>)> = Vec::new();
    for (r, region) in regions.iter().enumerate() {
        let (Some(normal), false) = (region.normal, region.suggestion == Suggestion::Opening)
        else {
            continue;
        };
        let (n, c) = (vec3(normal), vec3(region.centre));
        if let Some(p) = planes
            .iter_mut()
            .find(|p| p.0.dot(n) > 1.0 - 1e-6 && (c - p.1).dot(p.0).abs() <= tol)
        {
            p.2 = p.2 + c * region.area;
            p.3 += region.area;
            p.4.push(r);
            continue;
        }
        let behind = (0..g.len()).all(|f| g.corners(f).iter().all(|&v| (v - c).dot(n) <= tol));
        if behind {
            planes.push((n, c, c * region.area, region.area, vec![r]));
        }
    }
    let facets = |p: usize| {
        planes[p]
            .4
            .iter()
            .flat_map(|&r| regions[r].members.iter().copied())
    };
    // the regions across the rim of a plane face (positions in `regions`)
    let around = |p: usize| -> BTreeSet<usize> {
        let own = &planes[p].4;
        own.iter()
            .flat_map(|&r| regions[r].around.iter().copied())
            .filter(|r| !own.contains(r))
            .collect()
    };
    let mut found = None;
    for a in 0..planes.len() {
        for b in a + 1..planes.len() {
            // the two faces meet (on the axis), and the same other faces
            // end on both
            let (mut at_a, mut at_b) = (around(a), around(b));
            let meet = planes[b].4.iter().any(|r| at_a.contains(r));
            at_a.retain(|r| !planes[b].4.contains(r));
            at_b.retain(|r| !planes[a].4.contains(r));
            // faces that do not meet: the cut faces of a passage when a
            // wall inside joins two of the faces that end on both (a vane
            // from hub to shroud); else a ring or the two ends of a bend
            if at_a != at_b || !(meet || vane_between(regions, &planes[a].4, &planes[b].4, &at_a)) {
                continue;
            }
            let face = |p: usize| PlaneFace {
                normal: planes[p].0,
                centroid: planes[p].2 / planes[p].3,
            };
            let Some(sector) = Sector::between(face(a), face(b)) else {
                continue;
            };
            // the part lies in the wedge between the two planes: its angle
            // from their normals, which must be the one through the part
            // (and not the rest of the turn)
            let wedge = std::f64::consts::PI - planes[a].0.dot(planes[b].0).clamp(-1.0, 1.0).acos();
            let turns = std::f64::consts::TAU / wedge;
            if (sector.angle - wedge).abs() > 1e-3
                || turns.round() < 3.0
                || (turns - turns.round()).abs() > SECTOR_ANGLE_TOLERANCE * turns.round()
            {
                continue;
            }
            let (first, second) = (
                Meridian::of(g, facets(a), &sector),
                Meridian::of(g, facets(b), &sector),
            );
            if !first.like(&second, fit) {
                continue;
            }
            if found.is_some() {
                return None;
            }
            let open = match meet {
                true => Vec::new(),
                false => open_rim(regions, &planes[a].4, &planes[b].4, &at_a),
            };
            found = Some((
                sector,
                [planes[a].4.clone(), planes[b].4.clone()],
                !meet,
                open,
            ));
        }
    }
    found
}

/// The solution of a 6 x 6 system by elimination with pivoting; `None`
/// when it has none.
fn solve6(mut m: [[f64; 6]; 6], mut b: [f64; 6]) -> Option<[f64; 6]> {
    for k in 0..6 {
        let pivot = (k..6).max_by(|&i, &j| m[i][k].abs().total_cmp(&m[j][k].abs()))?;
        if m[pivot][k].is_nan() || m[pivot][k] == 0.0 {
            return None;
        }
        m.swap(k, pivot);
        b.swap(k, pivot);
        for i in k + 1..6 {
            let f = m[i][k] / m[k][k];
            for j in k..6 {
                m[i][j] -= f * m[k][j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = [0.0; 6];
    for k in (0..6).rev() {
        let rest: f64 = (k + 1..6).map(|j| m[k][j] * x[j]).sum();
        x[k] = (b[k] - rest) / m[k][k];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// `x` turned about the direction of `w` by its length (radians).
fn spun(x: Vec3, w: Vec3) -> Vec3 {
    let angle = w.length();
    if angle == 0.0 {
        return x;
    }
    let d = w / angle;
    x * angle.cos() + d.cross(x) * angle.sin() + d * (d.dot(x) * (1.0 - angle.cos()))
}

/// The turn that carries the curved face `from` onto the face `to`: the
/// line it is about, as a point and a unit direction along `near.axis`.
///
/// The axis of the walls (`near`, with the pitch as its angle) is fitted
/// to the normals of faceted surfaces of revolution and is off by about
/// their chord error. The two cut faces say the turn themselves, as two
/// planes do by the line they meet in: starting from the turn about that
/// axis, the rigid motion is moved, round by round, by the small turn and
/// shift that bring the turned corners of `from` nearest to the planes of
/// the facets of `to` they are closest to (point-to-plane registration,
/// Chen and Medioni 1992, "Object modelling by registration of multiple
/// range images"); a face that can slide along itself leaves some of the
/// six numbers open, and the damped system then keeps them at nil. The
/// motion found is a turn about a line with, at most, a small shift along
/// it; the line is the axis, the angle stays the pitch (the caller checks
/// that the turn by the pitch about it lays the faces on each other).
/// `None` when the motion found is no turn.
fn fitted_turn(
    g: &FacetGeometry,
    from: &[usize],
    to: &[usize],
    near: &Sector,
    size: f64,
) -> Option<(Vec3, Vec3)> {
    let corners: Vec<Vec3> = from.iter().flat_map(|&f| g.corners(f)).collect();
    let stride = corners.len().div_ceil(TURNED_SAMPLES).max(1);
    // the motion as the images of the corners' start: a turn `w` about the
    // point `c` and a shift `t`, after the turn about the walls' axis
    let start: Vec<Vec3> = corners
        .iter()
        .step_by(stride)
        .map(|&v| near.rotate(v, near.angle))
        .collect();
    let c = start.iter().fold(Vec3::ZERO, |s, &p| s + p) / start.len().max(1) as f64;
    // the motion so far: x -> spun(x - c, w) + c + t, composed round by round
    let (mut basis, mut shift) = (
        [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        Vec3::ZERO,
    );
    let apply = |basis: &[Vec3; 3], shift: Vec3, x: Vec3| {
        let d = x - c;
        basis[0] * d.x + basis[1] * d.y + basis[2] * d.z + c + shift
    };
    for _ in 0..TURN_ROUNDS {
        let mut m = [[0.0; 6]; 6];
        let mut rhs = [0.0; 6];
        for &x in &start {
            let p = apply(&basis, shift, x);
            let Some((q, n)) = to
                .iter()
                .map(|&f| (closest_point(p, g.corners(f)), g.normals[f]))
                .min_by(|a, b| (a.0 - p).length().total_cmp(&(b.0 - p).length()))
            else {
                return None;
            };
            let arm = (p - c).cross(n);
            let row = [arm.x, arm.y, arm.z, n.x, n.y, n.z];
            let gap = n.dot(p - q);
            for i in 0..6 {
                for j in 0..6 {
                    m[i][j] += row[i] * row[j];
                }
                rhs[i] -= row[i] * gap;
            }
        }
        // damped: what the faces leave open stays at nil (the turns are
        // weighed in the size squared)
        let trace: f64 = (0..6).map(|i| m[i][i]).sum();
        for (i, row) in m.iter_mut().enumerate() {
            row[i] += 1e-12 * trace * if i < 3 { 1.0 } else { 1.0 / (size * size) }.min(1.0);
        }
        let x = solve6(m, rhs)?;
        let (w, t) = (Vec3::new(x[0], x[1], x[2]), Vec3::new(x[3], x[4], x[5]));
        basis = basis.map(|e| spun(e, w));
        shift = spun(shift, w) + t;
        if w.length() * size + t.length() <= 1e-13 * size {
            break;
        }
    }
    // the whole motion: the turn about the walls' axis, then the fitted
    // one; its linear part by the images of the unit vectors
    let whole = |x: Vec3| apply(&basis, shift, near.rotate(x, near.angle));
    let zero = whole(Vec3::ZERO);
    let image = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
    .map(|e| whole(e) - zero);
    // the axis of a turn from the part of its matrix that changes sign
    // when it is turned over, the angle from that and the trace
    let twice = Vec3::new(
        image[1].z - image[2].y,
        image[2].x - image[0].z,
        image[0].y - image[1].x,
    );
    let sin = 0.5 * twice.length();
    let cos = 0.5 * (image[0].x + image[1].y + image[2].z - 1.0);
    let angle = sin.atan2(cos);
    if sin <= 0.0 {
        return None;
    }
    let axis = twice / twice.length();
    // the point the turn leaves in place, in the plane through the origin
    // square to the axis: for the shift t there, half of t + (axis x t) /
    // tan(angle / 2)
    let across = zero - axis * zero.dot(axis);
    let fixed = (across + axis.cross(across) / (0.5 * angle).tan()) * 0.5;
    // the point of the line nearest the walls' axis point
    let origin = fixed + axis * (near.origin - fixed).dot(axis);
    Some((origin, axis))
}

/// The two cut faces of a passage cut along curved faces that follow its
/// swept vane (the second part of step 4 of the module's method). `None`
/// when no pair of curved faces is like that, or more than one is.
fn turned_cuts(g: &FacetGeometry, regions: &[Region]) -> Option<FoundCuts> {
    // the pairs of curved faces the same other faces end on, which do not
    // meet and have a vane between them
    let curved =
        |r: usize| regions[r].kind != Kind::Plane && regions[r].suggestion != Suggestion::Opening;
    let mut pairs: Vec<(usize, usize, BTreeSet<usize>)> = Vec::new();
    for a in (0..regions.len()).filter(|&r| curved(r)) {
        for b in (a + 1..regions.len()).filter(|&r| curved(r)) {
            let at_a: BTreeSet<usize> = regions[a].around.iter().copied().collect();
            let at_b: BTreeSet<usize> = regions[b].around.iter().copied().collect();
            if at_a == at_b && !at_a.contains(&b) && vane_between(regions, &[a], &[b], &at_a) {
                pairs.push((a, b, at_a));
            }
        }
    }
    let mut found = None;
    for (a, b, rim) in pairs {
        // the axis: the line the normals of the faces that end on both
        // meet (hub, shroud and rim turn about it)
        let facets: Vec<usize> = rim
            .iter()
            .flat_map(|&r| regions[r].members.iter().copied())
            .collect();
        let vertices: Vec<Vec3> = facets.iter().flat_map(|&f| g.corners(f)).collect();
        let triangles: Vec<[usize; 3]> = (0..facets.len())
            .map(|f| [3 * f, 3 * f + 1, 3 * f + 2])
            .collect();
        let Some(fitted) = axis_of_revolution(&vertices, &triangles) else {
            continue;
        };
        let frame = Sector::whole(fitted.origin, fitted.axis);
        let round = frame.axis.cross(frame.start);
        let angle_of = |x: Vec3| {
            (x - frame.origin)
                .dot(round)
                .atan2((x - frame.origin).dot(frame.start))
        };
        // the whole fraction of a turn nearest to the angle from one
        // centroid to the other
        let (ca, cb) = (vec3(regions[a].centre), vec3(regions[b].centre));
        let between = (angle_of(cb) - angle_of(ca) + std::f64::consts::PI)
            .rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI;
        let turns = std::f64::consts::TAU / between.abs();
        if !turns.is_finite() || turns.round() < 3.0 {
            continue;
        }
        let pitch = std::f64::consts::TAU / turns.round();
        // the first is the one the turn carries onto the other; each looks
        // away from the other round the axis (the mean of its normals
        // round the axis: below zero where it looks against the rising
        // angle)
        let (first, second) = if between > 0.0 { (a, b) } else { (b, a) };
        let facing = |r: usize| -> f64 {
            regions[r]
                .members
                .iter()
                .map(|&f| {
                    g.areas[f] * g.normals[f].dot(frame.axis.cross(g.centroids[f] - frame.origin))
                })
                .sum()
        };
        if !(facing(first) < 0.0 && facing(second) > 0.0) {
            continue;
        }
        let members = |r: usize| regions[r].members.iter().copied();
        let size = {
            let [lo, hi] = regions[first].bounds;
            (vec3(hi) - vec3(lo)).length()
        };
        // the turn the two faces say themselves, nearer than the walls'
        // normals give it
        let near = Sector {
            angle: pitch,
            ..frame
        };
        let (m_first, m_second): (Vec<usize>, Vec<usize>) =
            (members(first).collect(), members(second).collect());
        let Some((origin, axis)) = fitted_turn(g, &m_first, &m_second, &near, size) else {
            continue;
        };
        let frame = Sector {
            origin,
            axis,
            ..Sector::whole(origin, axis)
        };
        // the first turned by the pitch lies on the second, and the second
        // turned back on the first: how far the corners of `from`, turned
        // by `by`, lie from `to`
        let off = |from: usize, to: usize, by: f64| -> f64 {
            let corners: Vec<Vec3> = members(from).flat_map(|f| g.corners(f)).collect();
            let stride = corners.len().div_ceil(TURNED_SAMPLES).max(1);
            corners
                .iter()
                .step_by(stride)
                .map(|&v| {
                    let p = frame.rotate(v, by);
                    members(to)
                        .map(|f| (closest_point(p, g.corners(f)) - p).length())
                        .fold(f64::INFINITY, f64::min)
                })
                .fold(0.0, f64::max)
        };
        let near = TURNED_COPY_TOLERANCE * size;
        if off(first, second, pitch) > near || off(second, first, -pitch) > near {
            continue;
        }
        if found.is_some() {
            return None;
        }
        let out = vec3(regions[first].centre) - frame.origin;
        let out = out - frame.axis * out.dot(frame.axis);
        let sector = Sector {
            start: out / out.length().max(f64::MIN_POSITIVE),
            angle: pitch,
            ..frame
        };
        let open = open_rim(regions, &[first], &[second], &rim);
        found = Some((sector, [vec![first], vec![second]], true, open));
    }
    found
}

/// The cut face of a half model (step 5 of the module's method): the
/// sector of half a turn about the axis the other faces turn about, the
/// region of the face and the share of the other faces that is a surface
/// of revolution about the axis, as the blocking reports it
/// ([`mesh_algorithms::block::sector::AxisFit::revolved`]). `None` when no
/// plane face is like the cut face of a half model, or more than one is.
fn half_cut(g: &FacetGeometry, regions: &[Region], tol: f64) -> Option<(Sector, usize, f64)> {
    // the corners of every facet in turn, as the vertices of its triangle
    let vertices: Vec<Vec3> = (0..g.len()).flat_map(|f| g.corners(f)).collect();
    let triangle = |f: usize| [3 * f, 3 * f + 1, 3 * f + 2];
    let mut found = None;
    for (r, region) in regions.iter().enumerate() {
        let Some(normal) = region.normal else {
            continue;
        };
        let (n, c) = (vec3(normal), vec3(region.centre));
        // the whole part behind it
        if !(0..g.len()).all(|f| g.corners(f).iter().all(|&v| (v - c).dot(n) <= tol)) {
            continue;
        }
        let mut cut = vec![false; g.len()];
        for &f in &region.members {
            cut[f] = true;
        }
        let of = |face: bool| -> Vec<[usize; 3]> {
            (0..g.len())
                .filter(|&f| cut[f] == face)
                .map(triangle)
                .collect()
        };
        let face = PlaneFace {
            normal: n,
            centroid: c,
        };
        if let Ok((sector, fit)) = half_model(&vertices, &of(false), &of(true), face) {
            if found.is_some() {
                return None;
            }
            found = Some((sector, r, fit.revolved));
        }
    }
    found
}

impl PatchSurface {
    /// Split the surface into named, classified regions and build a map.
    pub fn propose_patches(&self, options: ProposalOptions) -> Result<Proposal, EngineError> {
        let ProposalOptions {
            feature_angle_deg,
            plane_angle_deg,
            fit_tolerance,
            merge_walls,
        } = options;
        if !feature_angle_deg.is_finite() || !(1.0..=90.0).contains(&feature_angle_deg) {
            return Err(invalid("feature_angle_deg must be from 1 to 90"));
        }
        if !plane_angle_deg.is_finite() || !(0.0..=10.0).contains(&plane_angle_deg) {
            return Err(invalid("plane_angle_deg must be from 0 to 10"));
        }
        if !fit_tolerance.is_finite() || !(0.0..=0.5).contains(&fit_tolerance) {
            return Err(invalid("fit_tolerance must be from 0 to 0.5"));
        }
        let g = &self.geometry;
        let n = g.len();
        let all = vec![true; n];
        let groups = g.regions(&all, Some(feature_angle_deg.to_radians()));
        let mut region_of = vec![0usize; n];
        for (r, members) in groups.iter().enumerate() {
            for &f in members {
                region_of[f] = r;
            }
        }
        // openings: planar discs the port detection scores as pipe ends
        let detection = self.detect_ports(PortOptions {
            planar_angle_deg: plane_angle_deg.max(0.1),
            candidates: usize::MAX / 2,
        })?;
        let bounds = self.surface.bounds();
        let (lo, hi) = (bounds.min(), bounds.max());
        let extent = bounds.extent().max_abs_component();
        let tol = 1e-6 * extent;
        let cos_plane = plane_angle_deg.to_radians().cos() - 64.0 * f64::EPSILON;

        let mut regions = Vec::with_capacity(groups.len());
        for (r, members) in groups.into_iter().enumerate() {
            let mut area = 0.0;
            let mut weighted = Vec3::ZERO;
            let mut normal_sum = Vec3::ZERO;
            let mut tensor = [[0.0; 3]; 3];
            let (mut bmin, mut bmax) = (
                Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
                Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
            );
            let mut neighbours = BTreeSet::new();
            for &f in &members {
                let a = g.areas[f];
                area += a;
                weighted = weighted + g.centroids[f] * a;
                normal_sum = normal_sum + g.normals[f] * a;
                outer(g.normals[f], a, &mut tensor);
                for v in g.corners(f) {
                    bmin = Vec3::new(bmin.x.min(v.x), bmin.y.min(v.y), bmin.z.min(v.z));
                    bmax = Vec3::new(bmax.x.max(v.x), bmax.y.max(v.y), bmax.z.max(v.z));
                }
                for &m in &g.neighbours[f] {
                    if region_of[m] != r {
                        neighbours.insert(region_of[m]);
                    }
                }
            }
            let centre = weighted / area;
            let mean = normal_sum / normal_sum.length().max(f64::MIN_POSITIVE);
            let min_cos = members
                .iter()
                .map(|&f| g.normals[f].dot(mean))
                .fold(1.0, f64::min);
            let corners = members.clone();
            let corner_spread = |distance: &dyn Fn(Vec3) -> f64| {
                let mut ds = Vec::with_capacity(3 * corners.len());
                for &f in &corners {
                    for v in g.corners(f) {
                        ds.push(distance(v));
                    }
                }
                let mean = ds.iter().sum::<f64>() / ds.len() as f64;
                let spread = ds.iter().map(|d| (d - mean).abs()).fold(0.0, f64::max);
                (mean, spread / mean.max(f64::MIN_POSITIVE))
            };
            let mut region = Region {
                id: members[0],
                patch: String::new(),
                kind: Kind::Freeform,
                suggestion: Suggestion::Wall,
                facets: members.len(),
                area,
                centre: point(centre),
                normal: None,
                axis: None,
                axis_point: None,
                radius: None,
                length: None,
                fit_error: 0.0,
                box_side: None,
                opening_score: None,
                bounds: [point(bmin), point(bmax)],
                neighbours: Vec::new(),
                members,
                around: neighbours.into_iter().collect(),
            };
            if min_cos >= cos_plane {
                region.kind = Kind::Plane;
                region.normal = Some(point(mean));
                region.fit_error = min_cos.clamp(-1.0, 1.0).acos().to_degrees();
                for (axis, name) in [
                    (0usize, ["xmin", "xmax"]),
                    (1, ["ymin", "ymax"]),
                    (2, ["zmin", "zmax"]),
                ] {
                    let comp = |v: Vec3| [v.x, v.y, v.z][axis];
                    let flat = comp(bmax) - comp(bmin) <= tol;
                    if flat && comp(mean).abs() >= cos_plane {
                        if comp(mean) < 0.0 && (comp(bmin) - comp(lo)).abs() <= tol {
                            region.box_side = Some(name[0]);
                        } else if comp(mean) > 0.0 && (comp(bmax) - comp(hi)).abs() <= tol {
                            region.box_side = Some(name[1]);
                        }
                    }
                }
            } else {
                let (values, vectors) = symmetric_eigen(tensor);
                let axis = vectors[0];
                // normals perpendicular to one axis: mean sin² of the angle
                let perpendicular = values[0] / area;
                let (sin_tol, rel) = (plane_angle_deg.to_radians().sin().max(0.01), fit_tolerance);
                let mut fitted = false;
                if perpendicular <= sin_tol * sin_tol
                    && let Some(p) = normal_line_point(self, &region.members, Some(axis))
                {
                    let radial = |v: Vec3| {
                        let w = v - p;
                        (w - axis * w.dot(axis)).length()
                    };
                    let (radius, spread) = corner_spread(&radial);
                    if spread <= rel {
                        let along: Vec<f64> = region
                            .members
                            .iter()
                            .flat_map(|&f| g.corners(f))
                            .map(|v| (v - p).dot(axis))
                            .collect();
                        let lo = along.iter().copied().fold(f64::INFINITY, f64::min);
                        let hi = along.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                        region.kind = Kind::Cylinder;
                        region.axis = Some(point(axis));
                        region.axis_point = Some(point(p + axis * ((lo + hi) / 2.0)));
                        region.radius = Some(radius);
                        region.length = Some(hi - lo);
                        region.fit_error = spread;
                        fitted = true;
                    }
                }
                if !fitted && let Some(p) = normal_line_point(self, &region.members, None) {
                    let (radius, spread) = corner_spread(&|v: Vec3| (v - p).length());
                    if spread <= rel {
                        region.kind = Kind::Sphere;
                        region.axis_point = Some(point(p));
                        region.radius = Some(radius);
                        region.fit_error = spread;
                    }
                }
            }
            regions.push(region);
        }
        // the neighbours by id, as a reader of the result finds them
        let ids: Vec<usize> = regions.iter().map(|r| r.id).collect();
        for region in &mut regions {
            region.neighbours = region.around.iter().map(|&r| ids[r]).collect();
            region.neighbours.sort_unstable();
        }
        for c in &detection.candidates {
            let r = region_of[c.members[0]];
            // a round pipe end, or a cap whose whole rim turns into one
            // surrounding wall (a pipe of any section)
            let capped = c.pipe_end_rim >= 1.0 && regions[r].around.len() == 1;
            if c.score < OPENING_SCORE && !capped {
                continue;
            }
            if regions[r].kind == Kind::Plane && regions[r].members == c.members {
                regions[r].suggestion = Suggestion::Opening;
                regions[r].opening_score = Some(c.score);
            }
        }
        // the two cut faces of a sector, whatever else they look like; a
        // vertex of a tilted plane is off it by the rounding of its
        // coordinates, so the plane is ten times as thick as a box side
        let sector = sector_cuts(g, &regions, 10.0 * tol, fit_tolerance);
        // or the two curved cut faces of a passage with a swept vane: no
        // planes say their turn, so it goes with the pair
        let (sector, turn) = match sector {
            Some(found) => (Some(found), None),
            None => {
                let found = turned_cuts(g, &regions);
                let turn = found.as_ref().map(|(s, ..)| Motion::Rotation {
                    point: point(s.origin),
                    axis: point(s.axis),
                    angle_deg: s.angle.to_degrees(),
                });
                (found, turn)
            }
        };
        // or the one cut face of a half model
        let half = match sector {
            Some(_) => None,
            None => half_cut(g, &regions, 10.0 * tol),
        };
        let paired = matches!(sector, Some((.., true, _)));
        // the openings of a passage that are no plane: a face from one
        // cut face to the other that the vane does not stand on, as the
        // rim a radial wheel's flow leaves through
        if let Some((.., open)) = &sector {
            for &r in open {
                if regions[r].suggestion == Suggestion::Wall && regions[r].box_side.is_none() {
                    regions[r].suggestion = Suggestion::Opening;
                }
            }
        }
        let cuts: Option<(Sector, Vec<Vec<usize>>)> = match (sector, half) {
            (Some((s, faces, ..)), _) => Some((s, faces.to_vec())),
            (None, Some((s, face, _))) => Some((s, vec![vec![face]])),
            (None, None) => None,
        };
        let mut cut_of: Vec<Option<usize>> = vec![None; regions.len()];
        if let Some((_, faces)) = &cuts {
            for (k, face) in faces.iter().enumerate() {
                for &r in face {
                    regions[r].suggestion = Suggestion::SectorCut;
                    cut_of[r] = Some(k);
                }
            }
        }
        // a half model has one cut face, `symmetry`; a sector two, and a
        // passage of a vaned wheel two that are a periodic pair
        let cut_name = |k: usize| match half {
            Some(_) => "symmetry".to_string(),
            None if paired => format!("periodic_{}", k + 1),
            None => format!("symmetry_{}", k + 1),
        };
        for r in &mut regions {
            if r.suggestion == Suggestion::Wall && r.box_side.is_some() {
                r.suggestion = Suggestion::BoxSide;
            }
        }
        // a component that is rounding noise reads as zero
        let tidy = |v: Vec3, scale: f64| {
            let zero = |x: f64| if x.abs() <= 1e-12 * scale { 0.0 } else { x };
            [zero(v.x), zero(v.y), zero(v.z)]
        };
        let sector = cuts.map(|(s, faces)| SectorCuts {
            axis_point: tidy(s.origin, extent),
            axis: tidy(s.axis, 1.0),
            angle_deg: s.angle.to_degrees(),
            count: (std::f64::consts::TAU / s.angle).round() as usize,
            patches: (0..faces.len()).map(cut_name).collect(),
            revolved: match half {
                Some((.., share)) => share,
                None => revolved_share(g, (0..n).filter(|&f| cut_of[region_of[f]].is_none()), &s),
            },
            paired,
        });

        // names: openings by area, box sides by side, the cut faces of a
        // sector in its order, the rest by kind
        let mut order: Vec<usize> = (0..regions.len()).collect();
        let rank = |r: &Region| r.suggestion as usize;
        order.sort_by(|&a, &b| {
            rank(&regions[a])
                .cmp(&rank(&regions[b]))
                .then(cut_of[a].cmp(&cut_of[b]))
                .then(regions[b].area.total_cmp(&regions[a].area))
                .then(regions[a].id.cmp(&regions[b].id))
        });
        let mut patches: Vec<PatchDef> = Vec::new();
        fn index_of(name: String, role: PatchRole, patches: &mut Vec<PatchDef>) -> usize {
            match patches.iter().position(|p| p.name == name) {
                Some(i) => i,
                None => {
                    patches.push(PatchDef {
                        name,
                        role,
                        source_name: None,
                        periodic: None,
                    });
                    patches.len() - 1
                }
            }
        }
        let mut patch_of = vec![0usize; regions.len()];
        let (mut openings, mut counts) = (0usize, [0usize; 4]);
        let mut sides_used: Vec<&str> = Vec::new();
        for &r in &order {
            let region = &regions[r];
            let (name, role) = match region.suggestion {
                Suggestion::Opening => {
                    openings += 1;
                    (format!("opening_{openings}"), PatchRole::Unspecified)
                }
                Suggestion::BoxSide => {
                    let side = region.box_side.unwrap_or("side");
                    let k = sides_used.iter().filter(|&&s| s == side).count();
                    sides_used.push(side);
                    let name = if k == 0 {
                        side.to_string()
                    } else {
                        format!("{side}_{}", k + 1)
                    };
                    (name, PatchRole::Unspecified)
                }
                Suggestion::SectorCut => (cut_name(cut_of[r].unwrap_or(0)), PatchRole::Symmetry),
                Suggestion::Wall if merge_walls => ("walls".to_string(), PatchRole::Wall),
                Suggestion::Wall => {
                    let k = region.kind as usize;
                    counts[k] += 1;
                    let kind = ["plane", "cylinder", "sphere", "wall"][k];
                    (format!("{kind}_{}", counts[k]), PatchRole::Wall)
                }
            };
            patch_of[r] = index_of(name, role, &mut patches);
        }
        // patch order: openings, box sides, cut faces, walls; each by area
        let mut facet_patch = vec![0usize; n];
        for (r, region) in regions.iter_mut().enumerate() {
            region.patch = patches[patch_of[r]].name.clone();
            for &f in &region.members {
                facet_patch[f] = patch_of[r];
            }
        }
        let mut map = PatchMap {
            format: PATCH_MAP_FORMAT.into(),
            format_version: version_of(&[], self.resolution).into(),
            resolution: self.resolution,
            source_sha256: self.sha256.clone(),
            facet_count: n,
            patches,
            facet_patch,
        };
        self.check(&map)?;
        // the cut faces of a passage: from symmetry planes to the pair,
        // the first turned onto the second about the line their planes
        // meet in
        if paired {
            map = self.set_periodic(&map, &cut_name(0), &cut_name(1), turn)?.0;
        }
        let needs_role = map
            .patches
            .iter()
            .filter(|p| p.role == PatchRole::Unspecified)
            .map(|p| p.name.clone())
            .collect();
        Ok(Proposal {
            format: PROPOSAL_FORMAT,
            feature_angle_deg,
            regions,
            sector,
            needs_role,
            map,
        })
    }
}
