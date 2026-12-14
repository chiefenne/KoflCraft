//! One wall for everyone (K3 of the blocking editor, BS-39): the curved
//! wall KoflCraft grids on, as the surface that MurmelCraft's editor snaps
//! corners to, casts the pointer's ray at and cuts sections from.
//!
//! A [`Wall`] is one STL or STEP surface of a topology file. Its shape is
//! the grid's own: the facets curved by Phong tessellation (Boubekeur and
//! Alexa, SIGGRAPH Asia 2008) with creases kept sharp, or the exact STEP
//! faces ([`mesh_algorithms::block::attach::TriSurface`]). Its lines are the
//! surface's creases (STL) or edges (STEP), numbered as `block.check` lists
//! them under `surface_edges`, each as the smooth curve the grid slides
//! nodes along. Its line corners are where lines end or meet.
//!
//! What it answers, each down the surface's triangle tree:
//! - [`Wall::snap`]: the point a corner goes to and the kind of tie it gets
//!   there (line corner, line, triangle corner, wall), as card 7 of the
//!   plan orders them;
//! - [`Wall::ray`]: the first hit of the pointer's ray;
//! - [`Wall::closest`], [`Wall::normal`], [`Wall::inset_normal`]: the
//!   point and the normal, plain or smoothed for an inset;
//! - [`Wall::gap`], [`Wall::place`], [`check_ties`]: whether a tied corner
//!   lies on its target, and the point it goes to when it is dragged;
//! - [`Wall::cut`], [`Wall::section`], [`Wall::duct_normal`],
//!   [`Wall::square`], [`Wall::march`], [`Wall::section_corners`]: the
//!   sections of a duct ([`duct`]).
//!
//! Exact surfaces have no triangles: the ray, the cuts and triangle
//! corners find nothing on them yet; closest points, normals, lines and
//! the tie check work on both.

mod duct;
#[cfg(test)]
mod tests;

use std::collections::BTreeSet;

use mesh_algorithms::block::MESH_VERTEX_TOLERANCE;
use mesh_algorithms::block::attach::{SHARP_DEG, TriSurface, smooth_triangles, unit};
use mesh_algorithms::block::edges::EdgeClass;
use mesh_algorithms::block::feature::FeatureCurve;
use mesh_core::block::Exact;
use mesh_core::geometry::Vec3;
use serde::Serialize;
use serde_json::{Value, json};

pub use duct::{March, MarchStop, Section};

use crate::file::{SurfaceShape, TopologyFile};
use crate::recipe::{FixedPoint, Tie};

/// The kind of tie a snapped point gets (BE-31).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum TieKind {
    /// Where lines end or meet: the corner stays there.
    LineCorner,
    /// On a line: the corner slides along it.
    Line,
    /// A corner of the STL's triangles: the corner stays there.
    TriangleCorner,
    /// On the wall: the corner slides on it.
    Wall,
}

/// A point on the wall and what it is tied to there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallPoint {
    pub point: Vec3,
    /// The wall's unit normal there (by the turn of the triangles, or the
    /// outward normal of the STEP faces).
    pub normal: Vec3,
    pub kind: TieKind,
    /// The line, for [`TieKind::Line`].
    pub line: Option<usize>,
    /// How far the point asked about lies from `point`.
    pub distance: f64,
}

impl WallPoint {
    /// The tie of a corner put here, on the surface named `surface`.
    pub fn tie(&self, surface: &str) -> Tie {
        let surface = surface.to_string();
        match self.kind {
            TieKind::LineCorner => Tie::Fixed {
                surface,
                at: FixedPoint::LineCorner,
            },
            TieKind::TriangleCorner => Tie::Fixed {
                surface,
                at: FixedPoint::TriangleCorner,
            },
            TieKind::Line => match self.line {
                Some(line) => Tie::Line { surface, line },
                None => Tie::Wall { surface },
            },
            TieKind::Wall => Tie::Wall { surface },
        }
    }
}

/// What a corner snaps to (card 7: lines first, then the wall; triangle
/// corners off unless asked for).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Snap {
    /// How far from the point asked about a line corner, a line or a
    /// triangle corner still catches it.
    pub reach: f64,
    /// Snap to line corners and lines.
    pub lines: bool,
    /// Snap to the STL's triangle corners.
    pub triangle_corners: bool,
}

impl Snap {
    /// Lines on, triangle corners off, within `reach`.
    pub fn new(reach: f64) -> Self {
        Self {
            reach,
            lines: true,
            triangle_corners: false,
        }
    }
}

/// The first hit of a ray on the wall.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallHit {
    /// The distance along the ray, in lengths of its direction, to the
    /// flat triangle hit.
    pub distance: f64,
    /// The point on the curved wall over the hit.
    pub point: Vec3,
    pub normal: Vec3,
    pub triangle: usize,
}

/// A line of the wall: a crease of the STL or an edge of the STEP faces.
#[derive(Clone, Debug)]
pub struct WallLine {
    /// Its number, as `block.check` lists it under `surface_edges`.
    pub id: usize,
    /// Kept (the grid stays on it) or relaxed.
    pub kept: bool,
    pub curve: FeatureCurve,
}

/// Why a tied corner cannot be put on its tie, or does not lie on it.
#[derive(Clone, Debug, PartialEq)]
pub enum TieProblem {
    /// The tie names a surface whose facets or faces are not read, or that
    /// is no STL or STEP surface.
    NotRead,
    /// The line number is not one of the surface's lines.
    UnknownLine { line: usize, lines: usize },
    /// The surface has no line corner.
    NoLineCorner,
    /// The surface has no triangles (a STEP surface).
    NoTriangles,
    /// The corner lies further from its target than the tolerance.
    OffTarget { gap: f64, tolerance: f64 },
}

impl TieProblem {
    /// The word of the problem, as the check lists it.
    pub fn word(&self) -> &'static str {
        match self {
            Self::NotRead => "not_read",
            Self::UnknownLine { .. } => "unknown_line",
            Self::NoLineCorner => "no_line_corner",
            Self::NoTriangles => "no_triangles",
            Self::OffTarget { .. } => "off_target",
        }
    }
}

/// One STL or STEP surface of a topology, as the wall corners and edges
/// are tied to.
#[derive(Clone, Debug)]
pub struct Wall {
    name: String,
    surface: TriSurface,
    lines: Vec<WallLine>,
    line_corners: Vec<Vec3>,
    diagonal: f64,
}

fn box_diagonal(points: &[Vec3]) -> f64 {
    let Some(&first) = points.first() else {
        return 0.0;
    };
    let (mut lo, mut hi) = (first, first);
    for p in points {
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (hi - lo).length()
}

impl Wall {
    /// The wall of STL facets on welded `vertices` (as `block.check` reads
    /// them), with the engineer's keep and relax choices of its creases.
    pub fn from_triangles(
        name: &str,
        vertices: Vec<Vec3>,
        triangles: Vec<[usize; 3]>,
        keep: &[usize],
        relax: &[usize],
    ) -> Self {
        let diagonal = box_diagonal(&vertices);
        let surface = smooth_triangles(vertices, triangles, SHARP_DEG);
        Self::with_surface(name, surface, keep, relax, diagonal)
    }

    /// The wall of exact STEP faces; `samples` are points on them (the
    /// sample points a loader keeps with the faces), for the wall's size.
    pub fn from_exact(
        name: &str,
        exact: Exact,
        samples: &[Vec3],
        keep: &[usize],
        relax: &[usize],
    ) -> Self {
        let surface = TriSurface::from_exact(exact);
        Self::with_surface(name, surface, keep, relax, box_diagonal(samples))
    }

    fn with_surface(
        name: &str,
        mut surface: TriSurface,
        keep: &[usize],
        relax: &[usize],
        diagonal: f64,
    ) -> Self {
        surface.classify_edges(&[], keep, relax);
        let lines: Vec<WallLine> = surface
            .edge_classes()
            .unwrap_or_default()
            .iter()
            .filter_map(|c| {
                Some(WallLine {
                    id: c.id,
                    kept: c.class == EdgeClass::Keep,
                    curve: surface.edge_curve(c.id)?,
                })
            })
            .collect();
        let tol = 1e-7 * diagonal;
        let mut line_corners: Vec<Vec3> = Vec::new();
        for l in lines.iter().filter(|l| !l.curve.closed) {
            let n = l.curve.segment_count() as f64;
            for p in [l.curve.at(0.0), l.curve.at(n)] {
                if line_corners.iter().all(|q| (*q - p).length() > tol) {
                    line_corners.push(p);
                }
            }
        }
        Self {
            name: name.to_string(),
            surface,
            lines,
            line_corners,
            diagonal,
        }
    }

    /// The surface's name in the topology file.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The smooth surface itself (its triangles, its tree).
    pub fn surface(&self) -> &TriSurface {
        &self.surface
    }

    /// Its lines, in the order of their numbers.
    pub fn lines(&self) -> &[WallLine] {
        &self.lines
    }

    /// The line numbered `id`.
    pub fn line(&self, id: usize) -> Option<&WallLine> {
        self.lines.iter().find(|l| l.id == id)
    }

    /// Where lines end or meet.
    pub fn line_corners(&self) -> &[Vec3] {
        &self.line_corners
    }

    /// The diagonal of the wall's box.
    pub fn diagonal(&self) -> f64 {
        self.diagonal
    }

    /// How far a tied corner may lie from its target:
    /// [`MESH_VERTEX_TOLERANCE`] of the wall's diagonal, as the grid
    /// judges corners on surfaces.
    pub fn tolerance(&self) -> f64 {
        MESH_VERTEX_TOLERANCE * self.diagonal
    }

    /// The closest point of the curved wall to `p`, tied to the wall.
    pub fn closest(&self, p: Vec3) -> Option<WallPoint> {
        let (point, normal) = self.surface.closest(p)?;
        Some(WallPoint {
            point,
            normal,
            kind: TieKind::Wall,
            line: None,
            distance: (p - point).length(),
        })
    }

    /// The wall's unit normal at its closest point to `p`.
    pub fn normal(&self, p: Vec3) -> Option<Vec3> {
        self.surface.closest(p).map(|(_, n)| n)
    }

    /// The wall's normal at its closest point to `p`, averaged (by area)
    /// over the triangles within `radius` that face the same way (within
    /// about 41 degrees, so a crease close by does not tip it), and turned
    /// to the side of `toward` when given: the direction an inset moves a
    /// corner off the wall. Without triangles, the plain normal.
    pub fn inset_normal(&self, p: Vec3, radius: f64, toward: Option<Vec3>) -> Option<Vec3> {
        let (q, n0) = self.surface.closest(p)?;
        let turn = |n: Vec3| match toward {
            Some(w) if n.dot(w) < 0.0 => n * -1.0,
            _ => n,
        };
        let reference = turn(n0);
        let s = &self.surface;
        let mut sum = Vec3::ZERO;
        s.near(q, radius, |t| {
            let [a, b, c] = s.triangles()[t].map(|v| s.vertices()[v]);
            if ((a + b + c) / 3.0 - q).length() >= radius {
                return;
            }
            let area = (b - a).cross(c - a);
            if let Some(n) = unit(area).map(turn)
                && n.dot(reference) > 0.75
            {
                sum = sum + n * area.length();
            }
        });
        Some(unit(sum).unwrap_or(reference))
    }

    /// The first hit of the ray from `origin` along `direction` on the
    /// wall, and the point of the curved wall over it.
    pub fn ray(&self, origin: Vec3, direction: Vec3) -> Option<WallHit> {
        let hit = self.surface.ray(origin, direction)?;
        let (point, normal) = self.surface.phong(hit.triangle, hit.barycentric)?;
        Some(WallHit {
            distance: hit.distance,
            point,
            normal,
            triangle: hit.triangle,
        })
    }

    /// The nearest line corner to `p`.
    fn nearest_line_corner(&self, p: Vec3) -> Option<(Vec3, f64)> {
        self.line_corners
            .iter()
            .map(|&c| (c, (c - p).length()))
            .min_by(|a, b| a.1.total_cmp(&b.1))
    }

    /// The nearest point of any line to `p`: line number, point, distance.
    fn nearest_line(&self, p: Vec3) -> Option<(usize, Vec3, f64)> {
        self.lines
            .iter()
            .filter_map(|l| {
                let q = l.curve.closest(p)?.point;
                Some((l.id, q, (q - p).length()))
            })
            .min_by(|a, b| a.2.total_cmp(&b.2))
    }

    /// The nearest triangle corner within `reach` of `p`, by the tree.
    fn nearest_triangle_corner(&self, p: Vec3, reach: f64) -> Option<(Vec3, f64)> {
        let s = &self.surface;
        let mut best: Option<(Vec3, f64)> = None;
        s.near(p, reach, |t| {
            for v in s.triangles()[t] {
                let q = s.vertices()[v];
                let d = (q - p).length();
                if d <= reach && best.is_none_or(|b| d < b.1) {
                    best = Some((q, d));
                }
            }
        });
        best
    }

    /// Where a corner put at `p` goes and the kind of tie it gets there:
    /// the nearest line corner within reach, else the nearest point of a
    /// line within reach, else (when asked for) the nearest triangle corner
    /// within reach, else the closest point of the wall. `p` is usually a
    /// point on the wall already (a ray's hit), so reach is measured from
    /// `p` itself.
    pub fn snap(&self, p: Vec3, snap: &Snap) -> Option<WallPoint> {
        let normal_at = |q: Vec3| self.normal(q);
        if snap.lines {
            if let Some((c, d)) = self.nearest_line_corner(p).filter(|c| c.1 <= snap.reach) {
                return Some(WallPoint {
                    point: c,
                    normal: normal_at(c)?,
                    kind: TieKind::LineCorner,
                    line: None,
                    distance: d,
                });
            }
            if let Some((id, q, d)) = self.nearest_line(p).filter(|l| l.2 <= snap.reach) {
                return Some(WallPoint {
                    point: q,
                    normal: normal_at(q)?,
                    kind: TieKind::Line,
                    line: Some(id),
                    distance: d,
                });
            }
        }
        if snap.triangle_corners
            && let Some((q, d)) = self.nearest_triangle_corner(p, snap.reach)
        {
            return Some(WallPoint {
                point: q,
                normal: normal_at(q)?,
                kind: TieKind::TriangleCorner,
                line: None,
                distance: d,
            });
        }
        self.closest(p)
    }

    /// The point of a tie's target closest to `p`: where a tied corner
    /// goes when it is dragged to `p` (it slides on the wall or along its
    /// line; a fixed corner goes to the nearest point of its kind).
    pub fn place(&self, tie: &Tie, p: Vec3) -> Result<WallPoint, TieProblem> {
        let on = |q: Vec3, kind: TieKind, line: Option<usize>| -> Result<WallPoint, TieProblem> {
            Ok(WallPoint {
                point: q,
                normal: self.normal(q).ok_or(TieProblem::NotRead)?,
                kind,
                line,
                distance: (q - p).length(),
            })
        };
        match tie {
            Tie::Wall { .. } => self.closest(p).ok_or(TieProblem::NotRead),
            Tie::Line { line, .. } => {
                let l = self.line(*line).ok_or(TieProblem::UnknownLine {
                    line: *line,
                    lines: self.lines.len(),
                })?;
                let q = l.curve.closest(p).ok_or(TieProblem::NotRead)?.point;
                on(q, TieKind::Line, Some(*line))
            }
            Tie::Fixed {
                at: FixedPoint::LineCorner,
                ..
            } => {
                let (q, _) = self
                    .nearest_line_corner(p)
                    .ok_or(TieProblem::NoLineCorner)?;
                on(q, TieKind::LineCorner, None)
            }
            Tie::Fixed {
                at: FixedPoint::TriangleCorner,
                ..
            } => {
                if self.surface.triangles().is_empty() {
                    return Err(TieProblem::NoTriangles);
                }
                // widen the search until a corner is inside it
                let mut reach = (p - self.closest(p).ok_or(TieProblem::NotRead)?.point).length()
                    + 1e-3 * self.diagonal;
                loop {
                    if let Some((q, _)) = self.nearest_triangle_corner(p, reach) {
                        return on(q, TieKind::TriangleCorner, None);
                    }
                    reach *= 4.0;
                    if !reach.is_finite() || reach > 1e3 * self.diagonal.max(1e-300) {
                        return Err(TieProblem::NoTriangles);
                    }
                }
            }
        }
    }

    /// How far `p` lies from its tie's target, or why the tie has none.
    pub fn gap(&self, tie: &Tie, p: Vec3) -> Result<f64, TieProblem> {
        self.place(tie, p).map(|w| w.distance)
    }

    /// The kept or relaxed line that `p` lies on, within the tolerance.
    pub fn line_at(&self, p: Vec3) -> Option<usize> {
        self.nearest_line(p)
            .filter(|l| l.2 <= self.tolerance())
            .map(|l| l.0)
    }
}

/// The walls of a topology file: its STL and STEP surfaces whose facets or
/// faces are read ([`TopologyFile::meshes`], [`TopologyFile::exact`]).
#[derive(Clone, Debug, Default)]
pub struct Walls {
    walls: Vec<Wall>,
}

impl Walls {
    /// Every STL and STEP surface of `file` that has been read.
    pub fn of(file: &TopologyFile) -> Self {
        Self::of_named(file, None)
    }

    /// The surfaces of `file` named in `names` (all when `None`).
    pub fn of_named(file: &TopologyFile, names: Option<&BTreeSet<String>>) -> Self {
        let walls = file
            .surfaces
            .iter()
            .filter(|s| names.is_none_or(|n| n.contains(&s.name)))
            .filter_map(|s| {
                let read = file.meshes.iter().find(|m| m.0 == s.name);
                match &s.shape {
                    SurfaceShape::Stl { .. } => {
                        let (_, v, t) = read.filter(|m| !m.2.is_empty())?;
                        Some(Wall::from_triangles(
                            &s.name,
                            v.clone(),
                            t.clone(),
                            &s.edges.keep,
                            &s.edges.relax,
                        ))
                    }
                    SurfaceShape::Step { .. } => {
                        let exact = file.exact.iter().find(|e| e.0 == s.name)?;
                        let samples = read.map(|m| m.1.as_slice()).unwrap_or_default();
                        Some(Wall::from_exact(
                            &s.name,
                            exact.1.clone(),
                            samples,
                            &s.edges.keep,
                            &s.edges.relax,
                        ))
                    }
                    _ => None,
                }
            })
            .collect();
        Self { walls }
    }

    pub fn iter(&self) -> impl Iterator<Item = &Wall> {
        self.walls.iter()
    }

    pub fn len(&self) -> usize {
        self.walls.len()
    }

    pub fn is_empty(&self) -> bool {
        self.walls.is_empty()
    }

    /// The wall of the surface named `name`.
    pub fn get(&self, name: &str) -> Option<&Wall> {
        self.walls.iter().find(|w| w.name == name)
    }

    /// The first hit of a ray on any of the walls.
    pub fn ray(&self, origin: Vec3, direction: Vec3) -> Option<(&Wall, WallHit)> {
        self.walls
            .iter()
            .filter_map(|w| w.ray(origin, direction).map(|h| (w, h)))
            .min_by(|a, b| a.1.distance.total_cmp(&b.1.distance))
    }

    /// The closest point of any of the walls to `p`, snapped by `snap`.
    pub fn snap(&self, p: Vec3, snap: &Snap) -> Option<(&Wall, WallPoint)> {
        // the wall the point is on decides; its lines and corners follow
        let wall = self
            .walls
            .iter()
            .filter_map(|w| w.closest(p).map(|q| (w, q.distance)))
            .min_by(|a, b| a.1.total_cmp(&b.1))?
            .0;
        wall.snap(p, snap).map(|q| (wall, q))
    }
}

/// A tied corner that does not lie on its tie, or whose tie has no target.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct TieIssue {
    pub vertex: usize,
    /// The tie's kind as in the file (`fixed`, `line`, `wall`).
    pub on: &'static str,
    pub surface: String,
    /// The problem's word: `not_read`, `unknown_line`, `no_line_corner`,
    /// `no_triangles`, `off_target`.
    pub problem: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gap: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tolerance: Option<f64>,
    pub message: String,
}

/// A corner tied to the wall that lies on a line: a hint that a line tie
/// would keep it there.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct TieHint {
    pub vertex: usize,
    pub surface: String,
    pub line: usize,
    pub message: String,
}

/// The tie check of a file (BS-39): every tied corner against its target
/// on `walls`. Issues are warnings: the editor keeps building while a
/// corner is off (round 4), and the grid reads no tie.
pub fn check_ties(file: &TopologyFile, walls: &Walls) -> (Vec<TieIssue>, Vec<TieHint>) {
    let mut issues = Vec::new();
    let mut hints = Vec::new();
    for (&v, tie) in &file.ties {
        let Some(&p) = file.vertices.get(v) else {
            continue; // the file's own check refuses such a tie
        };
        let p = Vec3::new(p[0], p[1], p[2]);
        let surface = tie.surface().to_string();
        let issue = |problem: TieProblem, message: String| TieIssue {
            vertex: v,
            on: tie.word(),
            surface: surface.clone(),
            problem: problem.word(),
            gap: match problem {
                TieProblem::OffTarget { gap, .. } => Some(gap),
                _ => None,
            },
            tolerance: match problem {
                TieProblem::OffTarget { tolerance, .. } => Some(tolerance),
                _ => None,
            },
            message,
        };
        let Some(wall) = walls.get(&surface) else {
            issues.push(issue(
                TieProblem::NotRead,
                format!(
                    "corner {v} is tied to surface `{surface}`, whose facets or faces are not read"
                ),
            ));
            continue;
        };
        match wall.gap(tie, p) {
            Ok(gap) if gap <= wall.tolerance() => {}
            Ok(gap) => {
                let tolerance = wall.tolerance();
                let target = match tie {
                    Tie::Wall { .. } => "the wall".to_string(),
                    Tie::Line { line, .. } => format!("line {line}"),
                    Tie::Fixed {
                        at: FixedPoint::LineCorner,
                        ..
                    } => "a line corner".to_string(),
                    Tie::Fixed {
                        at: FixedPoint::TriangleCorner,
                        ..
                    } => "a triangle corner".to_string(),
                };
                issues.push(issue(
                    TieProblem::OffTarget { gap, tolerance },
                    format!(
                        "corner {v} is tied to {target} of `{surface}` but lies {gap:.3e} from it \
                         (tolerance {tolerance:.3e}); move it there or tie it again"
                    ),
                ));
                continue;
            }
            Err(problem) => {
                let message = match &problem {
                    TieProblem::UnknownLine { line, lines } => format!(
                        "corner {v} is tied to line {line} of `{surface}`, which has {lines} lines \
                         (numbered as block.check lists them under surface_edges)"
                    ),
                    TieProblem::NoLineCorner => {
                        format!(
                            "corner {v} is fixed at a line corner of `{surface}`, which has none"
                        )
                    }
                    TieProblem::NoTriangles => format!(
                        "corner {v} is fixed at a triangle corner of `{surface}`, which has no triangles"
                    ),
                    _ => format!("corner {v}: surface `{surface}` is not read"),
                };
                issues.push(issue(problem, message));
                continue;
            }
        }
        if matches!(tie, Tie::Wall { .. })
            && let Some(line) = wall.line_at(p)
        {
            hints.push(TieHint {
                vertex: v,
                surface: surface.clone(),
                line,
                message: format!(
                    "corner {v} is tied to the wall of `{surface}` and lies on its line {line}: \
                     a line tie keeps it there when it is dragged"
                ),
            });
        }
    }
    (issues, hints)
}

/// The tie check as `block.check` lists it: the ties checked, the issues
/// (warnings) and the hints; `None` for a file without ties.
pub fn ties_json(file: &TopologyFile) -> Option<Value> {
    if file.ties.is_empty() {
        return None;
    }
    let names: BTreeSet<String> = file
        .ties
        .values()
        .map(|t| t.surface().to_string())
        .collect();
    let walls = Walls::of_named(file, Some(&names));
    let (issues, hints) = check_ties(file, &walls);
    Some(json!({
        "checked": file.ties.len(),
        "off": issues.len(),
        "warnings": issues,
        "hints": hints,
    }))
}
