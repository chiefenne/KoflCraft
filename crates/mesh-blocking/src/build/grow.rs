//! A block grown from a face (BS-40): the face's far side is found by
//! pulling each corner off the wall along the wall's normal, by sweeping
//! the face along a duct (the section march of stage K3, which stops where
//! the duct ends or branches), or by moving it straight. Corners that
//! arrive on a line or the wall are tied there; a far corner that lands
//! on a corner of the blocking takes that corner.

use std::collections::BTreeMap;

use mesh_algorithms::block::attach::unit;
use mesh_core::block::face_key;
use mesh_core::geometry::Vec3;
use serde::{Deserialize, Serialize};

use super::{
    Built, Corner, a3, block_of_faces, common_surface, face_on_wall, mean, mean_side, newell,
    outward_normal, v3, without_walls,
};
use crate::BlockError;
use crate::edit::{face_users, face_vertices, refused};
use crate::file::TopologyFile;
use crate::recipe::{FixedPoint, Tie};
use crate::wall::{MarchStop, Section, Snap, TieKind, Wall, Walls};

/// A face lies on the wall, to be pulled off it, when its middle is
/// closer to the wall than this share of its shortest side.
const FACE_OFF_WALL: f64 = 0.35;
/// A grown corner closer than this share of the face's side to a line or
/// the wall is put there and tied.
const ARRIVE: f64 = 0.03;
/// The far face of a sweep snaps to line corners and lines this close
/// (share of the face's side): a rim, a junction.
const SNAP_FAR: f64 = 0.12;
/// A grown corner this close (share of the side) to a corner of the
/// blocking takes that corner.
const ONTO_CORNER: f64 = 0.05;
/// The wall's normal for a pull is smoothed over this share of the side.
const PULL_RADIUS: f64 = 0.12;

/// How a face grows into a block.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GrowWay {
    /// A face on the wall is pulled off it: each corner along the wall's
    /// normal there.
    Pull,
    /// A face across a duct is swept along it: corners on a line stay on
    /// it, corners on the wall stay on the wall, free corners move with
    /// the section.
    Sweep,
    /// The face is moved as it is, along its normal.
    Straight,
}

/// Where the corners of a grown face went.
#[derive(Clone, Debug)]
pub struct Grown {
    /// Each corner's new place and tie, in the order given.
    pub corners: Vec<(Vec3, Option<Tie>)>,
    pub way: GrowWay,
    /// For a sweep: why it stopped.
    pub stop: Option<MarchStop>,
    /// How far it went (along the duct for a sweep), signed.
    pub travelled: f64,
}

/// The four corners of the section of a duct under a point, as the
/// Section tool takes them for a face.
#[derive(Clone, Debug)]
pub struct SectionFace {
    /// The surface the section is cut from.
    pub surface: String,
    /// The corners, round the section, each tied (to a line corner, a
    /// line, or the wall).
    pub corners: [(Vec3, Tie); 4],
    /// The section itself, squared to the duct.
    pub section: Section,
}

/// Two unit vectors spanning the plane of normal `n`.
fn basis(n: Vec3) -> (Vec3, Vec3) {
    let helper = if n.x.abs() < 0.8 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = unit(helper.cross(n)).unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    (u, n.cross(u))
}

/// Whether the closed section surrounds `p` (in its plane).
fn surrounds(s: &Section, p: Vec3) -> bool {
    if !s.closed || s.points.len() < 3 {
        return false;
    }
    let (u, v) = basis(s.normal);
    let flat: Vec<(f64, f64)> = s
        .points
        .iter()
        .map(|&q| ((q - p).dot(u), (q - p).dot(v)))
        .collect();
    let mut inside = false;
    for i in 0..flat.len() {
        let (a, b) = (flat[i], flat[(i + 1) % flat.len()]);
        if (a.1 > 0.0) != (b.1 > 0.0) && a.0 + (b.0 - a.0) * (0.0 - a.1) / (b.1 - a.1) > 0.0 {
            inside = !inside;
        }
    }
    inside
}

/// The wall and the closed section of it round `centre` in the plane of
/// `normal` (a face on a rim: a hair inside).
fn sweep_start(walls: &Walls, centre: Vec3, normal: Vec3) -> Option<(&Wall, Section)> {
    let n = unit(normal)?;
    walls.iter().find_map(|w| {
        let hair = 1e-5 * w.diagonal();
        [0.0, hair, -hair].into_iter().find_map(|off| {
            let origin = centre + n * off;
            let s = w.section(origin, n, origin)?;
            surrounds(&s, origin).then_some((w, s))
        })
    })
}

/// The rotation that takes unit `a` to unit `b`, applied to `x`.
fn turn_as(a: Vec3, b: Vec3, x: Vec3) -> Vec3 {
    let axis = a.cross(b);
    let s = axis.length();
    let c = a.dot(b);
    if s < 1e-12 {
        return if c > 0.0 { x } else { x * -1.0 };
    }
    let k = axis / s;
    x * c + k.cross(x) * s + k * (k.dot(x) * (1.0 - c))
}

/// How a face of corners `ring` (with outward `normal`) grows by default
/// (card 9): pulled off the wall when it lies on it, swept when a closed
/// section of a duct surrounds it, else moved straight. `straight` (Alt)
/// asks for the last.
pub fn grow_way(
    walls: &Walls,
    ring: &[(Vec3, Option<Tie>)],
    normal: Vec3,
    straight: bool,
) -> GrowWay {
    if straight || ring.len() < 3 {
        return GrowWay::Straight;
    }
    let pts: Vec<Vec3> = ring.iter().map(|r| r.0).collect();
    let c = mean(&pts);
    let least = (0..pts.len())
        .map(|k| (pts[(k + 1) % pts.len()] - pts[k]).length())
        .fold(f64::INFINITY, f64::min);
    if let Some(w) = common_surface(ring.iter().map(|r| r.1.as_ref())).and_then(|s| walls.get(s))
        && w.closest(c)
            .is_some_and(|q| q.distance < FACE_OFF_WALL * least)
    {
        return GrowWay::Pull;
    }
    if sweep_start(walls, c, normal).is_some() {
        GrowWay::Sweep
    } else {
        GrowWay::Straight
    }
}

/// A point that arrives within `reach` of a line or the wall goes there
/// and is tied; else it stays, free.
fn arrive(walls: &Walls, q: Vec3, reach: f64) -> (Vec3, Option<Tie>) {
    let snap = Snap {
        reach,
        lines: true,
        triangle_corners: false,
    };
    match walls.snap(q, &snap) {
        Some((w, p)) if p.kind != TieKind::Wall || p.distance < reach => {
            (p.point, Some(p.tie(w.name())))
        }
        _ => (q, None),
    }
}

/// Where line `line` of `wall` passes the plane through `c` with normal
/// `n`, nearest to `near`.
fn line_through_plane(wall: &Wall, line: usize, c: Vec3, n: Vec3, near: Vec3) -> Option<Vec3> {
    let curve = &wall.line(line)?.curve;
    let segs = curve.segment_count();
    let steps = (segs * 16).max(16);
    let top = segs as f64;
    let side = |u: f64| (curve.at(u) - c).dot(n);
    let mut best: Option<Vec3> = None;
    let mut prev = (0.0, side(0.0));
    for k in 1..=steps {
        let u = top * k as f64 / steps as f64;
        let here = (u, side(u));
        if (prev.1 <= 0.0) != (here.1 <= 0.0) {
            let (mut lo, mut hi) = (prev, here);
            for _ in 0..40 {
                let m = 0.5 * (lo.0 + hi.0);
                let sm = side(m);
                if (lo.1 <= 0.0) == (sm <= 0.0) {
                    lo = (m, sm);
                } else {
                    hi = (m, sm);
                }
            }
            let q = curve.at(0.5 * (lo.0 + hi.0));
            if best.is_none_or(|b| (q - near).length() < (b - near).length()) {
                best = Some(q);
            }
        }
        prev = here;
    }
    best
}

/// Where the corners `from` of a face (or a front of faces, middle
/// `centre`, outward `normal`, mean side `side`) are after it grew by
/// `distance` (signed: along `normal` or against it) in the way `way`.
pub fn grow(
    walls: &Walls,
    from: &[(Vec3, Option<Tie>)],
    centre: Vec3,
    normal: Vec3,
    side: f64,
    distance: f64,
    way: GrowWay,
) -> Result<Grown, BlockError> {
    let n =
        unit(normal).ok_or_else(|| refused("the face has no normal: its corners lie on a line"))?;
    if !distance.is_finite() || !side.is_finite() || side <= 0.0 {
        return Err(refused("the face cannot grow by that distance"));
    }
    let straight = || Grown {
        corners: from
            .iter()
            .map(|&(p, _)| arrive(walls, p + n * distance, ARRIVE * side))
            .collect(),
        way: GrowWay::Straight,
        stop: None,
        travelled: distance,
    };
    match way {
        GrowWay::Straight => Ok(straight()),
        GrowWay::Pull => {
            let want = n * distance.signum();
            let corners = from
                .iter()
                .map(|(p, tie)| {
                    let wall = tie
                        .as_ref()
                        .and_then(|t| walls.get(t.surface()))
                        .or_else(|| walls.snap(*p, &Snap::new(0.0)).map(|x| x.0));
                    let m = wall
                        .and_then(|w| w.inset_normal(*p, PULL_RADIUS * side, Some(want)))
                        .unwrap_or(want);
                    arrive(walls, *p + m * distance.abs(), ARRIVE * side)
                })
                .collect();
            Ok(Grown {
                corners,
                way: GrowWay::Pull,
                stop: None,
                travelled: distance,
            })
        }
        GrowWay::Sweep => {
            let Some((wall, s0)) = sweep_start(walls, centre, n) else {
                return Ok(straight());
            };
            let c0 = s0.centre;
            let m = wall
                .march(c0, n, distance)
                .ok_or_else(|| refused("the duct's section does not close round the face"))?;
            let (c1, n1) = (m.section.centre, m.section.normal);
            let reach = SNAP_FAR * side;
            let on_plane = |p: Vec3, tie: &Option<Tie>, c: Vec3| -> (Vec3, Option<Tie>) {
                let moved = c + turn_as(n, n1, p - c0);
                let Some(tie) = tie.as_ref().filter(|t| t.surface() == wall.name()) else {
                    return (moved, None);
                };
                if let Tie::Line { line, .. } = tie
                    && let Some(q) = line_through_plane(wall, *line, c, n1, moved)
                        .filter(|q| (*q - moved).length() < 0.5 * side)
                {
                    return (q, Some(tie.clone()));
                }
                let near = wall.section(c, n1, c).filter(|s| s.closed);
                let q = near.map_or(moved, |s| nearest_on(&s, moved));
                let q = wall.closest(q).map_or(q, |w| w.point);
                (
                    q,
                    Some(Tie::Wall {
                        surface: wall.name().into(),
                    }),
                )
            };
            let snapped = |(q, t): (Vec3, Option<Tie>)| -> (Vec3, Option<Tie>) {
                let Some(t) = t else { return (q, None) };
                let snap = Snap {
                    reach,
                    lines: true,
                    triangle_corners: false,
                };
                match wall.snap(q, &snap) {
                    Some(w) if w.kind == TieKind::LineCorner => (
                        w.point,
                        Some(Tie::Fixed {
                            surface: wall.name().into(),
                            at: FixedPoint::LineCorner,
                        }),
                    ),
                    Some(w) if w.kind == TieKind::Line && matches!(t, Tie::Wall { .. }) => {
                        (w.point, Some(w.tie(wall.name())))
                    }
                    _ => (q, Some(t)),
                }
            };
            let first: Vec<(Vec3, Option<Tie>)> =
                from.iter().map(|(p, t)| on_plane(*p, t, c1)).collect();
            // a far face whose corners snap to the corners of lines (a rim,
            // a junction) moves there as a whole: the corners that found
            // none go to the plane the others moved to
            let tol = 1e-6 * wall.diagonal();
            let moves: Vec<f64> = first
                .iter()
                .filter(|c| c.1.is_some())
                .map(|c| (snapped(c.clone()).0 - c.0).dot(n1))
                .filter(|d| d.abs() > tol)
                .collect();
            let corners = if moves.is_empty() {
                first.into_iter().map(snapped).collect()
            } else {
                let by = n1 * (moves.iter().sum::<f64>() / moves.len() as f64);
                from.iter()
                    .zip(first)
                    .map(|((p, tie), c)| {
                        let s = snapped(c.clone());
                        if c.1.is_none() || (s.0 - c.0).length() > tol {
                            s
                        } else {
                            snapped(on_plane(*p, tie, c1 + by))
                        }
                    })
                    .collect()
            };
            Ok(Grown {
                corners,
                way: GrowWay::Sweep,
                stop: Some(m.stop),
                travelled: m.travelled * distance.signum(),
            })
        }
    }
}

/// The point of a section's polyline nearest `p`.
fn nearest_on(s: &Section, p: Vec3) -> Vec3 {
    let n = s.points.len();
    let segs = if s.closed { n } else { n.saturating_sub(1) };
    let mut best = s.points.first().copied().unwrap_or(p);
    for i in 0..segs {
        let (a, b) = (s.points[i], s.points[(i + 1) % n]);
        let d = b - a;
        let l2 = d.dot(d);
        let t = if l2 > 0.0 {
            ((p - a).dot(d) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let q = a + d * t;
        if (q - p).length() < (best - p).length() {
            best = q;
        }
    }
    best
}

/// A grown corner as a corner of the new block: the corner of the
/// blocking it landed on (not one of `except`), else a new one.
fn landed(
    file: &TopologyFile,
    grown: &(Vec3, Option<Tie>),
    reach: f64,
    except: &[usize],
) -> Corner {
    let near = file
        .vertices
        .iter()
        .enumerate()
        .filter(|(v, _)| !except.contains(v))
        .map(|(v, p)| (v, (v3(*p) - grown.0).length()))
        .filter(|t| t.1 < reach)
        .min_by(|a, b| a.1.total_cmp(&b.1));
    match near {
        Some((corner, _)) => Corner::Old { corner },
        None => Corner::New {
            at: a3(grown.0),
            tie: grown.1.clone(),
        },
    }
}

/// A block on a face that is no block's yet (four corners round it: the
/// wall quad of the Corners tool, the face the Section tool takes),
/// grown by `distance` along the face's normal (its corners' order turns
/// it: counter-clockwise seen from where it points). `straight` (Alt)
/// moves the face as it is.
pub fn block_on_face(
    file: &TopologyFile,
    walls: &Walls,
    ring: &[Corner; 4],
    distance: f64,
    straight: bool,
    cells: usize,
) -> Result<Built, BlockError> {
    let mut from = Vec::with_capacity(4);
    for c in ring {
        let (p, t) = match c {
            Corner::Old { corner } => (
                file.vertices
                    .get(*corner)
                    .copied()
                    .map(v3)
                    .ok_or_else(|| refused(format!("corner {corner} does not exist")))?,
                file.ties.get(corner).cloned(),
            ),
            Corner::New { at, tie } => (v3(*at), tie.clone()),
        };
        from.push((p, t));
    }
    let pts: Vec<Vec3> = from.iter().map(|f| f.0).collect();
    let normal = newell(&pts);
    let side = mean_side(&pts);
    let way = grow_way(walls, &from, normal, straight);
    let grown = grow(walls, &from, mean(&pts), normal, side, distance, way)?;
    let except: Vec<usize> = ring
        .iter()
        .filter_map(|c| match c {
            Corner::Old { corner } => Some(*corner),
            Corner::New { .. } => None,
        })
        .collect();
    let far: [Corner; 4] =
        std::array::from_fn(|k| landed(file, &grown.corners[k], ONTO_CORNER * side, &except));
    let mut built = block_of_faces(file, walls, ring, &far, cells)?;
    built.way = Some(grown.way);
    built.stop = grown.stop;
    built.distance = grown.travelled;
    Ok(built)
}

/// A block on each of the outside faces `faces` of blocks, grown together
/// by `distance` along their mean outward normal: one face extruded, or a
/// whole front of faces. One face grows by its default way
/// ([`grow_way`]); a front is swept when a duct's section surrounds it,
/// else moved straight. Corners the faces share stay shared.
pub fn extrude(
    file: &TopologyFile,
    walls: &Walls,
    faces: &[[usize; 4]],
    distance: f64,
    straight: bool,
    cells: usize,
) -> Result<Built, BlockError> {
    if faces.is_empty() {
        return Err(refused("give the face to extrude"));
    }
    let mut normals = Vec::new();
    for f in faces {
        if f.iter().any(|&v| v >= file.vertices.len()) {
            return Err(refused(format!(
                "face {f:?} names a corner that does not exist"
            )));
        }
        let owner = (0..file.blocks.len()).find(|&b| {
            (0..6).any(|g| face_key(face_vertices(&file.blocks[b].vertices, g)) == face_key(*f))
        });
        let Some(b) = owner.filter(|_| face_users(file, face_key(*f)) == 1) else {
            return Err(refused(format!(
                "face {}-{}-{}-{} is no outside face of a block",
                f[0], f[1], f[2], f[3]
            )));
        };
        normals.push(outward_normal(file, b, *f).ok_or_else(|| refused("a face has no normal"))?);
    }
    let mut verts: Vec<usize> = faces.iter().flatten().copied().collect();
    verts.sort_unstable();
    verts.dedup();
    let from: Vec<(Vec3, Option<Tie>)> = verts
        .iter()
        .map(|&v| (v3(file.vertices[v]), file.ties.get(&v).cloned()))
        .collect();
    let rings: Vec<Vec<Vec3>> = faces
        .iter()
        .map(|f| f.iter().map(|&v| v3(file.vertices[v])).collect())
        .collect();
    let centre = mean(&rings.iter().map(|r| mean(r)).collect::<Vec<_>>());
    let normal = unit(normals.iter().fold(Vec3::ZERO, |s, &n| s + n))
        .ok_or_else(|| refused("the faces point every way: no front to extrude"))?;
    let side = rings.iter().map(|r| mean_side(r)).sum::<f64>() / rings.len() as f64;
    let way = if faces.len() == 1 {
        let ring: Vec<(Vec3, Option<Tie>)> = faces[0]
            .iter()
            .map(|&v| (v3(file.vertices[v]), file.ties.get(&v).cloned()))
            .collect();
        grow_way(walls, &ring, normal, straight)
    } else if straight || sweep_start(walls, centre, normal).is_none() {
        GrowWay::Straight
    } else {
        GrowWay::Sweep
    };
    let grown = grow(walls, &from, centre, normal, side, distance, way)?;
    let mut far: BTreeMap<usize, Corner> = verts
        .iter()
        .zip(&grown.corners)
        .map(|(&v, g)| (v, landed(file, g, ONTO_CORNER * side, &verts)))
        .collect();
    let mut now = without_walls(file);
    let mut edits = Vec::new();
    let mut blocks = Vec::new();
    let mut corners = Vec::new();
    for f in faces {
        let lower = f.map(|corner| Corner::Old { corner });
        let upper = f.map(|v| far[&v].clone());
        let built = block_of_faces(&now, walls, &lower, &upper, cells)?;
        // the corners this block made are the next ones' old corners
        let mut made = built.corners.iter().copied();
        for (k, v) in f.iter().enumerate() {
            if matches!(upper[k], Corner::New { .. })
                && let Some(id) = made.next()
            {
                far.insert(*v, Corner::Old { corner: id });
            }
        }
        edits.extend(built.edits);
        blocks.extend(built.blocks);
        corners.extend(built.corners);
        now = built.file;
    }
    Ok(Built {
        edits,
        file: now,
        blocks,
        corners,
        way: Some(grown.way),
        stop: grown.stop,
        distance: grown.travelled,
    })
}

/// The outside faces that make one front with `face`: joined to it edge
/// by edge, on no wall, and facing nearly the same way (within about 37°).
pub fn front_of(file: &TopologyFile, walls: &Walls, face: [usize; 4]) -> Vec<[usize; 4]> {
    let faces: Vec<(usize, [usize; 4])> = super::boundary_faces(file);
    let Some(&(b0, f0)) = faces.iter().find(|(_, f)| face_key(*f) == face_key(face)) else {
        return Vec::new();
    };
    let Some(n0) = outward_normal(file, b0, f0) else {
        return vec![f0];
    };
    let open: Vec<[usize; 4]> = faces
        .iter()
        .filter(|(b, f)| outward_normal(file, *b, *f).is_some_and(|n| n.dot(n0) > 0.8))
        .filter(|(_, f)| face_on_wall(file, walls, *f).is_none())
        .map(|x| x.1)
        .collect();
    let edges = |f: &[usize; 4]| -> Vec<(usize, usize)> {
        (0..4)
            .map(|k| {
                let (a, b) = (f[k], f[(k + 1) % 4]);
                (a.min(b), a.max(b))
            })
            .collect()
    };
    let mut front = vec![f0];
    let mut grew = true;
    while grew {
        grew = false;
        for f in &open {
            if front.iter().any(|g| face_key(*g) == face_key(*f)) {
                continue;
            }
            let mine = edges(f);
            if front
                .iter()
                .any(|g| edges(g).iter().any(|e| mine.contains(e)))
            {
                front.push(*f);
                grew = true;
            }
        }
    }
    front
}

/// The section of a duct under the wall point nearest `at`, squared to
/// the duct, and the four corners of a block face on it (its four sharp
/// corners when it has four, else the four points out along its axes),
/// each snapped to a line corner or a line close by and tied.
pub fn section_under(walls: &Walls, at: Vec3) -> Option<SectionFace> {
    let (wall, on) = walls.snap(at, &Snap::new(0.0))?;
    let n = wall.duct_normal(on.point)?;
    let first = wall.section(on.point, n, on.point).filter(|s| s.closed)?;
    let section = wall.square(first.centre, n)?;
    let pts = wall.section_corners(&section, 30.0)?;
    let side = mean_side(&pts);
    let snap = Snap {
        reach: SNAP_FAR * side,
        lines: true,
        triangle_corners: false,
    };
    let corners = pts.map(|p| match wall.snap(p, &snap) {
        Some(w) => (w.point, w.tie(wall.name())),
        None => (
            p,
            Tie::Wall {
                surface: wall.name().into(),
            },
        ),
    });
    Some(SectionFace {
        surface: wall.name().into(),
        corners,
        section,
    })
}

/// The centre line of the duct through a face (middle `centre`, normal
/// `normal`): points with their signed distance along the duct, from
/// `behind` (negative) to `ahead`, where it goes so far; a straight line
/// along the normal where no duct surrounds the face. The window reads a
/// drag against it.
pub fn duct_line(
    walls: &Walls,
    centre: Vec3,
    normal: Vec3,
    ahead: f64,
    behind: f64,
) -> Vec<(f64, Vec3)> {
    let Some(n) = unit(normal) else {
        return vec![(0.0, centre)];
    };
    let straight = vec![
        (-behind.abs(), centre - n * behind.abs()),
        (0.0, centre),
        (ahead.abs(), centre + n * ahead.abs()),
    ];
    let Some((wall, s0)) = sweep_start(walls, centre, n) else {
        return straight;
    };
    let size = s0.radius().max(1e-9 * wall.diagonal());
    let h = 0.25 * size;
    let mut out = vec![(0.0, s0.centre)];
    for (sign, reach) in [(1.0, ahead.abs()), (-1.0, behind.abs())] {
        let (mut c, mut m, mut gone) = (s0.centre, n, 0.0);
        while gone < reach && out.len() < 4000 {
            let Some(next) = wall.march(c, m, sign * h.min(reach - gone)) else {
                break;
            };
            if next.travelled <= 0.0 {
                break;
            }
            gone += next.travelled;
            c = next.section.centre;
            m = next.section.normal;
            out.push((sign * gone, c));
            if next.stop != MarchStop::Reached {
                break;
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}
