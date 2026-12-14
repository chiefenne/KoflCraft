//! The stations of a sector of a part of revolution (BS-24, BS-34): a part
//! cut out of a body that repeats round an axis, between two planes
//! through that axis, its section carried round the axis from one plane
//! to the other.
//!
//! A sector is a sweep whose stations are half-planes through the axis: the
//! slice of the wall by the half-plane at the angle a is the meridional
//! section there. Every half-plane is a level set of the angle, which is
//! harmonic, so these are the stations the flow potential between the two
//! planes would give, without its error at the axis: all its level sets
//! meet there. The sections may change round the axis (a bowl with bumps
//! on its wall); [`super::propose::carry`] carries one layout through all
//! of them. Where the part reaches the axis, the side of every section on
//! the axis is the same line, and the blocks on it are split so that none
//! collapses ([`super::propose::Stations::axis`]).

use mesh_core::geometry::Vec3;

use crate::fields::sweep::Ring;

/// A sector: the half-planes from the angle 0 to `angle` about `axis`
/// through `origin`, the angle 0 along `start`, angles counted
/// counter-clockwise about `axis`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sector {
    pub origin: Vec3,
    /// Unit vector.
    pub axis: Vec3,
    /// Unit vector square to the axis.
    pub start: Vec3,
    /// Radians, in (0, 2π).
    pub angle: f64,
}

/// A plane face of a part: its unit normal out of the part and its
/// centroid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlaneFace {
    pub normal: Vec3,
    pub centroid: Vec3,
}

fn unit(v: Vec3) -> Vec3 {
    let l = v.length();
    if l > 0.0 { v / l } else { v }
}

impl Sector {
    /// The sector between two plane faces of a part: the axis is the line
    /// the two planes meet in, the sector runs from the first face round
    /// to the second through the part. `None` when the planes are
    /// parallel.
    pub fn between(a: PlaneFace, b: PlaneFace) -> Option<Sector> {
        let line = a.normal.cross(b.normal);
        let sin = line.length();
        if sin.is_nan() || sin <= 1e-6 {
            return None;
        }
        let mut axis = line / sin;
        // the point of the line nearest the faces' centroids: on both planes
        // and in the plane through their mean square to the line
        let m = (a.centroid + b.centroid) * 0.5;
        let (da, db, dm) = (
            a.normal.dot(a.centroid),
            b.normal.dot(b.centroid),
            axis.dot(m),
        );
        let origin = solve3([a.normal, b.normal, axis], [da, db, dm])?;
        // angle 0 lies in the first face, from the axis towards its
        // centroid; the angles run so that the first face looks back (its
        // normal against the direction of rising angle)
        let radial = |c: Vec3, axis: Vec3| {
            let r = c - origin;
            unit(r - axis * r.dot(axis))
        };
        let start = radial(a.centroid, axis);
        if a.normal.dot(axis.cross(start)) > 0.0 {
            axis = axis * -1.0;
        }
        let end = radial(b.centroid, axis);
        let mut angle = axis.dot(start.cross(end)).atan2(start.dot(end));
        if angle <= 0.0 {
            angle += std::f64::consts::TAU;
        }
        Some(Sector {
            origin,
            axis,
            start,
            angle,
        })
    }

    /// The unit vector out from the axis at angle `a`.
    pub fn out(&self, a: f64) -> Vec3 {
        self.start * a.cos() + self.axis.cross(self.start) * a.sin()
    }

    /// The unit normal of the half-plane at angle `a`, towards rising
    /// angle.
    pub fn turn(&self, a: f64) -> Vec3 {
        self.axis.cross(self.out(a))
    }

    /// The point `x` turned by `a` about the axis.
    pub fn rotate(&self, x: Vec3, a: f64) -> Vec3 {
        let r = x - self.origin;
        let along = self.axis * r.dot(self.axis);
        let across = r - along;
        self.origin + along + across * a.cos() + self.axis.cross(across) * a.sin()
    }

    /// The distance of `x` from the axis.
    pub fn radius(&self, x: Vec3) -> f64 {
        let r = x - self.origin;
        (r - self.axis * r.dot(self.axis)).length()
    }
}

/// The solution of a 3 x 3 system by its rows (Cramer's rule).
fn solve3(rows: [Vec3; 3], rhs: [f64; 3]) -> Option<Vec3> {
    let det = rows[0].dot(rows[1].cross(rows[2]));
    if det.is_nan() || det.abs() <= 1e-12 {
        return None;
    }
    // the columns of the inverse are the cross products of the rows
    let x = (rows[1].cross(rows[2]) * rhs[0]
        + rows[2].cross(rows[0]) * rhs[1]
        + rows[0].cross(rows[1]) * rhs[2])
        / det;
    x.is_finite().then_some(x)
}

/// The stations of a sector and what [`super::propose::Stations`] needs of
/// them.
#[derive(Clone, Debug)]
pub struct SectorStations {
    pub rings: Vec<Ring>,
    /// The anchors of each station as arc lengths: the two ends of the side
    /// on the axis and the sharp corners of the wall between.
    pub anchors: Vec<Vec<f64>>,
    pub sharp_at: Vec<bool>,
    /// The stations the blocks start and end at (pairs of segments).
    pub pinned: Vec<bool>,
    /// The anchor that starts the side on the axis, when the section
    /// reaches it.
    pub axis: Option<usize>,
    /// The angle of every station (radians).
    pub angles: Vec<f64>,
}

/// A corner of a section: the wall turns by more than this (degrees) over a
/// short stretch either side.
pub const CORNER_DEG: f64 = 30.0;

/// The stations of a sector: `steps` + 1 slices of the wall at equal
/// angles, the first and the last in the sector's two planes, and every
/// `steps / pairs / 2`-th station pinned, so the blocks turn in `pairs`
/// pairs of segments.
///
/// `vertices` and `triangles` are the wall facets alone (the two plane
/// faces of the cut left out). Refused when a section is not one piece,
/// does not reach the axis at both ends or not at all, or has another
/// number of corners than the first.
pub fn stations(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    sector: &Sector,
    steps: usize,
    pairs: usize,
) -> Result<SectorStations, String> {
    if pairs == 0 || steps == 0 || !steps.is_multiple_of(2 * pairs) {
        return Err("the stations of a sector come in pairs of equal segments".into());
    }
    let (lo, hi) = vertices.iter().fold(
        (
            Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), &p| {
            (
                Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        },
    );
    let size = (hi - lo).length();
    if !(size > 0.0 && size.is_finite()) {
        return Err("the wall has no size".into());
    }
    // Every wall vertex by its distance from the axis and its angle. A
    // vertex closer to a plane of the cut than the file's rounding lies in
    // it, one that close to the axis on it: a station a little inside a
    // plane then has those vertices behind it, whatever the rounding of
    // the file (an STL of single precision is off by 1e-7 of its size).
    let near = 1e-6 * size;
    let polar: Vec<(f64, f64)> = vertices
        .iter()
        .map(|&p| {
            let r = sector.radius(p);
            if r <= near {
                return (0.0, 0.0);
            }
            let d = p - sector.origin;
            let mut a = d
                .dot(sector.axis.cross(sector.start))
                .atan2(d.dot(sector.start));
            if a < 0.0 {
                a += std::f64::consts::TAU;
            }
            // within reach of a plane of the cut: in it
            let off = |b: f64| r * (a - b).sin().abs() <= near && (a - b).cos() > 0.0;
            if off(0.0) {
                a = 0.0;
            } else if off(sector.angle) {
                a = sector.angle;
            }
            (r, a)
        })
        .collect();
    // a station in a plane of the cut is sliced a little inside and turned
    // back into the plane: the wall's facets end on the plane
    let nudge = 1e-3 * sector.angle / steps as f64;
    let mut rings = Vec::with_capacity(steps + 1);
    let mut anchors = Vec::with_capacity(steps + 1);
    let mut axis_side = None;
    let mut angles = Vec::with_capacity(steps + 1);
    for k in 0..=steps {
        let a = sector.angle * k as f64 / steps as f64;
        let cut = a.clamp(nudge, sector.angle - nudge);
        let mut path = slice(vertices, &polar, triangles, sector, cut, size)
            .map_err(|e| format!("the section at {:.1}°: {e}", a.to_degrees()))?;
        if cut != a {
            for p in &mut path.points {
                *p = sector.rotate(*p, a - cut);
            }
        }
        let mut ring = ring(sector, a, path, size)
            .map_err(|e| format!("the section at {:.1}°: {e}", a.to_degrees()))?;
        let (corners, at) = corners_at(&ring.0, ring.1);
        ring.0.corners = corners;
        if let Some(first) = anchors.first().map(Vec::<f64>::len)
            && first != at.len()
        {
            return Err(format!(
                "the section at {:.1}° has {} corners and the first one {first}; a sector is blocked when its section keeps its corners round the axis",
                a.to_degrees(),
                at.len()
            ));
        }
        if k == 0 {
            axis_side = ring.1.then(|| at.len() - 1);
        } else if ring.1 != axis_side.is_some() {
            return Err(format!(
                "the section at {:.1}° {} the axis and the first one {}",
                a.to_degrees(),
                if ring.1 { "reaches" } else { "does not reach" },
                if ring.1 { "does not" } else { "does" },
            ));
        }
        rings.push(ring.0);
        anchors.push(at);
        angles.push(a);
    }
    let every = steps / (2 * pairs);
    Ok(SectorStations {
        sharp_at: vec![true; rings.len()],
        pinned: (0..=steps)
            .map(|k| k > 0 && k < steps && k % every == 0)
            .collect(),
        rings,
        anchors,
        axis: axis_side,
        angles,
    })
}

/// A slice of the wall: a path from one end to the other, or a closed
/// loop.
struct Path {
    points: Vec<Vec3>,
    closed: bool,
}

/// The slice of the wall by the half-plane at angle `a`: the crossing of
/// every facet, chained into one path.
fn slice(
    vertices: &[Vec3],
    polar: &[(f64, f64)],
    triangles: &[[usize; 3]],
    sector: &Sector,
    a: f64,
    size: f64,
) -> Result<Path, String> {
    let out = sector.out(a);
    // which side of the half-plane's plane each vertex is on, from its
    // angle, once per vertex so that the crossings chain; a point on the
    // axis counts as on the far side
    let side: Vec<f64> = polar.iter().map(|&(r, b)| r * (b - a).sin()).collect();
    let above = |v: usize| side[v] >= 0.0;
    // crossings keyed by the facet edge they lie on
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut point: std::collections::HashMap<(usize, usize), Vec3> = Default::default();
    let mut next: std::collections::HashMap<(usize, usize), Vec<(usize, usize)>> =
        Default::default();
    for t in triangles {
        let mut cut = Vec::with_capacity(2);
        for i in 0..3 {
            let (u, v) = (t[i], t[(i + 1) % 3]);
            if above(u) != above(v) {
                let k = key(u, v);
                let p = *point.entry(k).or_insert_with(|| {
                    let s = side[u] / (side[u] - side[v]);
                    vertices[u] + (vertices[v] - vertices[u]) * s
                });
                cut.push((k, p));
            }
        }
        if let [(ka, pa), (kb, pb)] = cut[..] {
            // the half of the plane on the far side of the axis is no
            // station of this sector
            let mid = (pa + pb) * 0.5;
            if (mid - sector.origin).dot(out) < -1e-9 * size {
                continue;
            }
            next.entry(ka).or_default().push(kb);
            next.entry(kb).or_default().push(ka);
        }
    }
    if next.is_empty() {
        return Err("the half-plane misses the wall".into());
    }
    let ends: Vec<(usize, usize)> = next
        .iter()
        .filter(|(_, n)| n.len() == 1)
        .map(|(&k, _)| k)
        .collect();
    if next.values().any(|n| n.len() > 2) {
        return Err("the wall crosses itself in the section".into());
    }
    let closed = ends.is_empty();
    if !(closed || ends.len() == 2) {
        return Err(format!(
            "the section falls into {} pieces",
            ends.len().div_ceil(2)
        ));
    }
    // walk from an end (the smaller key, so every station starts alike)
    let first = if closed {
        *next.keys().min().ok_or("an empty section")?
    } else {
        *ends.iter().min().ok_or("an empty section")?
    };
    let mut order = vec![first];
    let mut prev: Option<(usize, usize)> = None;
    let mut at = first;
    loop {
        let step = next[&at].iter().copied().find(|&k| Some(k) != prev);
        match step {
            Some(k) if k != first => {
                prev = Some(at);
                at = k;
                order.push(k);
            }
            _ => break,
        }
        if order.len() > next.len() {
            break;
        }
    }
    if order.len() != next.len() {
        return Err("the section falls into more than one piece".into());
    }
    // drop the points that fall together (crossings at a vertex on the
    // plane)
    let mut points: Vec<Vec3> = Vec::with_capacity(order.len());
    for k in order {
        let p = point[&k];
        if points
            .last()
            .is_none_or(|&q| (p - q).length() > 1e-9 * size)
        {
            points.push(p);
        }
    }
    if closed
        && points.len() > 1
        && let (Some(&a), Some(&b)) = (points.first(), points.last())
        && (a - b).length() <= 1e-9 * size
    {
        points.pop();
    }
    if points.len() < 3 {
        return Err("the section has no area".into());
    }
    Ok(Path { points, closed })
}

/// The ring of a station from its path: closed by the axis when the path
/// ends on it, counter-clockwise about the direction of rising angle, its
/// first point on the axis; and whether it has a side on the axis.
fn ring(sector: &Sector, a: f64, path: Path, size: f64) -> Result<(Ring, bool), String> {
    let normal = sector.turn(a);
    let mut points = path.points;
    let on_axis = !path.closed;
    if on_axis {
        let near = 1e-6 * size;
        for e in [0, points.len() - 1] {
            let r = sector.radius(points[e]);
            if r > near {
                return Err(format!(
                    "the section ends {r:.3e} from the axis; a sector whose section is open must end on the axis at both ends"
                ));
            }
            // exactly on the axis, the same point at every station
            let d = points[e] - sector.origin;
            points[e] = sector.origin + sector.axis * d.dot(sector.axis);
        }
    }
    // the polygon's area and centroid in its plane
    let c0 = points[0];
    let (mut area, mut moment) = (0.0, Vec3::ZERO);
    for i in 1..points.len() - 1 {
        let (p, q) = (points[i] - c0, points[i + 1] - c0);
        let twice = p.cross(q).dot(normal);
        area += 0.5 * twice;
        moment = moment + (p + q) * (twice / 6.0);
    }
    if area.abs() <= 1e-12 * size * size {
        return Err("the section has no area".into());
    }
    if area < 0.0 {
        // counter-clockwise about the normal; an open path keeps an axis
        // end first
        points.reverse();
        area = -area;
        moment = moment * -1.0;
    }
    let centroid = c0 + moment / area;
    Ok((
        Ring {
            level: a,
            points,
            normal,
            centroid,
            area,
            flatness: 0.0,
            corners: Vec::new(),
            planar: true,
        },
        on_axis,
    ))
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

/// The corners of a station and their arc lengths from its first point
/// (its anchors): the ends of the side on the axis (the first
/// and the last point when it has one) and every point where the loop
/// turns by more than [`CORNER_DEG`] across a short stretch, the sharpest
/// of a run.
fn corners_at(ring: &Ring, on_axis: bool) -> (Vec<usize>, Vec<f64>) {
    let p = &ring.points;
    let n = p.len();
    let s = arc(p);
    let perimeter = s[n];
    // the stretch: a hundredth of the loop either side
    let reach = 0.01 * perimeter;
    let at = |t: f64| -> Vec3 {
        let t = t.rem_euclid(perimeter);
        let i = s.partition_point(|&v| v <= t).clamp(1, n) - 1;
        let len = s[i + 1] - s[i];
        let u = if len > 0.0 { (t - s[i]) / len } else { 0.0 };
        p[i] + (p[(i + 1) % n] - p[i]) * u
    };
    let turn: Vec<f64> = (0..n)
        .map(|i| {
            if on_axis && (i == 0 || i == n - 1) {
                return 180.0;
            }
            let (a, b, c) = (at(s[i] - reach), p[i], at(s[i] + reach));
            let (u, v) = (unit(b - a), unit(c - b));
            u.dot(v).clamp(-1.0, 1.0).acos().to_degrees()
        })
        .collect();
    let mut corners: Vec<usize> = (0..n)
        .filter(|&i| {
            turn[i] > CORNER_DEG
                && (0..n).all(|j| {
                    // the sharpest point within the stretch (the first of
                    // equals)
                    let d = (s[j] - s[i]).abs();
                    let d = d.min(perimeter - d);
                    j == i || d > reach || turn[j] < turn[i] || (turn[j] == turn[i] && j > i)
                })
        })
        .collect();
    corners.sort_unstable();
    let at = corners.iter().map(|&i| s[i]).collect();
    (corners, at)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_sector_between_two_planes_runs_through_the_part() {
        // the planes y = 0 (normal -y) and the plane at 45° (normal out of
        // the part), the part between them about +z
        let a = PlaneFace {
            normal: Vec3::new(0.0, -1.0, 0.0),
            centroid: Vec3::new(2.0, 0.0, -0.5),
        };
        let c = std::f64::consts::FRAC_1_SQRT_2;
        let b = PlaneFace {
            normal: Vec3::new(-c, c, 0.0),
            centroid: Vec3::new(2.0 * c, 2.0 * c, -0.5),
        };
        let s = Sector::between(a, b).unwrap();
        assert!((s.axis - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12);
        assert!((s.start - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12);
        assert!((s.angle - std::f64::consts::FRAC_PI_4).abs() < 1e-12);
        assert!(s.radius(s.origin) < 1e-12 && s.origin.x.abs() < 1e-12);
        // the same faces the other way round: the same sector, turned
        let r = Sector::between(b, a).unwrap();
        assert!((r.axis + s.axis).length() < 1e-12);
        assert!((r.angle - s.angle).abs() < 1e-12);
        assert!(
            Sector::between(
                a,
                PlaneFace {
                    normal: Vec3::new(0.0, 1.0, 0.0),
                    centroid: Vec3::new(0.0, 3.0, 0.0),
                }
            )
            .is_none()
        );
    }

    /// The wall of the sector of `angle` of a cylinder of radius 1 and
    /// height 1 about +z (side, top and bottom, no cut faces; the top and
    /// the bottom with rings of vertices at the radii 0.001 and 0.5, as a
    /// mesher puts small facets round an axis), turned about (1, 1, 1)
    /// and moved off the origin; with `single`, every coordinate rounded
    /// to single precision as an STL holds it. With the sector between
    /// its two cut planes.
    fn cylinder_sector(angle: f64, single: bool) -> (Vec<Vec3>, Vec<[usize; 3]>, Sector) {
        let k = Vec3::new(1.0, 1.0, 1.0) / 3f64.sqrt();
        let (c, s) = (0.7f64.cos(), 0.7f64.sin());
        let turn = |x: Vec3| x * c + k.cross(x) * s + k * k.dot(x) * (1.0 - c);
        let shift = Vec3::new(0.3, -2.1, 5.7);
        let place = |x: Vec3| {
            let y = turn(x) + shift;
            if single {
                Vec3::new(y.x as f32 as f64, y.y as f32 as f64, y.z as f32 as f64)
            } else {
                y
            }
        };
        let (around, up) = (12, 4);
        let point = |r: f64, j: usize, z: f64| {
            let a = angle * j as f64 / around as f64;
            place(Vec3::new(r * a.cos(), r * a.sin(), z))
        };
        let mut vertices = vec![place(Vec3::ZERO), place(Vec3::new(0.0, 0.0, 1.0))];
        // the side, from the bottom rim to the top rim
        for i in 0..=up {
            for j in 0..=around {
                vertices.push(point(1.0, j, i as f64 / up as f64));
            }
        }
        let at = |i: usize, j: usize| 2 + i * (around + 1) + j;
        // the inner rings of the bottom (0, 1) and the top (2, 3)
        let inner = vertices.len();
        for z in [0.0, 1.0] {
            for r in [0.001, 0.5] {
                for j in 0..=around {
                    vertices.push(point(r, j, z));
                }
            }
        }
        let ring = |m: usize, j: usize| inner + m * (around + 1) + j;
        let mut triangles = Vec::new();
        for j in 0..around {
            // bottom (facing -z) and top (facing +z), from the axis out
            for (axis, rings, up_side) in [
                (0, [ring(0, j), ring(1, j), at(0, j)], false),
                (1, [ring(2, j), ring(3, j), at(up, j)], true),
            ] {
                let next = |v: usize| v + 1;
                let mut tri = |a: usize, b: usize, c: usize| {
                    triangles.push(if up_side { [a, b, c] } else { [a, c, b] });
                };
                tri(axis, rings[0], next(rings[0]));
                for w in rings.windows(2) {
                    tri(w[0], w[1], next(w[1]));
                    tri(w[0], next(w[1]), next(w[0]));
                }
            }
            for i in 0..up {
                triangles.push([at(i, j), at(i, j + 1), at(i + 1, j + 1)]);
                triangles.push([at(i, j), at(i + 1, j + 1), at(i + 1, j)]);
            }
        }
        let face = |normal: Vec3, centroid: Vec3| PlaneFace {
            normal: turn(normal),
            centroid: turn(centroid) + shift,
        };
        let a = face(Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.5, 0.0, 0.5));
        let b = face(
            Vec3::new(-angle.sin(), angle.cos(), 0.0),
            Vec3::new(0.5 * angle.cos(), 0.5 * angle.sin(), 0.5),
        );
        (vertices, triangles, Sector::between(a, b).unwrap())
    }

    // Invariant: the stations of a sector are the meridional sections at
    // equal angles from one cut plane to the other, each a rectangle on
    // the axis here (four anchors, the side from the last back to the
    // first on the axis), also when the STL holds its coordinates in
    // single precision: the vertices of a cut plane then lie on either
    // side of it by rounding, the more so the closer they are to the
    // axis, and must count as in it (an STL of a sector lost its first
    // station so). The layout of one block, carried round the axis, is
    // split at the axis into a kite and two blocks, which pass the check
    // and fill the sector. A change that slices the cut planes off by
    // rounding, or lets the block at the axis collapse, breaks it; the
    // engine tests see only scripted sectors in double precision.
    #[test]
    fn a_sector_is_sliced_into_sections_on_its_axis_and_carried_round_it() {
        use crate::block::propose::{CarryOptions, Stations, carry, catalogue};
        use crate::block::{check, grid};
        let angle = std::f64::consts::FRAC_PI_3;
        for single in [false, true] {
            let (v, t, s) = cylinder_sector(angle, single);
            assert!((s.angle - angle).abs() < 1e-6, "{}", s.angle);
            let ss = stations(&v, &t, &s, 16, 1).unwrap();
            assert_eq!(ss.rings.len(), 17);
            assert!(ss.anchors.iter().all(|a| a.len() == 4), "{:?}", ss.anchors);
            assert_eq!(ss.axis, Some(3));
            let pinned: Vec<usize> = (0..17).filter(|&k| ss.pinned[k]).collect();
            // the ends of a sweep are stations of the blocks anyway
            assert_eq!(pinned, [8]);
            let tol = if single { 1e-5 } else { 1e-9 };
            for ring in &ss.rings {
                // a rectangle of area 1 (less where it cuts the side between
                // two facet edges, 5° apart) with its ends on the axis
                assert!((ring.area.abs() - 1.0).abs() < 1e-3, "{}", ring.area);
                let ends = [ring.points[0], ring.points[ring.points.len() - 1]];
                assert!(ends.iter().all(|&x| s.radius(x) < tol), "{ends:?}");
            }
            let st = Stations {
                rings: &ss.rings,
                anchors: &ss.anchors,
                sharp_at: &ss.sharp_at,
                pinned: &ss.pinned,
                on_wall: None,
                closed: false,
                axis: ss.axis,
            };
            let layout = catalogue(&st, 0.5).unwrap();
            assert_eq!(layout.quads.len(), 1);
            let o = CarryOptions {
                max_turn_deg: 360.0,
                bend_rate: f64::INFINITY,
                change_rate: f64::INFINITY,
                along_longest: true,
                ..CarryOptions::default()
            };
            let b = carry(&st, &layout, &o).unwrap();
            assert_eq!(b.topology.blocks.len(), 3);
            check(&b.topology).unwrap();
            let on_axis = b
                .topology
                .vertices
                .iter()
                .filter(|&&x| s.radius(x) < tol)
                .count();
            assert_eq!(on_axis, 2);
            let g = grid::build(&b.topology).unwrap();
            let volume: f64 = g.volumes().iter().sum();
            let exact = angle / 2.0;
            assert!((volume - exact).abs() < 0.02 * exact, "{volume} {exact}");
            assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
        }
    }
}
