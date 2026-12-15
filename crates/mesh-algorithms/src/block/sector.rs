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
//!
//! The corners of the layout are found once, on the first section: the
//! corners its loop shows by its turn (sharp ones, and roundings that turn
//! by about a quarter turn within a tenth of the loop), and the corners
//! its cross field asks for where a rounding is too wide or turns too far
//! to be told by its turn ([`super::propose::field_corners`]). Every other
//! section takes them over where it has them, so a rounding that is just a
//! corner in one section and just none in the next does not change the
//! count.
//!
//! A section that does not reach the axis (the sector of a ring) is a
//! closed loop. It starts wherever the slice starts it, so its corners
//! are in order when they come once round the loop from the first of
//! them ([`follow`]); one without corners gets the four anchors of a
//! round pipe ([`quarters`]).

use mesh_core::geometry::{Vec3, symmetric_eigen};

use super::cross_field;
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
    /// Radians, in (0, 2π]: 2π for a whole turn ([`Sector::whole`]), whose
    /// last half-plane is its first.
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

    /// The half of a part of revolution behind the plane `face`, which
    /// holds the axis through `origin`: angle 0 and the angle π both lie in
    /// that plane, either side of the axis, and the sector runs from one
    /// to the other through the part.
    pub fn half(face: PlaneFace, origin: Vec3, axis: Vec3) -> Sector {
        let axis = unit(axis);
        // the direction of rising angle at angle 0 is axis x start: into
        // the part, against the face's normal
        Sector {
            origin,
            axis,
            start: unit(axis.cross(face.normal)),
            angle: std::f64::consts::PI,
        }
    }

    /// A whole turn about the line through `origin` along `axis`, a whole
    /// part of revolution: angle 0 along the unit vector square to the axis
    /// that is nearest the coordinate direction the axis is furthest from
    /// (any start would do: no plane of a cut says where it lies).
    pub fn whole(origin: Vec3, axis: Vec3) -> Sector {
        let axis = unit(axis);
        let least = if axis.x.abs() <= axis.y.abs() && axis.x.abs() <= axis.z.abs() {
            Vec3::new(1.0, 0.0, 0.0)
        } else if axis.y.abs() <= axis.z.abs() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        Sector {
            origin,
            axis,
            start: unit(least - axis * least.dot(axis)),
            angle: std::f64::consts::TAU,
        }
    }

    /// Whether the sector is a whole turn ([`Sector::whole`]).
    pub fn is_whole(&self) -> bool {
        self.angle >= std::f64::consts::TAU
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

/// A facet of a wall is part of a surface of revolution about an axis
/// when its normal points round the axis by at most this (degrees), seen
/// from the middle of the facet ([`axis_in_plane`]); a face within this
/// of square to the axis turns about every line along it.
pub const REVOLVED_DEG: f64 = 5.0;

/// A facet of a surface of revolution spans at most this much round the
/// axis (degrees): a circle of twelve flat facets still counts as round,
/// the side of a box does not.
pub const REVOLVED_SPAN_DEG: f64 = 30.0;

/// The axis of a wall of revolution that lies in a given plane
/// ([`axis_in_plane`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AxisFit {
    /// The point of the axis nearest the plane face's centroid.
    pub origin: Vec3,
    /// Unit vector.
    pub axis: Vec3,
    /// The share of the wall's area that is a surface of revolution about
    /// the axis, within [`REVOLVED_DEG`].
    pub revolved: f64,
    /// The same share of the wall that does not face along the axis. A
    /// flat face square to the axis is a surface of revolution about every
    /// line along it, so it tells the axis's direction and not its place:
    /// a flat box has a large share of such faces and no axis.
    pub turned: f64,
}

/// The axis of a part cut by one plane through its axis (a half model):
/// the line in the plane of `face` that the wall's normals meet.
/// `vertices` and `triangles` are the wall facets alone.
///
/// Every normal of a surface of revolution meets its axis. Two lines with
/// the directions d, n through the points q, c meet (or are parallel) when
/// d . ((c - q) x n) = 0, which is linear in the line's Plücker
/// coordinates (d, q x d): the fit of an axis to the normals of a surface
/// is an eigenvalue problem (Pottmann and Randrup, "Rotational and helical
/// surface approximation for reverse engineering", Computing 60, 1998).
/// A line in the plane with the unit normal N through p has the
/// coordinates d = a u + b v (u, v span the plane) and
/// q x d = p x d + k N, three numbers, and the residual of a facet is
/// a u . g + b v . g + k N . n with g = (c - p) x n. The sum of its
/// squares, weighted by area, is least for the eigenvector of the
/// smallest eigenvalue of a 2 x 2 matrix once k is eliminated.
///
/// A flat facet of a surface of revolution is a chord of it: its normal
/// lies in the plane through the axis and the middle of the facet, and
/// points round the axis by half the facet's span at its corners, one way
/// at one side and the other way at the other. So a facet is part of a
/// surface of revolution about a line when the sines of those angles at
/// its corners (the normal's part square to the line against the
/// direction round the line at the corner) lie evenly about zero, within
/// [`REVOLVED_DEG`], and are spread by no more than
/// [`REVOLVED_SPAN_DEG`]: a cylinder of 12 or of 200 facets is round, a
/// bump on it and the flat side of a box are not, however their triangles
/// lie. Facets whose middle is off by more than twice [`REVOLVED_DEG`]
/// (pockets, bumps, flat sides) are left out and the fit repeated, and of
/// the lines so found the one about which the largest share of the wall
/// is round is the axis. `None` when the wall has no such axis: every
/// direction in the plane fits alike (a ball), or the normals never leave
/// the plane's direction (a part extruded square to it).
pub fn axis_in_plane(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    face: PlaneFace,
) -> Option<AxisFit> {
    let n = unit(face.normal);
    let p = face.centroid;
    // two unit vectors that span the plane
    let least = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if n.y.abs() <= n.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let u = unit(least - n * least.dot(n));
    let v = n.cross(u);
    let wall = Wall::of(vertices, triangles, p)?;
    let (total, scale) = (wall.total, wall.scale);
    let (revolved, turned, q, d) = wall.refit(|keep| {
        let mut s = [[0.0f64; 3]; 3];
        for (f, _) in wall.facets.iter().zip(keep).filter(|(_, k)| **k) {
            // the square of the residual over the facet: it is linear in
            // the point, so the three edge midpoints give its integral
            for e in 0..3 {
                let c = (f.0[e] + f.0[(e + 1) % 3]) * 0.5;
                let g = (c - p).cross(f.2);
                let row = [u.dot(g), v.dot(g), n.dot(f.2)];
                for i in 0..3 {
                    for j in 0..3 {
                        s[i][j] += f.3 / 3.0 * row[i] * row[j];
                    }
                }
            }
        }
        // without k: the 2 x 2 matrix of (a, b)
        let (m11, m12, m22) = if s[2][2] > 1e-12 * total {
            (
                s[0][0] - s[0][2] * s[0][2] / s[2][2],
                s[0][1] - s[0][2] * s[1][2] / s[2][2],
                s[1][1] - s[1][2] * s[1][2] / s[2][2],
            )
        } else {
            (0.0, 0.0, 0.0)
        };
        let (mean, half) = (0.5 * (m11 + m22), 0.5 * (m11 - m22));
        let (small, large) = (mean - half.hypot(m12), mean + half.hypot(m12));
        // the normals never leave the plane's direction; every direction
        // fits (a ball), or none is better than the rest
        if s[2][2] <= 1e-12 * total || large <= 1e-9 * scale || small > 0.5 * large {
            return None;
        }
        // the eigenvector of the smallest eigenvalue is square to that of
        // the largest
        let angle = 0.5 * (2.0 * m12).atan2(m11 - m22);
        let (a, b) = (-angle.sin(), angle.cos());
        let k = -(a * s[0][2] + b * s[1][2]) / s[2][2];
        let d = u * a + v * b;
        Some((p + d.cross(n) * k, d))
    })?;
    Some(AxisFit {
        origin: q,
        axis: one_way(d),
        revolved,
        turned,
    })
}

/// The axis of a whole part of revolution (no cut face): the line the
/// wall's normals meet best, anywhere in space. `vertices` and
/// `triangles` are the wall facets.
///
/// The condition of [`axis_in_plane`] for a line through p + r along the
/// unit vector d, with the moment m = r x d about the wall's centroid p:
/// a facet's residual d . g + m . n, g = (c - p) x n, is linear in the six
/// numbers (d, m) (Pottmann and Randrup 1998, as there). With m eliminated
/// (m = -C^-1 B^T d from the 3 x 3 blocks of the facets' sum of squares)
/// the direction is the eigenvector of the smallest eigenvalue of the
/// 3 x 3 matrix A - B C^-1 B^T, and the line's point nearest p is
/// p + d x m (m's part along d, a screw's pitch, does not move it). The same rounds as there (pockets, bumps, flat faces left
/// out, the line about which most of the wall is round kept). Where the
/// normals keep to a plane (an open tube) the part of m square to it is a
/// pitch along the axis and is left at nil. `None` when the wall has no
/// single axis: two directions fit alike (a ball).
pub fn axis_of_revolution(vertices: &[Vec3], triangles: &[[usize; 3]]) -> Option<AxisFit> {
    // the wall's centroid by area, the point the moments are taken about
    let p = area_centroid(vertices, triangles)?;
    let wall = Wall::of(vertices, triangles, p)?;
    let (total, scale) = (wall.total, wall.scale);
    let (revolved, turned, q, d) = wall.refit(|keep| {
        let mut s = [[0.0f64; 6]; 6];
        for (f, _) in wall.facets.iter().zip(keep).filter(|(_, k)| **k) {
            for e in 0..3 {
                let c = (f.0[e] + f.0[(e + 1) % 3]) * 0.5;
                let g = (c - p).cross(f.2);
                let row = [g.x, g.y, g.z, f.2.x, f.2.y, f.2.z];
                for i in 0..6 {
                    for j in 0..6 {
                        s[i][j] += f.3 / 3.0 * row[i] * row[j];
                    }
                }
            }
        }
        let block = |r: usize, c: usize| {
            let mut m = [[0.0; 3]; 3];
            for (i, row) in m.iter_mut().enumerate() {
                for (j, x) in row.iter_mut().enumerate() {
                    *x = s[r + i][c + j];
                }
            }
            m
        };
        let (a, b, c) = (block(0, 0), block(0, 3), block(3, 3));
        // C^-1 from its eigenvectors; C is the sum of n n^T, and where the
        // normals keep to a plane (an open tube) m along its normal is a
        // pitch that no residual sees: it is left at nil
        let (cv, ce) = symmetric_eigen(c);
        let inverse = |x: Vec3| {
            ce.iter().zip(cv).fold(Vec3::ZERO, |sum, (e, v)| {
                if v > 1e-9 * total {
                    sum + *e * (e.dot(x) / v)
                } else {
                    sum
                }
            })
        };
        let row = |m: &[[f64; 3]; 3], i: usize| Vec3::new(m[i][0], m[i][1], m[i][2]);
        // B^T x: the columns of B dotted with x
        let bt = |x: Vec3| {
            Vec3::new(
                b[0][0] * x.x + b[1][0] * x.y + b[2][0] * x.z,
                b[0][1] * x.x + b[1][1] * x.y + b[2][1] * x.z,
                b[0][2] * x.x + b[1][2] * x.y + b[2][2] * x.z,
            )
        };
        let mut r = [[0.0; 3]; 3];
        for (i, out) in r.iter_mut().enumerate() {
            let bi = inverse(row(&b, i));
            for (j, x) in out.iter_mut().enumerate() {
                *x = a[i][j] - bi.dot(row(&b, j));
            }
        }
        let (rv, re) = symmetric_eigen(r);
        // two directions fit alike (a ball), or none is better than the
        // rest
        if rv[1] <= 1e-9 * scale || rv[0] > 0.5 * rv[1] {
            return None;
        }
        let d = unit(re[0]);
        // a part of m along d (a pitch) does not move the point
        let m = inverse(bt(d)) * -1.0;
        Some((p + d.cross(m), d))
    })?;
    Some(AxisFit {
        origin: q,
        axis: one_way(d),
        revolved,
        turned,
    })
}

/// One of the two directions of a line, the same for the same line: the
/// one whose largest component is positive.
fn one_way(d: Vec3) -> Vec3 {
    let lead = [d.x, d.y, d.z]
        .into_iter()
        .fold(0.0f64, |m, c| if c.abs() > m.abs() { c } else { m });
    if lead < 0.0 { d * -1.0 } else { d }
}

/// A facet of a wall: its corners, centroid, unit normal and area.
type WallFacet = ([Vec3; 3], Vec3, Vec3, f64);

/// The wall of a part with one cut plane, as the lines in that plane are
/// measured against it ([`axis_in_plane`], [`half_about`]).
struct Wall {
    facets: Vec<WallFacet>,
    /// Their area.
    total: f64,
    /// Their area times the squared distance from the cut face's centroid.
    scale: f64,
}

impl Wall {
    /// `None` for a wall without area, or one that lies in the point `p`.
    fn of(vertices: &[Vec3], triangles: &[[usize; 3]], p: Vec3) -> Option<Wall> {
        let facets: Vec<WallFacet> = triangles
            .iter()
            .filter_map(|t| {
                let x = t.map(|i| vertices[i]);
                let twice = (x[1] - x[0]).cross(x[2] - x[0]);
                let l = twice.length();
                (l > 0.0 && l.is_finite())
                    .then(|| (x, (x[0] + x[1] + x[2]) / 3.0, twice / l, 0.5 * l))
            })
            .collect();
        let total: f64 = facets.iter().map(|f| f.3).sum();
        let scale: f64 = facets.iter().map(|f| f.3 * (f.1 - p).dot(f.1 - p)).sum();
        (total > 0.0 && scale > 0.0).then_some(Wall {
            facets,
            total,
            scale,
        })
    }

    /// The rounds of an axis fit: `fit` gives the line (a point and a
    /// direction) fitted to the facets kept, `None` where they have none.
    /// The fit is repeated without the facets that do not lie to the last
    /// line (pockets, bumps, flat sides), until the line stands, and the
    /// line about which the most of the wall is round is kept, with its
    /// shares ([`Wall::shares`]): a large flat face pulls the first fit off
    /// by degrees and the next ones set it right, while on a wall that is
    /// bumps for half the fits drift away from a good first one. `None`
    /// when the whole wall has no line; once facets are left out, too few
    /// to say leave the last line standing.
    fn refit(
        &self,
        fit: impl Fn(&[bool]) -> Option<(Vec3, Vec3)>,
    ) -> Option<(f64, f64, Vec3, Vec3)> {
        const ROUNDS: usize = 8;
        let off = (2.0 * REVOLVED_DEG).to_radians().sin();
        let mut keep = vec![true; self.facets.len()];
        let mut last: Option<(Vec3, Vec3)> = None;
        let mut best: Option<(f64, f64, Vec3, Vec3)> = None;
        for turn in 0..ROUNDS {
            let Some((q, d)) = fit(&keep) else {
                if turn == 0 {
                    return None;
                }
                break;
            };
            let still = last.is_some_and(|(q0, d0): (Vec3, Vec3)| {
                (q - q0).length() <= 1e-12 * (self.scale / self.total).sqrt()
                    && d.cross(d0).length() <= 1e-12
            });
            last = Some((q, d));
            if still {
                break;
            }
            let (revolved, turned) = self.shares(q, d);
            if best.is_none_or(|b| turned >= b.1) {
                best = Some((revolved, turned, q, d));
            }
            keep = self
                .facets
                .iter()
                .map(|f| round(self.lie(f, q, d), off))
                .collect();
        }
        best
    }

    /// How a facet lies to the surface of revolution about the line through
    /// `q` along `d`: how far the middle of its corners' sines is off zero,
    /// and half their spread; `None` for a face square to the line.
    fn lie(&self, f: &WallFacet, q: Vec3, d: Vec3) -> Option<(f64, f64)> {
        lie(&f.0, f.2, q, d, 1e-9 * (self.scale / self.total).sqrt())
    }

    /// The shares of the wall that are a surface of revolution about the
    /// line through `q` along `d`: of all of it, and of the facets off the
    /// line's direction.
    fn shares(&self, q: Vec3, d: Vec3) -> (f64, f64) {
        let limit = REVOLVED_DEG.to_radians().sin();
        // area: all, of revolution; off the direction: all, of revolution
        let mut area = [0.0f64; 4];
        for f in &self.facets {
            let lie = self.lie(f, q, d);
            let (round, cap) = (round(lie, limit), lie.is_none());
            area[0] += f.3;
            if round {
                area[1] += f.3;
            }
            if !cap {
                area[2] += f.3;
                if round {
                    area[3] += f.3;
                }
            }
        }
        (
            area[1] / area[0],
            if area[2] > 0.0 {
                area[3] / area[2]
            } else {
                0.0
            },
        )
    }
}

/// How a facet with the corners `x` and the unit normal `n` lies to the
/// surface of revolution about the line through `q` along the unit vector
/// `d` ([`Wall::lie`]); corners within `on_axis` of the line have no
/// direction round it and are left out.
pub(crate) fn lie(x: &[Vec3; 3], n: Vec3, q: Vec3, d: Vec3, on_axis: f64) -> Option<(f64, f64)> {
    let along = n.dot(d);
    if along.abs() >= REVOLVED_DEG.to_radians().cos() {
        return None;
    }
    let across = (1.0 - along * along).sqrt();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &x in x {
        let around = d.cross(x - q);
        let l = around.length();
        // a corner on the axis has no direction round it
        if l > on_axis {
            let sine = n.dot(around) / (l * across);
            lo = lo.min(sine);
            hi = hi.max(sine);
        }
    }
    Some(if lo > hi {
        (0.0, 0.0)
    } else {
        (0.5 * (hi + lo).abs(), 0.5 * (hi - lo))
    })
}

/// A facet that lies so ([`Wall::lie`]) is part of a surface of
/// revolution: its middle within `off`, its spread within
/// [`REVOLVED_SPAN_DEG`].
pub(crate) fn round(lie: Option<(f64, f64)>, off: f64) -> bool {
    let spread = (0.5 * REVOLVED_SPAN_DEG).to_radians().sin();
    lie.is_none_or(|(middle, half)| middle <= off && half <= spread)
}

/// A part with one cut plane is a half model when at least this share of
/// its walls that turn about a line in that plane are a surface of
/// revolution about it ([`AxisFit::turned`]): half, so that no second line
/// can hold as much.
pub const HALF_TURNED: f64 = 0.5;

/// The cut face of a half model lies on both sides of the axis: it reaches
/// at least this far out on its shorter side, as a share of the longer one
/// (1 for a part of revolution, 0 for a sector with one of its two cut
/// faces).
pub const HALF_REACH: f64 = 0.5;

/// A line named by hand for the axis of a half model may leave the cut
/// plane by the rounding of its numbers: its direction by at most this
/// (degrees), its point by at most [`AXIS_OFF`] of the part's size. It is
/// laid into the plane ([`half_about`]).
pub const AXIS_OFF_DEG: f64 = 1.0;

/// See [`AXIS_OFF_DEG`]: a share of the diagonal of the part's box.
pub const AXIS_OFF: f64 = 0.01;

/// Why a part with one cut plane is no half model ([`half_model`],
/// [`half_about`]), or a part without cut faces no whole part of
/// revolution ([`whole_part`], [`whole_about`]: no axis, or too little of
/// the walls turns about it).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NoHalf {
    /// The walls turn about no line in the plane (about no line at all, for
    /// a whole part; a ball turns about every line through its centre).
    NoAxis,
    /// Too little of the walls that turn about the best line in the plane
    /// is a surface of revolution about it ([`AxisFit::turned`] under
    /// [`HALF_TURNED`]); the line and its shares.
    Turned(AxisFit),
    /// The cut face lies on one side of the line: a sector with one cut
    /// face, not a half.
    OneSided,
    /// The line named by hand does not lie in the cut plane: its direction
    /// leaves the plane by `degrees`, its point by `distance`; `allowed` is
    /// the distance taken as rounding ([`AXIS_OFF`] of the part's size).
    OffPlane {
        degrees: f64,
        distance: f64,
        allowed: f64,
    },
}

/// The half model a part with one cut plane is: a part of revolution cut
/// by the plane of `face` through its axis, as the sector of half a turn
/// about that axis and the fit that found it. `walls` are the facets of
/// the wall, `cut` those of the cut face.
///
/// Three things make a half model: its walls turn about a line in the
/// plane ([`axis_in_plane`]), at least [`HALF_TURNED`] of those that can
/// tell are a surface of revolution about it, and the cut face lies on
/// both sides of the line ([`HALF_REACH`]).
pub fn half_model(
    vertices: &[Vec3],
    walls: &[[usize; 3]],
    cut: &[[usize; 3]],
    face: PlaneFace,
) -> Result<(Sector, AxisFit), NoHalf> {
    let fit = axis_in_plane(vertices, walls, face).ok_or(NoHalf::NoAxis)?;
    if fit.turned < HALF_TURNED {
        return Err(NoHalf::Turned(fit));
    }
    let sector = Sector::half(face, fit.origin, fit.axis);
    if !on_both_sides(vertices, cut, &sector) {
        return Err(NoHalf::OneSided);
    }
    Ok((sector, fit))
}

/// The cut face of a half model lies on both sides of its axis
/// ([`HALF_REACH`]): how far it reaches out from the axis at the angle 0
/// and at the angle π.
fn on_both_sides(vertices: &[Vec3], cut: &[[usize; 3]], sector: &Sector) -> bool {
    let mut reach = [0.0f64; 2];
    for &i in cut.iter().flatten() {
        let out = (vertices[i] - sector.origin).dot(sector.start);
        reach[usize::from(out < 0.0)] = reach[usize::from(out < 0.0)].max(out.abs());
    }
    let (near, far) = (reach[0].min(reach[1]), reach[0].max(reach[1]));
    near >= HALF_REACH * far
}

/// The half model of a part with one cut plane about an axis named by
/// hand: the line through `point` along `direction` (any length, either
/// way). The engineer says where the axis is, so the walls are not asked
/// ([`HALF_TURNED`] does not apply: a part whose wall is bumps or pockets
/// for more than half has an axis all the same); the shares of the wall
/// that are a surface of revolution about the line are measured and
/// returned as for a fitted axis.
///
/// Two things are asked: the line lies in the plane of `face`, within the
/// rounding of its numbers ([`AXIS_OFF_DEG`], [`AXIS_OFF`]), and is then
/// laid into it; and the cut face lies on both sides of it
/// ([`HALF_REACH`]). The origin is the point of the line nearest the cut
/// face's centroid and the direction the one of the two that
/// [`axis_in_plane`] gives, so the line the fit finds, named by hand, is
/// the same sector.
pub fn half_about(
    vertices: &[Vec3],
    walls: &[[usize; 3]],
    cut: &[[usize; 3]],
    face: PlaneFace,
    point: Vec3,
    direction: Vec3,
) -> Result<(Sector, AxisFit), NoHalf> {
    let n = unit(face.normal);
    let c = face.centroid;
    let length = direction.length();
    if !(length > 0.0 && length.is_finite()) {
        return Err(NoHalf::NoAxis);
    }
    let d = direction / length;
    let (lo, hi) = vertices.iter().fold(
        (
            Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        },
    );
    let allowed = AXIS_OFF * (hi - lo).length();
    let degrees = d.dot(n).abs().min(1.0).asin().to_degrees();
    let distance = (point - c).dot(n).abs();
    if !(degrees <= AXIS_OFF_DEG && distance <= allowed) {
        return Err(NoHalf::OffPlane {
            degrees,
            distance,
            allowed,
        });
    }
    // laid into the plane
    let axis = one_way(unit(d - n * d.dot(n)));
    let q = point - n * (point - c).dot(n);
    let origin = q + axis * (c - q).dot(axis);
    let sector = Sector::half(face, origin, axis);
    if !on_both_sides(vertices, cut, &sector) {
        return Err(NoHalf::OneSided);
    }
    let (revolved, turned) =
        Wall::of(vertices, walls, c).map_or((0.0, 0.0), |wall| wall.shares(origin, axis));
    Ok((
        sector,
        AxisFit {
            origin,
            axis,
            revolved,
            turned,
        },
    ))
}

/// The centroid of the facets `triangles` by area; `None` without area.
fn area_centroid(vertices: &[Vec3], triangles: &[[usize; 3]]) -> Option<Vec3> {
    let (mut area, mut moment) = (0.0, Vec3::ZERO);
    for t in triangles {
        let x = t.map(|i| vertices[i]);
        let a = 0.5 * (x[1] - x[0]).cross(x[2] - x[0]).length();
        if a.is_finite() {
            area += a;
            moment = moment + (x[0] + x[1] + x[2]) * (a / 3.0);
        }
    }
    (area > 0.0).then(|| moment / area)
}

/// The whole part of revolution a part without cut faces is: the sector of
/// a whole turn about the axis its walls turn about ([`axis_of_revolution`])
/// and the fit that found it, when at least [`HALF_TURNED`] of the walls
/// that can tell are a surface of revolution about it, as for a half
/// model. `walls` are all of the part's facets.
pub fn whole_part(vertices: &[Vec3], walls: &[[usize; 3]]) -> Result<(Sector, AxisFit), NoHalf> {
    let fit = axis_of_revolution(vertices, walls).ok_or(NoHalf::NoAxis)?;
    if fit.turned < HALF_TURNED {
        return Err(NoHalf::Turned(fit));
    }
    Ok((Sector::whole(fit.origin, fit.axis), fit))
}

/// The whole part of revolution about an axis named by hand: the line
/// through `point` along `direction` (any length, either way), whatever
/// share of the walls turns about it ([`HALF_TURNED`] does not apply; the
/// shares are measured and returned as for a fitted axis). The origin is
/// the point of the line nearest the walls' centroid and the direction
/// the one of the two that [`axis_of_revolution`] gives, so the line the
/// fit finds, named by hand, is the same sector. `None` for a line
/// without a direction ([`NoHalf::NoAxis`]).
pub fn whole_about(
    vertices: &[Vec3],
    walls: &[[usize; 3]],
    point: Vec3,
    direction: Vec3,
) -> Result<(Sector, AxisFit), NoHalf> {
    let length = direction.length();
    if !(length > 0.0 && length.is_finite()) {
        return Err(NoHalf::NoAxis);
    }
    let axis = one_way(direction / length);
    let c = area_centroid(vertices, walls).ok_or(NoHalf::NoAxis)?;
    let origin = point + axis * (c - point).dot(axis);
    let (revolved, turned) =
        Wall::of(vertices, walls, c).map_or((0.0, 0.0), |wall| wall.shares(origin, axis));
    Ok((
        Sector::whole(origin, axis),
        AxisFit {
            origin,
            axis,
            revolved,
            turned,
        },
    ))
}

/// The stations of a sector and what [`super::propose::Stations`] needs of
/// them.
#[derive(Clone, Debug)]
pub struct SectorStations {
    pub rings: Vec<Ring>,
    /// The anchors of each station as arc lengths: the two ends of the side
    /// on the axis and the corners of the wall between; the corners of a
    /// closed section in the order of the first one, from wherever the
    /// loop starts; four points of a closed section without corners.
    pub anchors: Vec<Vec<f64>>,
    /// Whether the anchors are corners of the section: not those of a
    /// closed section without corners.
    pub sharp_at: Vec<bool>,
    /// The stations the blocks start and end at (pairs of segments).
    pub pinned: Vec<bool>,
    /// The anchor that starts the side on the axis, when the section
    /// reaches it.
    pub axis: Option<usize>,
    /// The angle of every station (radians).
    pub angles: Vec<f64>,
    /// The anchors that are rounded corners by the first section's cross
    /// field, with their quarter turns
    /// ([`super::propose::Stations::rounded`]).
    pub rounded: Vec<(usize, i32)>,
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
/// faces of the cut left out). The corners are those of the first section
/// (see the module), followed through the others; a section off the axis
/// that has none (a round one, the section of a ring) gets the four
/// anchors of a round pipe at every station ([`quarters`]), which are no
/// sharp corners. Refused when a section is not one piece, does not reach
/// the axis at both ends or not at all, or has no room for the corners of
/// the first one in their order.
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
    let mut rings: Vec<Ring> = Vec::with_capacity(steps + 1);
    let mut anchors: Vec<Vec<f64>> = Vec::with_capacity(steps + 1);
    let mut axis_side = None;
    let mut angles = Vec::with_capacity(steps + 1);
    // the corners of the first section, where they are in it (radius,
    // height), with the quarter turns of those its field gave
    let mut reference: Vec<([f64; 2], Option<i32>)> = Vec::new();
    let mut rounded: Vec<(usize, i32)> = Vec::new();
    // a closed section without corners: the four anchors of a round pipe
    let mut round = false;
    for k in 0..=steps {
        let a = sector.angle * k as f64 / steps as f64;
        // the last station of a whole turn is its first
        if k == steps
            && sector.is_whole()
            && let (Some(ring), Some(at)) = (rings.first(), anchors.first())
        {
            let (ring, at) = (ring.clone(), at.clone());
            rings.push(ring);
            anchors.push(at);
            angles.push(a);
            continue;
        }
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
        let corners = if k == 0 {
            // the corners of the first section: those its loop shows, and
            // those its cross field needs on its roundings
            let (mut corners, _) = corners_at(&ring.0, ring.1);
            ring.0.corners = corners.clone();
            let extra = super::propose::field_corners(&ring.0, &cross_field::Options::default());
            corners.extend(extra.iter().map(|e| e.0));
            corners.sort_unstable();
            corners.dedup();
            reference = corners
                .iter()
                .map(|&c| {
                    let given = extra.iter().find(|e| e.0 == c).map(|e| e.1);
                    (meridian(sector, ring.0.points[c]), given)
                })
                .collect();
            rounded = reference
                .iter()
                .enumerate()
                .filter_map(|(m, r)| r.1.map(|q| (m, q)))
                .collect();
            axis_side = ring.1.then(|| corners.len() - 1);
            round = corners.is_empty() && !ring.1;
            corners
        } else {
            if ring.1 != axis_side.is_some() {
                return Err(format!(
                    "the section at {:.1}° {} the axis and the first one {}",
                    a.to_degrees(),
                    if ring.1 { "reaches" } else { "does not reach" },
                    if ring.1 { "does not" } else { "does" },
                ));
            }
            follow(&ring.0, ring.1, &reference, sector)
                .map_err(|e| format!("the section at {:.1}° {e}", a.to_degrees()))?
        };
        if round {
            anchors.push(quarters(&ring.0, sector, a).ok_or_else(|| {
                format!(
                    "the section at {:.1}° has no corners and does not run once round its centroid; a section without corners is blocked as a round one",
                    a.to_degrees()
                )
            })?);
        } else {
            let s = arc(&ring.0.points);
            anchors.push(corners.iter().map(|&i| s[i]).collect());
        }
        ring.0.corners = corners;
        rings.push(ring.0);
        angles.push(a);
    }
    let every = steps / (2 * pairs);
    Ok(SectorStations {
        sharp_at: vec![!round; rings.len()],
        pinned: (0..=steps)
            .map(|k| k > 0 && k < steps && k % every == 0)
            .collect(),
        rings,
        anchors,
        axis: axis_side,
        angles,
        rounded,
    })
}

/// The anchors of a closed section without corners, as a sweep gives a
/// round section its four: where the rays from its centroid at 45° + 90° m
/// meet the loop, as arc lengths. The angles are measured in the station's
/// half-plane from the direction of the axis towards the direction away
/// from it (the way the loop runs), so the anchors lie alike at every
/// station, in the loop's order, and the sides between them face along
/// the axis and across it. `None` when a ray does not meet the loop in one
/// point: the loop does not run once round its centroid, as that of a
/// convex section does.
fn quarters(ring: &Ring, sector: &Sector, a: f64) -> Option<Vec<f64>> {
    let p = &ring.points;
    let n = p.len();
    let s = arc(p);
    let (e1, e2) = (sector.axis, sector.out(a));
    let flat: Vec<[f64; 2]> = p
        .iter()
        .map(|&x| {
            let d = x - ring.centroid;
            [d.dot(e1), d.dot(e2)]
        })
        .collect();
    let size = flat.iter().map(|x| x[0].hypot(x[1])).fold(0.0, f64::max);
    // a ray through a point of the loop meets the pieces before and after
    // it, both within rounding of their ends: one crossing
    let same = 1e-9;
    let mut at = Vec::with_capacity(4);
    for m in 0..4 {
        let (sin, cos) = (45.0 + 90.0 * m as f64).to_radians().sin_cos();
        // the ray l (cos, sin) meets the piece from point i at its share t
        let mut hit: Option<(f64, f64)> = None;
        for i in 0..n {
            let (u, v) = (flat[i], flat[(i + 1) % n]);
            let e = [v[0] - u[0], v[1] - u[1]];
            let det = e[0] * sin - e[1] * cos;
            if det == 0.0 {
                continue;
            }
            let l = (e[0] * u[1] - e[1] * u[0]) / det;
            let t = (cos * u[1] - sin * u[0]) / det;
            if l > 0.0 && t >= -same && t <= 1.0 + same {
                match hit {
                    Some((other, _)) if (l - other).abs() > same * size => return None,
                    Some(_) => {}
                    None => hit = Some((l, s[i] + t.clamp(0.0, 1.0) * (s[i + 1] - s[i]))),
                }
            }
        }
        at.push(hit?.1);
    }
    Some(at)
}

/// A point of the sector in its half-plane: its distance from the axis and
/// its height along it.
fn meridian(sector: &Sector, p: Vec3) -> [f64; 2] {
    [sector.radius(p), (p - sector.origin).dot(sector.axis)]
}

/// The corners of the first section in another one, in the same order:
/// rising along a section that runs from the axis to the axis, and once
/// round a closed loop from the first of them, since a closed loop starts
/// at a point that depends on how the file numbers its vertices.
///
/// A corner the first section shows itself (`None` in `reference`) is the
/// nearest corner this section shows ([`corners_at`]) within
/// [`SOFT_REACH`] of the loop from where the first section has it, the
/// closest pairs first: a corner may move with the wall round the axis. A
/// corner this section does not show, and every corner the field gave the
/// first section, is the point of the loop nearest to where the first
/// section has it, between its neighbours. Corners this section shows
/// beside those (a bump that ends in this section) are none of the
/// layout's.
fn follow(
    ring: &Ring,
    on_axis: bool,
    reference: &[([f64; 2], Option<i32>)],
    sector: &Sector,
) -> Result<Vec<usize>, String> {
    let lost = "does not have the corners of the first one in their order; a sector is blocked when its section keeps its corners round the axis";
    let p = &ring.points;
    let n = p.len();
    let m = reference.len();
    let at: Vec<[f64; 2]> = p.iter().map(|&x| meridian(sector, x)).collect();
    let apart = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);
    let reach = SOFT_REACH * arc(p)[n];
    let (own, _) = corners_at(ring, on_axis);
    let mut pairs: Vec<(f64, usize, usize)> = Vec::new();
    for (j, r) in reference.iter().enumerate() {
        if r.1.is_some() {
            continue;
        }
        for (i, &c) in own.iter().enumerate() {
            let d = apart(r.0, at[c]);
            if d <= reach {
                pairs.push((d, j, i));
            }
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut placed: Vec<Option<usize>> = vec![None; m];
    let mut used = vec![false; own.len()];
    for &(_, j, i) in &pairs {
        if placed[j].is_none() && !used[i] {
            placed[j] = Some(own[i]);
            used[i] = true;
        }
    }
    for j in 0..m {
        if placed[j].is_some() {
            continue;
        }
        // the stretch of the loop between its neighbours: from the axis to
        // the axis, or once round a closed loop, which starts anywhere
        let (lo, hi) = if on_axis {
            (
                (0..j).rev().find_map(|i| placed[i]).map_or(0, |v| v + 1),
                (j + 1..m).find_map(|i| placed[i]).unwrap_or(n),
            )
        } else {
            let before = (1..m).find_map(|d| placed[(j + m - d) % m]);
            let after = (1..m).find_map(|d| placed[(j + d) % m]);
            match (before, after) {
                (Some(b), Some(a)) => (b + 1, if a > b { a } else { a + n }),
                _ => (0, n),
            }
        };
        let v = (lo..hi)
            .map(|i| i % n)
            .min_by(|&a, &b| apart(at[a], reference[j].0).total_cmp(&apart(at[b], reference[j].0)))
            .ok_or(lost)?;
        placed[j] = Some(v);
    }
    let corners: Vec<usize> = placed.into_iter().flatten().collect();
    // in their order: rising from the axis, or once round a closed loop
    // from the first of them
    let from = if on_axis {
        0
    } else {
        corners.first().copied().unwrap_or(0)
    };
    let round: Vec<usize> = corners.iter().map(|&c| (c + n - from) % n).collect();
    if corners.len() != m || round.windows(2).any(|w| w[0] >= w[1]) {
        return Err(lost.into());
    }
    Ok(corners)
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
            // station of this sector: a crossing is kept when it reaches the
            // near side (one across the axis is cut there below)
            let reach = (pa - sector.origin)
                .dot(out)
                .max((pb - sector.origin).dot(out));
            if reach <= 1e-9 * size {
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
    // an end across the axis is cut at it: where the axis passes through
    // a facet and not through a vertex (a flat end tessellated without a
    // point at its middle, an axis named by hand)
    if !closed && points.len() > 1 {
        let reach = |p: Vec3| (p - sector.origin).dot(out);
        for (e, inner) in [(0, 1), (points.len() - 1, points.len() - 2)] {
            let (a, b) = (reach(points[e]), reach(points[inner]));
            if a < -1e-9 * size && b > a {
                points[e] = points[e] + (points[inner] - points[e]) * (a / (a - b));
            }
        }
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

/// The corners a station shows by its turn and their arc lengths from its
/// first point (its anchors): the ends of the side on the axis (the first
/// and the last point when it has one), every point where the loop turns
/// by more than [`CORNER_DEG`] across a short stretch, the sharpest of a
/// run, and one point in the middle of every rounding that turns by more
/// than [`SOFT_DEG`] within [`SOFT_REACH`] of the loop either side. A
/// sharp corner that turns by [`STRONG_DEG`] or more at its point stays a
/// corner beside a rounding; a rounding that turns by [`MOST_SOFT_DEG`] or
/// more is more than one corner and gets none here.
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
    // Rounded corners: where the wall turns by more than SOFT_DEG within a
    // tenth of the loop, more than a sharp corner there explains, one
    // corner at the middle of the turn. The layout of the section has its
    // corner there, on the rounding itself (`propose::cross_field`).
    let soft_reach = SOFT_REACH * perimeter;
    let window = |i: usize| -> (f64, f64) {
        // a window that would run past an end on the axis is cut there
        if on_axis {
            (
                (s[i] - soft_reach).max(0.0),
                (s[i] + soft_reach).min(s[n - 1]),
            )
        } else {
            (s[i] - soft_reach, s[i] + soft_reach)
        }
    };
    let wide: Vec<f64> = (0..n)
        .map(|i| {
            if on_axis && (i == 0 || i == n - 1) {
                return 0.0;
            }
            let (lo, hi) = window(i);
            let (a, b, c) = (at(lo), p[i], at(hi));
            let (u, v) = (unit(b - a), unit(c - b));
            u.dot(v).clamp(-1.0, 1.0).acos().to_degrees()
        })
        .collect();
    let close = |i: usize, j: usize| {
        let d = (s[j] - s[i]).abs();
        d.min(perimeter - d) <= soft_reach
    };
    // The turn of the loop at each point itself, between the pieces before
    // and after it. The tiny pieces go first: a slice through two facets of
    // a curved wall leaves a piece of a ten-thousandth of the loop beside a
    // facet edge, in any direction.
    let tiny = 1e-3 * perimeter;
    let mut kept = vec![false; n];
    let mut last: Option<usize> = None;
    for (i, keep) in kept.iter_mut().enumerate() {
        if last.is_none_or(|j| (p[i] - p[j]).length() >= tiny) {
            *keep = true;
            last = Some(i);
        }
    }
    let at_point: Vec<f64> = (0..n)
        .map(|i| {
            if on_axis && (i == 0 || i == n - 1) {
                return 180.0;
            }
            let far = |step: usize| {
                let mut j = (i + step) % n;
                while j != i && (p[j] - p[i]).length() < tiny {
                    j = (j + step) % n;
                }
                p[j]
            };
            let (a, b) = (far(n - 1), far(1));
            let (u, v) = (unit(p[i] - a), unit(b - p[i]));
            u.dot(v).clamp(-1.0, 1.0).acos().to_degrees()
        })
        .collect();
    // a corner that stands for a quarter turn by itself
    let strong = |c: usize| at_point[c] >= STRONG_DEG;
    let mut soft: Vec<usize> = Vec::new();
    for i in 0..n {
        let peak = (0..n)
            .all(|j| j == i || !close(i, j) || wide[j] < wide[i] || (wide[j] == wide[i] && j > i));
        if !(wide[i] > SOFT_DEG && peak) {
            continue;
        }
        // a sharp corner in the window that turns as much is the corner
        let sharp_here = corners
            .iter()
            .any(|&c| close(i, c) && wide[c] - turn[c] <= ROUNDED_DEG);
        if sharp_here {
            continue;
        }
        // the turn of the rounding along the loop, without the corners in
        // the window that stand for a quarter turn by themselves
        let (lo, hi) = window(i);
        let mut inside: Vec<(f64, usize)> = (0..n)
            .filter(|&k| !(on_axis && (k == 0 || k == n - 1)))
            .map(|k| ((s[k] - lo).rem_euclid(perimeter), k))
            .filter(|&(r, _)| r < hi - lo)
            .collect();
        inside.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut walk: Vec<(f64, usize)> = Vec::with_capacity(inside.len());
        let mut done = 0.0;
        for &(_, k) in &inside {
            // the points beside a tiny piece turn as their neighbour does:
            // one of them counts
            if kept[k] && !strong(k) {
                done += at_point[k];
            }
            walk.push((done, k));
        }
        // less than half a quarter turn beside a sharp corner is no corner
        if done < STRONG_DEG {
            continue;
        }
        // A rounding that turns by a quarter turn and a half or more is
        // not one corner (a half round is two): its corners are left to
        // the section's cross field (`propose::field_corners`), and the
        // points of the rounding that turn most within their short stretch
        // are none.
        if done >= MOST_SOFT_DEG {
            corners.retain(|&c| !close(i, c) || strong(c));
            continue;
        }
        // one corner in the middle of the turn: where half of it is done
        let half = 0.5 * done;
        if let Some(&(_, mid)) = walk
            .iter()
            .min_by(|a, b| (a.0 - half).abs().total_cmp(&(b.0 - half).abs()))
        {
            // the corners the rounding takes in go, but those that stand
            // for a quarter turn by themselves
            corners.retain(|&c| !close(mid, c) || strong(c));
            soft.push(mid);
        }
    }
    corners.extend(soft);
    corners.sort_unstable();
    corners.dedup();
    let at = corners.iter().map(|&i| s[i]).collect();
    (corners, at)
}

/// A rounded corner: the wall turns by more than this (degrees) within
/// [`SOFT_REACH`] of the loop either side.
pub const SOFT_DEG: f64 = 60.0;
/// A stretch of the loop that turns by this much (degrees) or more is more
/// than one corner.
pub const MOST_SOFT_DEG: f64 = 135.0;
/// A corner where the wall turns by this much (degrees) at the point itself
/// stands for a quarter turn by itself (a cross field rounds the turn of a
/// corner to quarter turns) and is not taken into a rounding beside it; a
/// rounding that turns by less is no corner.
pub const STRONG_DEG: f64 = 45.0;
/// Half the stretch of the loop a rounded corner turns within, as a share
/// of the loop.
pub const SOFT_REACH: f64 = 0.05;
/// A corner whose turn over that stretch exceeds its own turn by more than
/// this (degrees) lies in a rounding.
pub const ROUNDED_DEG: f64 = 20.0;

#[cfg(test)]
#[path = "../../../../test-fixtures/sections.rs"]
mod sections;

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
                rounded: &ss.rounded,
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

    // Invariant: the kite at the axis takes the first cells of the sides
    // that leave the axis, as many as it has across the turn: its cells
    // along a side are as long as the cells of the rest of the side. Here
    // a 45° sector of a cylinder of radius 1, 32 cells around its section
    // (cells of 0.125): a side has 8 cells, the turn 3 per half, so the
    // kite ends at 3/8 of the side and 5 cells follow, all 0.125 long. A
    // kite at a fixed half of the side (as it was: 3 cells of 0.167 beside
    // 4 of 0.125) breaks it; with a wall spacing carried across the axis
    // the kite's wide cells were cut into thin wedge-shaped layers there,
    // which a solver reads as skewed. The test above has a kite of half the
    // side by its counts (4 cells, 2 across the turn).
    #[test]
    fn the_kite_at_the_axis_has_cells_as_long_as_the_cells_beside_it() {
        use crate::block::check;
        use crate::block::propose::{CarryOptions, Stations, carry, catalogue};
        let (v, t, s) = cylinder_sector(std::f64::consts::FRAC_PI_4, false);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        let st = Stations {
            rings: &ss.rings,
            anchors: &ss.anchors,
            sharp_at: &ss.sharp_at,
            pinned: &ss.pinned,
            on_wall: None,
            closed: false,
            axis: ss.axis,
            rounded: &ss.rounded,
        };
        let layout = catalogue(&st, 0.5).unwrap();
        let o = CarryOptions {
            cells_around: 32,
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        check(&b.topology).unwrap();
        let x = &b.topology.vertices;
        // a block's first edge runs along a side that leaves the axis
        let cell = |k: usize| {
            let block = &b.topology.blocks[k];
            (x[block.vertices[1]] - x[block.vertices[0]]).length() / block.cells[0] as f64
        };
        let at_axis = |k: usize| s.radius(x[b.topology.blocks[k].vertices[0]]) < 1e-9;
        let kites: Vec<usize> = (0..3).filter(|&k| at_axis(k)).collect();
        assert_eq!((b.topology.blocks.len(), kites.len()), (3, 1));
        let kite = &b.topology.blocks[kites[0]];
        assert_eq!((kite.cells[0], kite.cells[1]), (3, 3));
        assert!((cell(kites[0]) - 0.125).abs() < 1e-3, "{}", cell(kites[0]));
        for k in (0..3).filter(|&k| !at_axis(k)) {
            let outer = &b.topology.blocks[k];
            assert_eq!((outer.cells[0], outer.cells[1]), (5, 3));
            // the kite's corner in the middle of the turn is further out
            // (right angles at its two others), the side beside it 5 %
            // shorter
            assert!(
                (cell(k) / cell(kites[0]) - 1.0).abs() < 0.06,
                "{} {}",
                cell(k),
                cell(kites[0])
            );
        }
    }

    // Invariant: every corner of a block face on the wall lies on the wall
    // where the stations' wall closure puts it, the corners of the kite at
    // the axis too. Here a quarter of half a ball of radius 2 under a flat
    // head (a dome of depth 2), the closure onto the ball exact. The kite's
    // corners were put on the path of the side that leaves the axis, a
    // polyline of points on the wall, and so on a chord of it: the corner
    // in the middle of the turn lay 5.2e-4 inside the ball (those at the
    // ends of the turn, near points of the path, 2e-8), and 8.7e-4 under
    // the Phong surface of the engine's dome of depth 1, which block.check
    // refused on every dome under a flat head. The kites of the tests above
    // have flat walls along the axis, where a chord is on the wall.
    #[test]
    fn the_corners_of_the_kite_at_the_axis_lie_on_a_curved_wall() {
        use crate::block::check;
        use crate::block::propose::{CarryOptions, Stations, carry, cross_field};
        let (v, t, s) = revolved(&sections::dome_section(2.0), std::f64::consts::FRAC_PI_2);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        // the head (z = 0) is flat: a chord of it is on it
        let on_wall = |_: usize, x: Vec3| {
            if x.z < -1e-9 {
                x * (2.0 / x.length())
            } else {
                x
            }
        };
        let st = Stations {
            rings: &ss.rings,
            anchors: &ss.anchors,
            sharp_at: &ss.sharp_at,
            pinned: &ss.pinned,
            on_wall: None,
            closed: false,
            axis: ss.axis,
            rounded: &ss.rounded,
        }
        .with_wall(&on_wall);
        let layout = cross_field(&st, &cross_field_options()).unwrap();
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        check(&b.topology).unwrap();
        let x = &b.topology.vertices;
        let on_faces: std::collections::BTreeSet<usize> =
            b.wall_faces.iter().flatten().copied().collect();
        for &i in &on_faces {
            let off = (on_wall(0, x[i]) - x[i]).length();
            assert!(
                off < 1e-9,
                "vertex {i} at {:?} is {off:.1e} off the wall",
                x[i]
            );
        }
        // the kite at the bottom of the ball has three corners on it, one
        // in the middle of the turn
        let on_ball: std::collections::BTreeSet<usize> = b
            .topology
            .blocks
            .iter()
            .filter(|k| k.vertices.iter().any(|&i| s.radius(x[i]) < 1e-9))
            .flat_map(|k| k.vertices)
            .filter(|&i| on_faces.contains(&i) && s.radius(x[i]) > 1e-9 && x[i].z < -1e-9)
            .collect();
        assert_eq!(on_ball.len(), 3, "{on_ball:?}");
    }

    /// The meridional section of a chamber with a bowl, from the axis at
    /// the top round to the axis at the bottom (radius, height): a flat
    /// top, a step in at the height -0.5, the bowl's side at the radius 2.5
    /// down to a fillet of radius `round` (none: a sharp corner at
    /// (2.5, -2)), and a cone up to the axis at -1, which meets the fillet
    /// in a crease of 32° (26.6° of the cone and 5.6° of the fillet's last
    /// facet).
    fn bowl(round: f64) -> Vec<(f64, f64)> {
        let mut p = Vec::new();
        let line = |a: (f64, f64), b: (f64, f64), n: usize, p: &mut Vec<(f64, f64)>| {
            for i in 0..n {
                let t = i as f64 / n as f64;
                p.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
            }
        };
        line((0.0, 0.0), (4.0, 0.0), 16, &mut p);
        line((4.0, 0.0), (4.0, -0.5), 2, &mut p);
        line((4.0, -0.5), (2.5, -0.5), 6, &mut p);
        line((2.5, -0.5), (2.5, -2.0 + round), 4, &mut p);
        for i in 0..8 {
            let a = std::f64::consts::FRAC_PI_2 * i as f64 / 8.0;
            p.push((
                2.5 - round + round * a.cos(),
                -2.0 + round - round * a.sin(),
            ));
        }
        line((2.5 - round, -2.0), (0.0, -1.0), 10, &mut p);
        p.push((0.0, -1.0));
        p
    }

    /// The wall of `section` (from the axis round to the axis) carried
    /// through `angle` about +z in 12 facets, the sector between its planes.
    fn revolved(section: &[(f64, f64)], angle: f64) -> (Vec<Vec3>, Vec<[usize; 3]>, Sector) {
        lofted(&vec![section.to_vec(); 13], angle)
    }

    /// The wall through `sections` (each from the axis round to the axis,
    /// all of as many points and with the same ends on the axis), one per
    /// facet line at equal angles from 0 to `angle` about +z, and the
    /// sector between its planes.
    fn lofted(sections: &[Vec<(f64, f64)>], angle: f64) -> (Vec<Vec3>, Vec<[usize; 3]>, Sector) {
        let (v, t) = wall_through(sections, angle);
        let a = PlaneFace {
            normal: Vec3::new(0.0, -1.0, 0.0),
            centroid: Vec3::new(2.0, 0.0, -0.5),
        };
        let b = PlaneFace {
            normal: Vec3::new(-angle.sin(), angle.cos(), 0.0),
            centroid: Vec3::new(2.0 * angle.cos(), 2.0 * angle.sin(), -0.5),
        };
        (v, t, Sector::between(a, b).unwrap())
    }

    /// The wall of [`lofted`] alone: vertices and triangles.
    fn wall_through(sections: &[Vec<(f64, f64)>], angle: f64) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let (n, steps) = (sections[0].len(), sections.len() - 1);
        let mut v = vec![
            Vec3::new(0.0, 0.0, sections[0][0].1),
            Vec3::new(0.0, 0.0, sections[0][n - 1].1),
        ];
        let at = |j: usize, i: usize| match i {
            0 => 0,
            i if i == n - 1 => 1,
            i => 2 + j * (n - 2) + i - 1,
        };
        for (j, section) in sections.iter().enumerate() {
            let a = angle * j as f64 / steps as f64;
            for &(r, z) in &section[1..n - 1] {
                v.push(Vec3::new(r * a.cos(), r * a.sin(), z));
            }
        }
        let mut t = Vec::new();
        for j in 0..steps {
            for i in 0..n - 1 {
                let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
                if i == 0 {
                    t.push([a, b, c]);
                } else if i == n - 2 {
                    t.push([a, b, e]);
                } else {
                    t.extend([[a, b, c], [a, c, e]]);
                }
            }
        }
        (v, t)
    }

    /// Radius and height of a point.
    fn rz(x: Vec3) -> (f64, f64) {
        (x.x.hypot(x.y), x.z)
    }

    // Invariant: a rounded corner of a section (a fillet, the wall turning
    // 90° over a short stretch) is one anchor, in the middle of its turn,
    // at every station; the crease where the fillet meets the cone (32°,
    // a sharp corner by its own turn) lies within the rounding and is no
    // anchor of its own. With the fillet sharp, the anchor is the corner.
    // Without rounded corners the crease was the anchor, and the layout's
    // block corner sat at the end of the fillet, the fillet inside one
    // block (no cross-field layout: the section has no five corners that
    // turn by quarter turns); with the crease kept beside the rounding the
    // anchors come in pairs at every fillet. The engine sees the bowl only
    // whole, through its gate.
    #[test]
    fn a_rounded_corner_of_a_section_is_one_anchor_in_the_middle_of_its_turn() {
        let angle = std::f64::consts::FRAC_PI_4;
        for round in [0.0, 0.2, 0.5] {
            let (v, t, s) = revolved(&bowl(round), angle);
            let ss = stations(&v, &t, &s, 16, 1).unwrap();
            for (k, ring) in ss.rings.iter().enumerate() {
                let at: Vec<(f64, f64)> =
                    ring.corners.iter().map(|&c| rz(ring.points[c])).collect();
                assert_eq!(at.len(), 6, "{round} station {k}: {at:?}");
                let near = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).hypot(a.1 - b.1) < 0.01;
                for (i, corner) in [
                    (0.0, 0.0),
                    (4.0, 0.0),
                    (4.0, -0.5),
                    (2.5, -0.5),
                    (0.0, -1.0),
                ]
                .into_iter()
                .enumerate()
                {
                    let i = if i == 4 { 5 } else { i };
                    assert!(near(at[i], corner), "{round} station {k}: {at:?}");
                }
                let (r, z) = at[4];
                if round == 0.0 {
                    assert!(near(at[4], (2.5, -2.0)), "station {k}: {at:?}");
                } else {
                    // on the fillet, away from both its ends
                    let centre = (2.5 - round, -2.0 + round);
                    let d = (r - centre.0).hypot(z - centre.1);
                    assert!(
                        (d - round).abs() < 0.02 * round,
                        "{round} station {k}: {at:?}"
                    );
                    let turned = (centre.1 - z).atan2(r - centre.0).to_degrees();
                    assert!(
                        turned > 20.0 && turned < 75.0,
                        "{round} station {k}: {turned}"
                    );
                }
            }
        }
    }

    // Invariant: the layout of a rounded section inside a ring along the
    // wall (`cross_field_ring`) is carried round the axis into blocks that
    // pass the check and grid without a fold, with the wall spacing asked
    // on the wall and the same spacing on the inner side of every ring
    // block. The ends of the side on the axis move along the axis by the
    // ring's thickness; a curved edge of the ring that ends there once took
    // the section's centre for that end (the copy is new, no node of the
    // field's layout), and the blocks at the axis came out turned inside
    // out. With even cells on the inner side the lines across the thin ring
    // leaned over by the cells of the wall side and folded under the
    // smoother. The engine's gate sees the ring only by its numbers.
    #[test]
    fn a_rounded_sector_is_carried_inside_a_ring_round_its_axis() {
        use crate::block::cross_field;
        use crate::block::propose::{
            CROSS_FIELD_RING, CarryOptions, Inner, Stations, carry, cross_field_ring, rounded,
        };
        use crate::block::{check, grid};
        use mesh_core::block::{Distribution, EdgeEnd};
        let angle = std::f64::consts::FRAC_PI_4;
        let (v, t, s) = revolved(&bowl(0.5), angle);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        let st = Stations {
            rings: &ss.rings,
            anchors: &ss.anchors,
            sharp_at: &ss.sharp_at,
            pinned: &ss.pinned,
            on_wall: None,
            closed: false,
            axis: ss.axis,
            rounded: &ss.rounded,
        };
        assert!(rounded(&st));
        let layout = cross_field_ring(&st, &cross_field::Options::default()).unwrap();
        assert_eq!(layout.name, CROSS_FIELD_RING);
        // a copy off every wall vertex but the two on the axis, whose
        // copies are on the axis
        let off = layout
            .inner
            .iter()
            .filter(|i| matches!(i, Inner::Off { .. }))
            .count();
        assert_eq!(off + 2, layout.copies.len());
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            first_height: Some(0.01),
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        check(&b.topology).unwrap();
        // the inner side of each ring block off the axis has the law of its
        // wall side, the same way along (an edge not listed is even)
        let law = |a: usize, c: usize| -> Distribution {
            let flip = |d: Distribution| match d {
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
            };
            b.topology
                .edges
                .iter()
                .find_map(|e| {
                    if e.vertices == [a, c] {
                        Some(e.distribution)
                    } else if e.vertices == [c, a] {
                        Some(flip(e.distribution))
                    } else {
                        None
                    }
                })
                .unwrap_or(Distribution::Uniform)
        };
        let copy = |x: usize| layout.copies.iter().find(|p| p.1 == x).map(|p| p.0);
        let w = layout.wall.len();
        let mut mirrored = 0;
        for q in &layout.quads {
            for i in 0..4 {
                let (a, c) = (q[i], q[(i + 1) % 4]);
                // a wall edge whose two copies are off the wall
                let (Some(ca), Some(cc)) = (copy(a), copy(c)) else {
                    continue;
                };
                if a >= w || c >= w || ca < w || cc < w {
                    continue;
                }
                assert_eq!(law(ca, cc), law(a, c), "{a}-{c}");
                if law(a, c) != Distribution::Uniform {
                    mirrored += 1;
                }
            }
        }
        assert!(mirrored >= 4, "{mirrored}");
        let g = grid::build(&b.topology).unwrap();
        assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
        let volume: f64 = g.volumes().iter().sum();
        assert!(volume > 0.0);
    }

    /// The distance of a point from a section given as (radius, height).
    fn off_section(section: &[(f64, f64)], x: Vec3) -> f64 {
        let (r, z) = rz(x);
        section
            .windows(2)
            .map(|w| {
                let (ax, ay) = (w[1].0 - w[0].0, w[1].1 - w[0].1);
                let t = ((r - w[0].0) * ax + (z - w[0].1) * ay) / (ax * ax + ay * ay);
                let t = t.clamp(0.0, 1.0);
                (r - w[0].0 - t * ax).hypot(z - w[0].1 - t * ay)
            })
            .fold(f64::INFINITY, f64::min)
    }

    // Invariant: the ring along the wall is as thick everywhere as at its
    // corners: the inner side of a ring block follows the wall at the
    // ring's depth, round a fillet too, and the corner the block at the
    // axis is split at lies on it. The ring's cells are thin layers, many
    // times wider than thick where the blocks at the axis have few cells;
    // a ring thicker in the middle of a block than at its ends makes them
    // wedges, which a solver reads as skewed (0.98 where the ring's block
    // on the cone meets the axis: its inner side was the chord from the
    // axis to the fillet, 1.8 times the depth off the wall at the kite's
    // corner). A change that draws the inner side straight between its
    // corners breaks it; the test above looks at the laws and the folds,
    // the engine's gate only at the whole grid's numbers.
    #[test]
    fn the_ring_of_a_rounded_sector_is_as_thick_everywhere_as_at_its_corners() {
        use crate::block::cross_field;
        use crate::block::propose::{
            CarryOptions, Inner, Stations, Through, carry, cross_field_ring,
        };
        use mesh_core::block::Curve;
        let section = bowl(0.5);
        let (v, t, s) = revolved(&section, std::f64::consts::FRAC_PI_4);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        let st = Stations {
            rings: &ss.rings,
            anchors: &ss.anchors,
            sharp_at: &ss.sharp_at,
            pinned: &ss.pinned,
            on_wall: None,
            closed: false,
            axis: ss.axis,
            rounded: &ss.rounded,
        };
        let layout = cross_field_ring(&st, &cross_field::Options::default()).unwrap();
        let depth = layout
            .inner
            .iter()
            .find_map(|i| match i {
                Inner::Off { depth, .. } => Some(depth * ss.rings[0].area.abs().sqrt()),
                _ => None,
            })
            .unwrap();
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            first_height: Some(0.01),
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        let x = &b.topology.vertices;
        // in the first cut plane, off the axis and off the wall
        let first = |p: Vec3| p.y.abs() < 1e-9 && p.x > 1e-9;
        let on_ring = |p: Vec3| {
            let d = off_section(&section, p);
            first(p) && d > 0.5 * depth && d < 1.05 * depth
        };
        // the ring's inner sides by the layout (its vertices keep their
        // numbers in the first section); one of them is split with the
        // block at the axis and found by its ends on the ring
        let inner_side = |e: &[usize; 2]| {
            layout.curves.iter().any(|c| {
                matches!(c.through, Through::Off { .. })
                    && (c.vertices == *e || c.vertices == [e[1], e[0]])
            })
        };
        // every vertex near the wall is a corner of the ring: a copy of a
        // wall vertex or the corner of a kite on the ring's inner side
        let mut corners = 0;
        for &p in x.iter().filter(|&&p| first(p)) {
            let d = off_section(&section, p);
            // (not the ring's corner at the lip, where the wall turns
            // away and the ring is cut along the mitre: the copy is the
            // depth off either wall and further from the lip itself)
            let (r, z) = rz(p);
            let at_lip = (r - 2.5).hypot(z + 0.5) < 1.5 * depth;
            if d > 0.1 * depth && d < 2.5 * depth && !at_lip {
                assert!((d / depth - 1.0).abs() < 0.05, "{:?}: {d} {depth}", rz(p));
                corners += 1;
            }
        }
        // the copies but the two on the axis and the one at the lip, and
        // the corner of a kite on each of the ring's two inner sides that
        // leave the axis
        assert_eq!(corners, layout.copies.len() - 3 + 2);
        // and so is every point of a curved inner side
        let mut curved = 0;
        for e in &b.topology.edges {
            let Curve::Spline { through } = &e.curve else {
                continue;
            };
            if !(inner_side(&e.vertices) || e.vertices.iter().all(|&a| on_ring(x[a]))) {
                continue;
            }
            for &p in through {
                let d = off_section(&section, p);
                assert!((d / depth - 1.0).abs() < 0.05, "{:?}: {d} {depth}", rz(p));
            }
            curved += 1;
        }
        // the two inner sides that pass the fillet, one of them in two
        // pieces (split with the block at the axis)
        assert!(curved >= 2, "{curved}");
    }

    // Invariant: where the ring's inner corner is the copy of a sharp
    // corner of the wall that turns away from the section (the lip of the
    // bowl), the two lines that leave the ring there start with the wall
    // spacing, as the ring's inner sides end with it there: the cells
    // round that corner are then alike. With even cells on those lines
    // (as it was) a cell of the plain size lay beside one of the wall
    // spacing, 7.6 times its volume; and with the kite at the axis at half
    // of a side, two wide cells lay beside the side's twenty. No cell of
    // the grid, before any smoothing, is now more than 3.5 times its
    // neighbour by the distances of their centroids from the face between
    // them (3.2; 8.6 before). The engine's test of the ring reads that
    // number and the skewness after its smoother.
    #[test]
    fn the_cells_round_the_ring_s_inner_corners_and_at_the_axis_are_alike() {
        use crate::block::cross_field;
        use crate::block::propose::{CarryOptions, Stations, carry, cross_field_ring};
        use crate::block::{grid, quality3d};
        use mesh_core::block::{Distribution, EdgeEnd};
        let (v, t, s) = revolved(&bowl(0.5), std::f64::consts::FRAC_PI_4);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        let st = Stations {
            rings: &ss.rings,
            anchors: &ss.anchors,
            sharp_at: &ss.sharp_at,
            pinned: &ss.pinned,
            on_wall: None,
            closed: false,
            axis: ss.axis,
            rounded: &ss.rounded,
        };
        let layout = cross_field_ring(&st, &cross_field::Options::default()).unwrap();
        let first = 0.01;
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            first_height: Some(first),
            max_growth: 1.2,
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        let x = &b.topology.vertices;
        // the lip (2.5, -0.5) in the first cut plane and its copy
        let near = |p: Vec3, at: (f64, f64)| {
            p.y.abs() < 1e-9 && (rz(p).0 - at.0).hypot(rz(p).1 - at.1) < 1e-3
        };
        let lip = (0..x.len()).find(|&a| near(x[a], (2.5, -0.5))).unwrap();
        let copy = layout
            .copies
            .iter()
            .find(|c| c.1 == lip)
            .map(|c| c.0)
            .unwrap();
        // the spacing an edge's law sets at the vertex `a`
        let at = |e: &mesh_core::block::EdgeSpec, a: usize| -> Option<f64> {
            let start = e.vertices[0] == a;
            match e.distribution {
                Distribution::Geometric { spacing, at } => {
                    ((at == EdgeEnd::Start) == start).then_some(spacing)
                }
                Distribution::Tanh { first, last } => Some(if start { first } else { last }),
                Distribution::Uniform => None,
            }
        };
        // in the first cut plane: the two inner sides of the ring and the
        // two lines that leave it, not the line to the lip itself
        let leaving: Vec<Option<f64>> = b
            .topology
            .edges
            .iter()
            .filter(|e| e.vertices.contains(&copy) && !e.vertices.contains(&lip))
            .filter(|e| e.vertices.iter().all(|&a| x[a].y.abs() < 1e-9))
            .map(|e| at(e, copy))
            .collect();
        let g = grid::build(&b.topology).unwrap();
        let (q, _) = quality3d::measure(&g);
        assert_eq!(leaving, [Some(first); 4]);
        assert!(q.folded_corners == 0 && q.max_growth < 3.5, "{q:?}");
    }

    /// The section of a chamber with a flat-floored bowl (radius, height):
    /// a flat top, a step in at the height -0.5, the bowl's side at the
    /// radius 2.5 down to a fillet of radius `round` that runs into the
    /// flat floor at the height -2, and the floor in to the axis. The
    /// fillet meets both its walls without a crease.
    fn tub(round: f64) -> Vec<(f64, f64)> {
        let mut p = Vec::new();
        let line = |a: (f64, f64), b: (f64, f64), n: usize, p: &mut Vec<(f64, f64)>| {
            for i in 0..n {
                let t = i as f64 / n as f64;
                p.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
            }
        };
        line((0.0, 0.0), (4.0, 0.0), 16, &mut p);
        line((4.0, 0.0), (4.0, -0.5), 2, &mut p);
        line((4.0, -0.5), (2.5, -0.5), 6, &mut p);
        line((2.5, -0.5), (2.5, -2.0 + round), 4, &mut p);
        for i in 0..18 {
            let a = std::f64::consts::FRAC_PI_2 * i as f64 / 18.0;
            p.push((
                2.5 - round + round * a.cos(),
                -2.0 + round - round * a.sin(),
            ));
        }
        line((2.5 - round, -2.0), (0.0, -2.0), 10, &mut p);
        p.push((0.0, -2.0));
        p
    }

    /// The stations of a sector as the layouts read them.
    fn read(ss: &SectorStations) -> crate::block::propose::Stations<'_> {
        crate::block::propose::Stations {
            rings: &ss.rings,
            anchors: &ss.anchors,
            sharp_at: &ss.sharp_at,
            pinned: &ss.pinned,
            on_wall: None,
            closed: false,
            axis: ss.axis,
            rounded: &ss.rounded,
        }
    }

    // Invariant: the corners of a sector's section are found once, on its
    // first section, and followed round the axis; a section further round
    // that would not show one of them by its own turn keeps it all the
    // same. Here the fillet of a bowl widens from the radius 0.5 at the two
    // planes of the cut to 1.4 half way between them: by the turn within a
    // tenth of its loop the first section has a corner there (90°) and the
    // middle one has none (45°). Every section has the six anchors of the
    // first, the fifth on its own fillet, and the blocks carried through
    // them pass the check. With the corners found section by section the
    // sector was refused ("the section at 11.25° has 5 corners and the
    // first one 6"), and a threshold moved to catch the wide fillet finds
    // the next part with a rounding on its other side. The engine's tests
    // run parts whose sections all have their corners by their own turn.
    #[test]
    fn the_corners_of_the_first_section_are_followed_round_the_axis() {
        use crate::block::propose::{CarryOptions, carry, cross_field};
        use crate::block::{check, grid};
        let angle = std::f64::consts::FRAC_PI_4;
        let round = |j: usize| 0.5 + 0.9 * (std::f64::consts::PI * j as f64 / 12.0).sin();
        let sections: Vec<Vec<(f64, f64)>> = (0..=12).map(|j| tub(round(j))).collect();
        let (v, t, s) = lofted(&sections, angle);
        // the middle section alone has no corner at its fillet
        let (mv, mt, ms) = revolved(&tub(1.4), angle);
        let alone = stations(&mv, &mt, &ms, 16, 1).unwrap();
        assert!(alone.anchors.iter().all(|a| a.len() == 5));
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        assert!(ss.rounded.is_empty(), "{:?}", ss.rounded);
        let near = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).hypot(a.1 - b.1) < 0.01;
        for (k, ring) in ss.rings.iter().enumerate() {
            let at: Vec<(f64, f64)> = ring.corners.iter().map(|&c| rz(ring.points[c])).collect();
            assert_eq!(at.len(), 6, "station {k}: {at:?}");
            for (i, corner) in [
                (0, (0.0, 0.0)),
                (1, (4.0, 0.0)),
                (2, (4.0, -0.5)),
                (3, (2.5, -0.5)),
                (5, (0.0, -2.0)),
            ] {
                assert!(near(at[i], corner), "station {k}: {at:?}");
            }
            // on the fillet: off the bowl's side and off its floor, and
            // near the middle of its turn
            let (r, z) = at[4];
            assert!(r < 2.48 && z > -1.98, "station {k}: {at:?}");
            assert!((2.5 - r - (z + 2.0)).abs() < 0.1, "station {k}: {at:?}");
        }
        let st = read(&ss);
        let layout = cross_field(&st, &cross_field_options()).unwrap();
        assert_eq!(layout.quads.len(), 3);
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
    }

    fn cross_field_options() -> crate::block::cross_field::Options {
        crate::block::cross_field::Options::default()
    }

    /// The wall of a ring about +z through the closed loops `sections`
    /// (radius and height, all of as many points), one per facet line at
    /// equal angles from 0 to `angle`, and the sector between its planes.
    /// The vertices of facet line j are numbered from its section's point
    /// j * `shift` on, as a mesher numbers them that knows nothing of the
    /// sections.
    fn ring_wall(
        sections: &[Vec<(f64, f64)>],
        angle: f64,
        shift: usize,
    ) -> (Vec<Vec3>, Vec<[usize; 3]>, Sector) {
        let (n, facets) = (sections[0].len(), sections.len() - 1);
        let mut v = vec![Vec3::ZERO; (facets + 1) * n];
        let at = |j: usize, i: usize| j * n + (i + n - (j * shift) % n) % n;
        for (j, section) in sections.iter().enumerate() {
            let a = angle * j as f64 / facets as f64;
            for (i, &(r, z)) in section.iter().enumerate() {
                v[at(j, i)] = Vec3::new(r * a.cos(), r * a.sin(), z);
            }
        }
        let mut t = Vec::new();
        for j in 0..facets {
            for i in 0..n {
                let (a, b, c, e) = (
                    at(j, i),
                    at(j, (i + 1) % n),
                    at(j + 1, (i + 1) % n),
                    at(j + 1, i),
                );
                t.extend([[a, b, c], [a, c, e]]);
            }
        }
        let a = PlaneFace {
            normal: Vec3::new(0.0, -1.0, 0.0),
            centroid: Vec3::new(2.0, 0.0, 0.0),
        };
        let b = PlaneFace {
            normal: Vec3::new(-angle.sin(), angle.cos(), 0.0),
            centroid: Vec3::new(2.0 * angle.cos(), 2.0 * angle.sin(), 0.0),
        };
        (v, t, Sector::between(a, b).unwrap())
    }

    /// A square of side 1 about (2, 0) in (radius, height), three pieces
    /// to a side, from its corner (1.5, -0.5) on; with `round` its corner
    /// (2.5, 0.5) is a fillet of that radius in 12 pieces (18 points more).
    fn square_off_the_axis(round: f64) -> Vec<(f64, f64)> {
        let corners = [(1.5, -0.5), (2.5, -0.5), (2.5, 0.5), (1.5, 0.5)];
        let mut p = Vec::new();
        for k in 0..4 {
            let (mut a, mut b) = (corners[k], corners[(k + 1) % 4]);
            // the sides that meet in the fillet end where it starts
            if k == 1 {
                b.1 -= round;
            }
            if k == 2 {
                a.0 -= round;
            }
            for i in 0..3 {
                let t = i as f64 / 3.0;
                p.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
            }
            if k == 1 && round > 0.0 {
                for i in 0..12 {
                    let turn = std::f64::consts::FRAC_PI_2 * i as f64 / 12.0;
                    p.push((
                        2.5 - round + round * turn.cos(),
                        0.5 - round + round * turn.sin(),
                    ));
                }
            }
        }
        p
    }

    // Invariant: a section that does not reach the axis is a closed loop,
    // and its corners are those of the first section in their order round
    // the loop, wherever the loop starts. A slice starts a closed loop at
    // the crossing of the facet edge with the lowest vertex numbers, so the
    // start is a matter of how the file numbers its vertices, and of
    // rounding when a station falls on a facet line (three of the 17
    // stations here). A quarter of a ring with a square section, its facet
    // lines numbered alike and from the section's points 0, 5, 10, 3, ...:
    // every station has the four corners of the square in the order of the
    // first, and the one block carried round the axis passes the check and
    // fills the ring. The third case has a fillet at one corner that widens
    // from 0.15 at the planes of the cut to 0.45 half way: the first
    // section shows it as a corner by its turn, the middle ones do not, and
    // it is the point of their loop nearest to where the first section has
    // it, between its neighbours round the loop, on the fillet's diagonal.
    // Corners asked to rise by their place in the loop from its first
    // point (as for a section that starts on the axis) refuse the ring
    // ("does not have the corners of the first one in their order"), and
    // so does a search between neighbours that does not go round the
    // loop's start. The other sectors of these tests reach the axis, where
    // every loop starts.
    #[test]
    fn a_section_off_the_axis_keeps_its_corners_wherever_its_loop_starts() {
        use crate::block::propose::{CarryOptions, carry, catalogue};
        use crate::block::{check, grid};
        let angle = std::f64::consts::FRAC_PI_2;
        let near = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).hypot(a.1 - b.1) < 0.01;
        let square = vec![square_off_the_axis(0.0); 13];
        let widening: Vec<Vec<(f64, f64)>> = (0..=12)
            .map(|j| {
                let round = 0.15 + 0.3 * (std::f64::consts::PI * j as f64 / 12.0).sin();
                square_off_the_axis(round)
            })
            .collect();
        for (name, sections, shift) in [
            ("square", &square, 0),
            ("square numbered from anywhere", &square, 5),
            ("a fillet that widens", &widening, 5),
        ] {
            let (v, t, s) = ring_wall(sections, angle, shift);
            let ss = stations(&v, &t, &s, 16, 1).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(ss.axis, None);
            assert!(ss.sharp_at.iter().all(|&sharp| sharp));
            for (k, ring) in ss.rings.iter().enumerate() {
                let at: Vec<(f64, f64)> =
                    ring.corners.iter().map(|&c| rz(ring.points[c])).collect();
                assert_eq!(at.len(), 4, "{name}, station {k}: {at:?}");
                // the sharp corners, in the order of the first section
                // (the loop runs from the axis' direction outwards)
                let sharp = [(1.5, -0.5), (1.5, 0.5), (2.5, -0.5)];
                let mut found = [false; 3];
                for (i, &corner) in sharp.iter().enumerate() {
                    found[i] = at.iter().any(|&x| near(x, corner));
                }
                assert!(found.iter().all(|&f| f), "{name}, station {k}: {at:?}");
                let first: Vec<(f64, f64)> = ss.rings[0]
                    .corners
                    .iter()
                    .map(|&c| rz(ss.rings[0].points[c]))
                    .collect();
                for i in 0..4 {
                    if sharp.iter().any(|&corner| near(first[i], corner)) {
                        assert!(near(at[i], first[i]), "{name}, station {k}: {at:?}");
                    } else {
                        // the fourth corner: the square's, or on the
                        // diagonal of its fillet
                        let (r, z) = at[i];
                        assert!(r > 2.3 && z > 0.3, "{name}, station {k}: {at:?}");
                        assert!((r - 2.0 - z).abs() < 0.03, "{name}, station {k}: {at:?}");
                    }
                }
            }
            let st = read(&ss);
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
            check(&b.topology).unwrap();
            let g = grid::build(&b.topology).unwrap();
            assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
            if sections[0].len() == 12 {
                // a quarter of the ring: angle / 2 * (2.5^2 - 1.5^2) * 1
                let volume: f64 = g.volumes().iter().sum();
                let exact = 2.0 * angle;
                assert!((volume - exact).abs() < 0.02 * exact, "{volume} {exact}");
            }
        }
    }

    // Invariant: a rounding of a section is a corner of its layout whether
    // or not a sharp corner lies beside it and however wide it is. The
    // re-entrant bowl has a sharp rim with a small rounding right after it
    // (50°), a re-entrant rounded lip (95°) and a wide torus (130° over a
    // sixth of the loop): the rim stays a corner beside its rounding, the
    // rounding and the lip are corners by their turn, and the torus, too
    // wide for the turn within a tenth of the loop, is the corner the
    // cross field asks for (its singular point lies at the wall there).
    // Six anchors at the same places of every section and three blocks in
    // the section; carried round the axis they grid without a fold, and
    // inside a ring along the wall they pass the check (the ring's grid is
    // free of folds after the engine's smoother, which its test runs).
    // Before, the rim stood for its rounding too and the torus was no
    // corner (four anchors), and the layout through the singular points
    // the cross field left beside the wall had slivers that folded: not
    // blocked. The engine's test runs the part whole, through its gate and
    // smoother.
    #[test]
    fn a_rounding_is_a_corner_beside_a_crease_and_when_it_is_wide() {
        use crate::block::propose::{CarryOptions, carry, cross_field, cross_field_ring};
        use crate::block::{check, grid};
        let section = super::sections::reentrant_bowl_section();
        let (v, t, s) = revolved(&section, std::f64::consts::FRAC_PI_4);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        // the torus alone is a corner by the field, a convex one
        assert_eq!(ss.rounded, [(4, 1)]);
        let first: Vec<(f64, f64)> = ss.rings[0]
            .corners
            .iter()
            .map(|&c| rz(ss.rings[0].points[c]))
            .collect();
        assert_eq!(first.len(), 6, "{first:?}");
        let near = |a: (f64, f64), b: (f64, f64), tol: f64| (a.0 - b.0).hypot(a.1 - b.1) < tol;
        // the ends on the axis and the rim itself
        assert!(near(first[0], (0.0, 0.0), 1e-3), "{first:?}");
        assert!(near(first[1], (4.0, 0.0), 1e-3), "{first:?}");
        assert!(first[5].0 < 1e-3, "{first:?}");
        // the rounding 0.3 below the rim, the lip 1.3 further in, the
        // torus below the lip where the bowl is widest
        assert!(near(first[2], (3.9, -0.3), 0.1), "{first:?}");
        assert!(near(first[3], (2.5, -1.05), 0.1), "{first:?}");
        assert!(
            first[4].0 > first[3].0 && first[4].1 < first[3].1 - 1.0,
            "{first:?}"
        );
        for (k, ring) in ss.rings.iter().enumerate() {
            let at: Vec<(f64, f64)> = ring.corners.iter().map(|&c| rz(ring.points[c])).collect();
            assert_eq!(at.len(), 6, "station {k}: {at:?}");
            // at the same place, to a facet of the smallest rounding (0.022)
            for i in 0..6 {
                assert!(near(at[i], first[i], 0.03), "station {k}: {at:?} {first:?}");
            }
        }
        let st = read(&ss);
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            ..CarryOptions::default()
        };
        let plain = cross_field(&st, &cross_field_options()).unwrap();
        assert_eq!(plain.quads.len(), 3);
        let b = carry(&st, &plain, &o).unwrap();
        assert_eq!(b.topology.blocks.len(), 8);
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
        // inside a ring along the wall: three more blocks per wall side
        // off the axis and two at it
        let ring = cross_field_ring(&st, &cross_field_options()).unwrap();
        assert_eq!(ring.quads.len(), 9);
        let o = CarryOptions {
            first_height: Some(0.03),
            max_growth: 1.3,
            ..o
        };
        let b = carry(&st, &ring, &o).unwrap();
        assert_eq!(b.topology.blocks.len(), 22);
        check(&b.topology).unwrap();
    }

    // Invariant: a rounding that turns by more than a corner does (the
    // half-round rim of a thin disc: half a turn) gets as many corners as
    // the cross field asks for, where its singular points lie at the wall:
    // two on the half round, one on either side of its tip, and the section
    // between them and the axis is one block. Before, the half round was
    // one corner, a quarter turn where the section turns by two (three
    // anchors), and the section had no layout: the disc was not blocked.
    // The engine sees the disc whole, by its verdict.
    #[test]
    fn a_half_round_rim_gets_the_two_corners_its_cross_field_asks_for() {
        use crate::block::propose::{CarryOptions, carry, cross_field};
        use crate::block::{check, grid};
        let section = super::sections::half_round_rim_section();
        let (v, t, s) = revolved(&section, std::f64::consts::FRAC_PI_4);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        assert_eq!(ss.rounded, [(1, 1), (2, 1)]);
        for (k, ring) in ss.rings.iter().enumerate() {
            let at: Vec<(f64, f64)> = ring.corners.iter().map(|&c| rz(ring.points[c])).collect();
            assert_eq!(at.len(), 4, "station {k}: {at:?}");
            // both on the half round (radius 0.1 about (3, -0.1)), above
            // and below its tip
            for (i, above) in [(1, true), (2, false)] {
                let (r, z) = at[i];
                let d = (r - 3.0).hypot(z + 0.1);
                assert!((d - 0.1).abs() < 2e-3 && r > 3.0, "station {k}: {at:?}");
                assert_eq!(z > -0.1, above, "station {k}: {at:?}");
            }
        }
        let st = read(&ss);
        let layout = cross_field(&st, &cross_field_options()).unwrap();
        assert_eq!(layout.quads.len(), 1);
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
    }

    /// The blocks of the re-entrant bowl inside the ring along its wall,
    /// with a wall spacing.
    fn reentrant_ring(first: f64, growth: f64) -> crate::block::propose::SweptBlocks {
        use crate::block::propose::{CarryOptions, carry, cross_field_ring};
        let section = super::sections::reentrant_bowl_section();
        let (v, t, s) = revolved(&section, std::f64::consts::FRAC_PI_4);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        let st = read(&ss);
        let ring = cross_field_ring(&st, &cross_field_options()).unwrap();
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            first_height: Some(first),
            max_growth: growth,
            ..CarryOptions::default()
        };
        carry(&st, &ring, &o).unwrap()
    }

    /// The cells along the block edge between two vertices.
    fn cells_between(t: &mesh_core::block::BlockTopology, a: usize, c: usize) -> usize {
        // the four edges of a block along each of its axes, by vertex slot
        const ALONG: [[(usize, usize); 4]; 3] = [
            [(0, 1), (3, 2), (4, 5), (7, 6)],
            [(1, 2), (0, 3), (5, 6), (4, 7)],
            [(0, 4), (1, 5), (2, 6), (3, 7)],
        ];
        t.blocks
            .iter()
            .find_map(|b| {
                (0..3).find_map(|axis| {
                    ALONG[axis]
                        .iter()
                        .any(|&(p, q)| {
                            let e = (b.vertices[p], b.vertices[q]);
                            e == (a, c) || e == (c, a)
                        })
                        .then_some(b.cells[axis])
                })
            })
            .unwrap()
    }

    /// The cell length the law of an edge asks for at its vertex `a`.
    fn asked_at(e: &mesh_core::block::EdgeSpec, a: usize) -> Option<f64> {
        use mesh_core::block::{Distribution, EdgeEnd};
        let start = e.vertices[0] == a;
        match e.distribution {
            Distribution::Geometric { spacing, at } => {
                ((at == EdgeEnd::Start) == start).then_some(spacing)
            }
            Distribution::Tanh { first, last } => Some(if start { first } else { last }),
            Distribution::Uniform => None,
        }
    }

    // Invariant: across a ring that is thinner than two cells of the wall
    // spacing grown as allowed, the first cell at the wall is still the
    // one asked for (to a tenth), on every edge across the ring. The edge
    // across the ring at a sharp corner stands on a mitre and is longer
    // than the ring is thick (0.15 at the rim of this bowl, the ring 0.09
    // thick): counted on its own length it takes three cells of 0.05, and
    // the lines normal to the wall, which share its count, have room for
    // 0.03 each, 40 % less than asked (or, without the limit below, start
    // with 0.05 and shrink to 0.01 beside core cells of 0.2). A change
    // that counts the mitre's cells on its own length breaks it. The
    // engine's test of this bowl reads the largest cell at the wall, not
    // the smallest.
    #[test]
    fn the_first_cell_across_a_thin_ring_is_the_one_asked_for() {
        let first = 0.05;
        let b = reentrant_ring(first, 1.3);
        let copy_of = |a: usize| b.layout.copies.iter().find(|c| c.0 == a).map(|c| c.1);
        let mut across = 0;
        for e in &b.topology.edges {
            let [a, c] = e.vertices;
            let wall = if copy_of(a) == Some(c) {
                c
            } else if copy_of(c) == Some(a) {
                a
            } else {
                continue;
            };
            assert_eq!(cells_between(&b.topology, a, c), 2, "{a}-{c}");
            let asked = asked_at(e, wall).unwrap();
            assert!(
                asked > 0.9 * first && asked < first + 1e-12,
                "{a}-{c}: {asked}"
            );
            across += 1;
        }
        // at the six corners of the first section and half way along the head
        assert_eq!(across, 7);
    }

    // Invariant: a line that leaves the ring into the section, where the
    // wall has no corner, starts with the ring's last cell: the cells grow
    // on from the ring into the core. Here: the two lines on the axis from
    // the ring's ends there, and the line from the ring under the head to
    // the copy of the lip, which ends with the wall spacing (the copy of a
    // corner that turns away from the section). With even cells on those
    // lines (as it was) a core cell of the plain size lies beside the
    // ring's last one: 12 times its size with a wall spacing of 0.01 on
    // this bowl, 6 times with this rule. A change that leaves those ends
    // without a spacing breaks it. No engine test runs the fine spacing,
    // whose gate takes 90 s.
    #[test]
    fn a_line_that_leaves_the_ring_starts_with_the_ring_s_last_cell() {
        let first = 0.05;
        let b = reentrant_ring(first, 1.3);
        let (x, edges) = (&b.topology.vertices, &b.topology.edges);
        let copies = &b.layout.copies;
        let copy_of = |a: usize| copies.iter().find(|c| c.0 == a).map(|c| c.1);
        let copy = |w: usize| copies.iter().find(|c| c.1 == w).map(|c| c.0).unwrap();
        let edge = |a: usize, c: usize| {
            edges
                .iter()
                .find(|e| e.vertices == [a, c] || e.vertices == [c, a])
                .unwrap()
        };
        // the wall vertex half way along the head and the lip
        let w = b.layout.wall.len();
        let head = (0..w)
            .find(|&v| b.layout.wall[v].fract() > 1e-9 && rz(x[v]).0 > 1e-6)
            .unwrap();
        let lip = (0..w)
            .find(|&v| (rz(x[v]).0 - 2.52).hypot(rz(x[v]).1 + 1.05) < 0.1)
            .unwrap();
        // the ring's last cell, on the edge across it at the head: the
        // second of two
        let e = edge(head, copy(head));
        assert_eq!(cells_between(&b.topology, head, copy(head)), 2);
        let thickness = (x[head] - x[copy(head)]).length();
        let last = thickness - asked_at(e, head).unwrap();
        let alike =
            |asked: Option<f64>, size: f64| asked.is_some_and(|s| (s / size - 1.0).abs() < 1e-3);
        let e = edge(copy(head), copy(lip));
        assert!(alike(asked_at(e, copy(head)), last), "{e:?} {last}");
        assert!(alike(asked_at(e, copy(lip)), first), "{e:?}");
        // on the axis, in the first section
        let nv = w + b.layout.inner.len();
        let mut on_axis = 0;
        for e in edges {
            let [a, c] = e.vertices;
            if a >= nv || c >= nv || rz(x[a]).0 > 1e-9 || rz(x[c]).0 > 1e-9 {
                continue;
            }
            if copy_of(a) == Some(c) || copy_of(c) == Some(a) {
                continue;
            }
            for v in [a, c] {
                if copy_of(v).is_some() {
                    assert!(alike(asked_at(e, v), last), "{e:?} {last}");
                    on_axis += 1;
                }
            }
        }
        assert_eq!(on_axis, 2);
    }

    // Invariant: no edge asks for an end cell longer than its even cell.
    // An edge shares its count with the edges opposite it in its blocks,
    // so a short one has more cells than its own length asks for: the wall
    // between the rim and the rounding below it (0.3 long) has the twelve
    // cells of the line across the bowl. With the wall spacing 0.05 at
    // both its ends the cells between them were smaller than those at the
    // ends, the wall spacing turned round, and the start grid of the
    // smoother folded (a proposal of 16 s; 4 s now). A change that hands an
    // edge its asked spacing whatever its count breaks it. The grid tests
    // look at folds and sizes of whole grids, not at the law of an edge.
    #[test]
    fn no_edge_asks_for_an_end_cell_longer_than_its_even_cell() {
        use mesh_core::block::Curve;
        let b = reentrant_ring(0.05, 1.3);
        let x = &b.topology.vertices;
        let mut with_a_law = 0;
        for e in &b.topology.edges {
            let [a, c] = e.vertices;
            // along its curve, through the points that define it
            let mut path = vec![x[a]];
            match &e.curve {
                Curve::Line => {}
                Curve::Arc { through } => path.push(*through),
                Curve::Spline { through } => path.extend(through.iter().copied()),
            }
            path.push(x[c]);
            let length: f64 = path.windows(2).map(|w| (w[1] - w[0]).length()).sum();
            let even = length / cells_between(&b.topology, a, c) as f64;
            for v in [a, c] {
                if let Some(asked) = asked_at(e, v) {
                    assert!(asked < 1.02 * even, "{e:?}: {asked} {even}");
                    with_a_law += 1;
                }
            }
        }
        assert!(with_a_law > 40, "{with_a_law}");
    }

    /// The wall of a half model: `sections` carried through half a turn
    /// about +z from the plane y = 0, and its cut face in that plane as
    /// triangles through the points of the first and the last section.
    #[allow(clippy::type_complexity)]
    fn half_wall(sections: &[Vec<(f64, f64)>]) -> (Vec<Vec3>, Vec<[usize; 3]>, Vec<[usize; 3]>) {
        let (v, t) = wall_through(sections, std::f64::consts::PI);
        let (n, steps) = (sections[0].len(), sections.len() - 1);
        // a fan about the top end of the axis (vertex 0) down to its
        // bottom end (vertex 1)
        let at = |j: usize, i: usize| {
            if i == n - 1 {
                1
            } else {
                2 + j * (n - 2) + i - 1
            }
        };
        let cut = [0, steps]
            .iter()
            .flat_map(|&j| (1..n - 1).map(move |i| [0, at(j, i), at(j, i + 1)]))
            .collect();
        (v, t, cut)
    }

    /// The plane y = 0 as a cut face, its centroid off the axis.
    fn cut_face() -> PlaneFace {
        PlaneFace {
            normal: Vec3::new(0.0, -1.0, 0.0),
            centroid: Vec3::new(0.37, 0.0, -0.81),
        }
    }

    /// A bowl ([`bowl`]) whose wall comes in by `wave (1 + cos 8a) / 2` at
    /// the angle a: eight bumps round the whole bowl.
    fn bumpy(wave: f64) -> Vec<Vec<(f64, f64)>> {
        (0..=48)
            .map(|j| {
                let a = std::f64::consts::PI * j as f64 / 48.0;
                let mut s = bowl(0.5);
                for p in s.iter_mut().filter(|p| p.1 < -0.6 && p.0 > 1.0) {
                    p.0 -= wave * (1.0 + (8.0 * a).cos()) / 2.0;
                }
                s
            })
            .collect()
    }

    // Invariant (BS-24): the axis of a half model is found from its wall
    // alone, as the line in the cut plane that the wall's normals meet, to
    // rounding and wherever the part lies: here two bowls turned and
    // moved so that neither the axis nor the plane follows the frame, the
    // face's centroid off the axis. The sector of half a turn about it
    // starts and ends in the cut plane on either side of the axis, runs
    // through the part, and the stations of a sector between two planes
    // are cut from it as they are. A fit that reads each facet at its
    // centroid alone finds the axis 7e-5 off (the two triangles of a quad
    // lie on either side of its middle and are not alike on a cone); a
    // start on the other side of the axis turns the sector out of the
    // part, where no station meets the wall; a corner on the axis read as
    // leaning takes the facets at the axis out of the share. The other
    // sector tests give the axis as the line of two planes.
    #[test]
    fn the_axis_of_a_half_model_is_the_line_its_wall_s_normals_meet() {
        // a turn by 0.7 about (1, 2, 3) and a shift
        let k = unit(Vec3::new(1.0, 2.0, 3.0));
        let turn = |x: Vec3| {
            let (sin, cos) = 0.7f64.sin_cos();
            x * cos + k.cross(x) * sin + k * (k.dot(x) * (1.0 - cos))
        };
        let shift = Vec3::new(3.0, -2.0, 5.0);
        for round in [0.0, 0.5] {
            let (v, t, cut) = half_wall(&vec![bowl(round); 49]);
            let v: Vec<Vec3> = v.iter().map(|&x| turn(x) + shift).collect();
            let face = PlaneFace {
                normal: turn(cut_face().normal),
                centroid: turn(cut_face().centroid) + shift,
            };
            let (sector, fit) = half_model(&v, &t, &cut, face).expect("a half model");
            let z = turn(Vec3::new(0.0, 0.0, 1.0));
            assert!(fit.axis.cross(z).length() < 1e-9, "{:?}", fit.axis);
            assert!(
                (fit.origin - shift).cross(z).length() < 1e-9,
                "{:?}",
                fit.origin
            );
            // the point of the axis nearest the face's centroid
            assert!((fit.origin - face.centroid).dot(z).abs() < 1e-9);
            assert!(
                fit.revolved > 1.0 - 1e-12 && fit.turned > 1.0 - 1e-12,
                "{fit:?}"
            );
            assert_eq!(sector.angle, std::f64::consts::PI);
            for a in [0.0, std::f64::consts::PI] {
                assert!(sector.out(a).dot(face.normal).abs() < 1e-9);
            }
            assert!(sector.out(std::f64::consts::FRAC_PI_2).dot(face.normal) < -1.0 + 1e-9);
            let ss = stations(&v, &t, &sector, 32, 2).expect("stations");
            assert_eq!(ss.rings.len(), 33);
            let side = |r: &Ring| (r.centroid - sector.origin).dot(sector.start);
            assert!(side(&ss.rings[0]) > 1.0 && side(&ss.rings[32]) < -1.0);
            assert!(ss.axis.is_some());
        }
    }

    // Invariant (BS-24): the axis of a whole part of revolution is the
    // line its walls' normals meet, wherever it lies and however it points,
    // and only that line: walls of revolution turned by 0.7 rad about
    // (1, 2, 3) and moved by (3, -2, 5) give it to rounding, also three
    // quarters of a wall, whose centroid is off the axis, and an open tube,
    // whose normals keep to a plane; a ball, which turns about every line
    // through its centre, gives none; bumps round the bowl leave the line
    // and lower the share that turns about it, and past half of the wall
    // the part is no whole part. A fit that took the line through the
    // wall's centroid (no moment), took the direction from the normals
    // alone, divided by a pitch no residual sees or let a ball through
    // breaks it. The half-model
    // tests fit a line in a given plane; the engine tests read a part whose
    // axis is the z axis.
    #[test]
    fn the_axis_of_a_whole_part_is_the_line_its_walls_turn_about() {
        let k = unit(Vec3::new(1.0, 2.0, 3.0));
        let turn = |x: Vec3| {
            let (sin, cos) = 0.7f64.sin_cos();
            x * cos + k.cross(x) * sin + k * (k.dot(x) * (1.0 - cos))
        };
        let shift = Vec3::new(3.0, -2.0, 5.0);
        let z = turn(Vec3::new(0.0, 0.0, 1.0));
        let tau = std::f64::consts::TAU;
        let moved = |(v, t): (Vec<Vec3>, Vec<[usize; 3]>)| {
            (v.iter().map(|&x| turn(x) + shift).collect::<Vec<_>>(), t)
        };
        let ball: Vec<(f64, f64)> = (0..=24)
            .map(|i| {
                let a = std::f64::consts::PI * i as f64 / 24.0;
                (2.0 * a.sin(), 2.0 * a.cos())
            })
            .collect();
        for (name, (v, t)) in [
            ("bowl", moved(whole_wall(&bowl(0.0), 96))),
            ("round bowl", moved(whole_wall(&bowl(0.5), 96))),
            ("dome", moved(whole_wall(&sections::dome_section(1.0), 96))),
            (
                "ball under a head",
                moved(whole_wall(&sections::dome_section(2.0), 96)),
            ),
        ] {
            let fit = axis_of_revolution(&v, &t).expect(name);
            assert!(fit.axis.cross(z).length() < 1e-12, "{name}: {fit:?}");
            assert!(
                (fit.origin - shift).cross(z).length() < 1e-12,
                "{name}: {fit:?}"
            );
            assert!(
                fit.revolved > 1.0 - 1e-12 && fit.turned > 1.0 - 1e-12,
                "{name}: {fit:?}"
            );
        }
        // three quarters of a turn: the centroid lies 0.82 off the axis; the
        // normal through a flat facet misses the axis by a little, which a
        // whole turn evens out and three quarters do not, to the square of
        // the facets' size (5e-6 with 96 facets a turn, 3e-7 with 288)
        let (v, t) = moved(wall_through(&vec![bowl(0.0); 73], 0.75 * tau));
        let fit = axis_of_revolution(&v, &t).expect("three quarters");
        assert!(fit.axis.cross(z).length() < 1e-5, "{fit:?}");
        assert!((fit.origin - shift).cross(z).length() < 1e-5, "{fit:?}");
        // an open tube: its normals keep to a plane, and the moment along
        // the axis (a pitch) is left at nil
        let mut tube: (Vec<Vec3>, Vec<[usize; 3]>) = (Vec::new(), Vec::new());
        for z in [0.0, -1.0, -2.0] {
            for j in 0..32 {
                let a = tau * j as f64 / 32.0;
                tube.0.push(Vec3::new(a.cos(), a.sin(), z));
            }
        }
        for row in 0..2 {
            for j in 0..32 {
                let at = |r: usize, j: usize| r * 32 + j % 32;
                let (a, b) = (at(row, j), at(row, j + 1));
                let (c, e) = (at(row + 1, j + 1), at(row + 1, j));
                tube.1.extend([[a, e, c], [a, c, b]]);
            }
        }
        // along a coordinate axis C has an exact nil there
        let fit = axis_of_revolution(&tube.0, &tube.1).expect("an open tube along z");
        assert!(
            fit.axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12,
            "{fit:?}"
        );
        assert!(fit.origin.x.hypot(fit.origin.y) < 1e-12, "{fit:?}");
        let (v, t) = moved(tube);
        let fit = axis_of_revolution(&v, &t).expect("an open tube");
        assert!(fit.axis.cross(z).length() < 1e-12, "{fit:?}");
        assert!((fit.origin - shift).cross(z).length() < 1e-12, "{fit:?}");
        let (v, t) = moved(whole_wall(&ball, 48));
        assert_eq!(axis_of_revolution(&v, &t), None, "a ball");
        assert!(matches!(whole_part(&v, &t), Err(NoHalf::NoAxis)));
        // eight bumps round the bowl: a little, and more than half the wall
        let (v, t) = moved(bumpy_whole(0.06));
        let (sector, fit) = whole_part(&v, &t).expect("small bumps");
        assert!(sector.is_whole());
        assert!(fit.turned > HALF_TURNED && fit.turned < 0.8, "{fit:?}");
        assert!(fit.axis.cross(z).length() < 1e-12, "{fit:?}");
        let (v, t) = moved(bumpy_whole(0.3));
        match whole_part(&v, &t) {
            Err(NoHalf::Turned(fit)) => {
                assert!(fit.turned < HALF_TURNED, "{fit:?}");
                assert!(fit.axis.cross(z).length() < 1e-12, "{fit:?}");
            }
            other => panic!("large bumps: {other:?}"),
        }
    }

    // Invariant (BS-24): the stations of a whole turn end on the first
    // one, the same loop with the same anchors, as a sweep that closes on
    // itself takes them (`Stations::closed`): the sweep's last blocks end
    // on the vertices of its first. A last station sliced once more lies
    // in the same plane, but its loop and anchors come out of rounding
    // (sin 2π is not 0) and need not be the first's; the engine tests
    // block whole parts and do not look at the stations.
    #[test]
    fn the_stations_of_a_whole_turn_end_on_the_first() {
        let (v, t) = whole_wall(&bowl(0.0), 96);
        let sector = Sector::whole(Vec3::ZERO, Vec3::new(0.0, 0.0, 1.0));
        let ss = stations(&v, &t, &sector, 64, 4).unwrap();
        assert_eq!(ss.rings.len(), 65);
        let (first, last) = (&ss.rings[0], &ss.rings[64]);
        assert_eq!(first.points, last.points);
        assert_eq!(first.normal, last.normal);
        assert_eq!(ss.anchors[0], ss.anchors[64]);
        assert_eq!(ss.angles[64], std::f64::consts::TAU);
    }

    /// The wall of `section` (from the axis round to the axis) carried
    /// round a whole turn about +z in `steps` facets, one vertex for each
    /// point of a section and each axis point once.
    fn whole_wall(section: &[(f64, f64)], steps: usize) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let n = section.len();
        let mut v = vec![
            Vec3::new(0.0, 0.0, section[0].1),
            Vec3::new(0.0, 0.0, section[n - 1].1),
        ];
        let at = |j: usize, i: usize| match i {
            0 => 0,
            i if i == n - 1 => 1,
            i => 2 + (j % steps) * (n - 2) + i - 1,
        };
        for j in 0..steps {
            let a = std::f64::consts::TAU * j as f64 / steps as f64;
            for &(r, z) in &section[1..n - 1] {
                v.push(Vec3::new(r * a.cos(), r * a.sin(), z));
            }
        }
        let mut t = Vec::new();
        for j in 0..steps {
            for i in 0..n - 1 {
                let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
                if i == 0 {
                    t.push([a, b, c]);
                } else if i == n - 2 {
                    t.push([a, b, e]);
                } else {
                    t.extend([[a, b, c], [a, c, e]]);
                }
            }
        }
        (v, t)
    }

    /// The whole wall of the round bowl with eight bumps of `wave` on the
    /// bowl's wall, 96 facets round.
    fn bumpy_whole(wave: f64) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let sections: Vec<Vec<(f64, f64)>> = (0..=96)
            .map(|j| {
                let a = std::f64::consts::TAU * j as f64 / 96.0;
                let mut s = bowl(0.5);
                for p in s.iter_mut().filter(|p| p.1 < -0.6 && p.0 > 1.0) {
                    p.0 -= wave * (1.0 + (8.0 * a).cos()) / 2.0;
                }
                s
            })
            .collect();
        wall_through(&sections, std::f64::consts::TAU)
    }

    // Invariant (BS-24): a part with one cut plane is a half model only
    // when its walls turn about a line in that plane, at least half of
    // those that can tell, and the cut face lies on both sides of the
    // line. Boxes behind the plane (two triangles a face) have no such
    // line. Half a cylinder of eight flat facets (22.5° each) is a half
    // model: its facets are chords of the cylinder. A bowl with eight
    // bumps of 0.06 on its wall is still one (73 % of the walls that
    // turn), with bumps of 0.3 it is none (35 %). A sector of 100° with
    // its second cut face among the walls turns about its axis for more
    // than half, and its one cut face lies on one side of it. A facet
    // counted round only when its normal stays within 5° at every corner
    // turns the coarse cylinder away (so did the first version, from
    // facets of 10° on); a facet of any span counted round makes the
    // wide side of a box one; a gate of 0.3 or 0.8 moves one of the two
    // bowls across; without the reach of the cut face the sector is taken
    // for a half and its stations miss the wall beyond 100°. The test
    // above has finely faceted parts of revolution only.
    #[test]
    fn a_part_that_does_not_turn_about_a_line_in_its_cut_plane_is_no_half_model() {
        // boxes behind the plane y = 0: every face but the one in it
        for (hx, hy, hz) in [(2.0, 1.0, 1.0), (5.0, 5.0, 0.5), (0.5, 0.5, 5.0)] {
            let v: Vec<Vec3> = (0..8)
                .map(|i| {
                    Vec3::new(
                        if i & 1 == 0 { -hx } else { hx },
                        if i & 2 == 0 { 0.0 } else { hy },
                        if i & 4 == 0 { -hz } else { hz },
                    )
                })
                .collect();
            let quads = [
                [2, 3, 7, 6],
                [0, 4, 6, 2],
                [1, 3, 7, 5],
                [0, 1, 3, 2],
                [4, 5, 7, 6],
            ];
            let t: Vec<[usize; 3]> = quads
                .iter()
                .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
                .collect();
            let cut = [[0, 1, 5], [0, 5, 4]];
            match half_model(&v, &t, &cut, cut_face()) {
                Err(NoHalf::NoAxis) => {}
                Err(NoHalf::Turned(fit)) => {
                    assert!(fit.turned < 0.05, "{hx} {hy} {hz}: {}", fit.turned)
                }
                other => panic!("{hx} {hy} {hz}: {other:?}"),
            }
        }
        // half a disc of radius 2 with eight flat facets round its rim
        let disc = vec![(0.0, 0.0), (2.0, 0.0), (2.0, -1.0), (0.0, -1.0)];
        let (v, t, cut) = half_wall(&vec![disc; 9]);
        let (_, fit) = half_model(&v, &t, &cut, cut_face()).expect("a coarse half disc");
        assert!(fit.turned > 1.0 - 1e-12, "{fit:?}");
        assert!(fit.axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9);
        let (v, t, cut) = half_wall(&bumpy(0.06));
        let (_, fit) = half_model(&v, &t, &cut, cut_face()).expect("a half model");
        assert!(fit.turned > 0.65 && fit.turned < 0.8, "{fit:?}");
        // the bumps that stay in the fit lean a little: the axis to 1e-3
        let off = fit.axis.cross(Vec3::new(0.0, 0.0, 1.0)).length();
        assert!(off < 1e-3 && fit.origin.x.abs() < 1e-3, "{fit:?}");
        let (v, t, cut) = half_wall(&bumpy(0.3));
        match half_model(&v, &t, &cut, cut_face()) {
            Err(NoHalf::Turned(fit)) => {
                assert!(fit.turned > 0.3 && fit.turned < 0.4, "{}", fit.turned)
            }
            other => panic!("{other:?}"),
        }
        // a sector of 100°: its wall and its second cut face are the
        // walls, its first cut face the cut
        let angle = 100.0f64.to_radians();
        let section = bowl(0.0);
        let n = section.len();
        let (v, mut t) = wall_through(&vec![section; 13], angle);
        let at = |j: usize, i: usize| {
            if i == n - 1 {
                1
            } else {
                2 + j * (n - 2) + i - 1
            }
        };
        let face = |j: usize| (1..n - 1).map(move |i| [0, at(j, i), at(j, i + 1)]);
        t.extend(face(12));
        let cut: Vec<[usize; 3]> = face(0).collect();
        assert_eq!(half_model(&v, &t, &cut, cut_face()), Err(NoHalf::OneSided));
    }

    // Invariant (BS-24): the axis of a half model is the line about which
    // the most of its wall is round, not the first least-squares line. A
    // flat face on the wall that is no part of the surface of revolution
    // (a plate 4 wide beside the half bowl, 36 % of the walls that can
    // tell) pulls the fit of all facets off by 1° and by 0.11; fitted
    // again without the facets that do not lie to the line, the axis is
    // exact. On a wall that is bumps for half (eight bumps of 0.15) the
    // repeated fits drift away from the first one, to 0.06 beside the axis
    // and a share under half; the line with the largest share is kept,
    // and the bowl is a half model with its axis within 0.005. One fit
    // alone fails the plate; the last fit instead of the best fails the
    // bumps. The walls of the other tests give every fit the same line to
    // 1e-3.
    #[test]
    fn the_axis_is_the_line_about_which_most_of_the_wall_is_round() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let (mut v, mut t, cut) = half_wall(&vec![bowl(0.0); 49]);
        let k = v.len();
        let centre = Vec3::new(1.0, 2.0, -1.0);
        let normal = unit(Vec3::new(0.5, 0.8, 0.3));
        let e1 = unit(normal.cross(z)) * 2.0;
        let e2 = normal.cross(e1);
        v.extend([
            centre - e1 - e2,
            centre + e1 - e2,
            centre + e1 + e2,
            centre - e1 + e2,
        ]);
        t.extend([[k, k + 1, k + 2], [k, k + 2, k + 3]]);
        let (_, fit) = half_model(&v, &t, &cut, cut_face()).expect("the bowl with a plate");
        assert!(fit.turned > 0.6 && fit.turned < 0.7, "{fit:?}");
        assert!(
            fit.axis.cross(z).length() < 1e-9 && fit.origin.x.abs() < 1e-9,
            "{fit:?}"
        );
        let (v, t, cut) = half_wall(&bumpy(0.15));
        let (_, fit) = half_model(&v, &t, &cut, cut_face()).expect("the bowl with bumps of 0.15");
        assert!(fit.turned > 0.5 && fit.turned < 0.55, "{fit:?}");
        assert!(
            fit.axis.cross(z).length() < 1e-3 && fit.origin.x.abs() < 5e-3,
            "{fit:?}"
        );
    }

    // Invariant (BS-24): a line named by hand is the axis of a half model
    // whatever share of its walls turns about it, once it lies in the cut
    // plane and the cut face lies on both sides of it. The bowl with bumps
    // of 0.3, no half model by its walls (35 %), is one about the line
    // named, its shares measured as for a fitted line. A line named the
    // other way round, from another of its points, or off the plane by
    // the rounding of its numbers (0.5°, 0.005), is the same sector as the
    // line the fit finds, laid into the plane, its origin the point
    // nearest the cut face's centroid. A line that leaves the plane by
    // more than 1°, or whose point is off it by more than 1 % of the
    // part's size, is refused with both numbers; a line beside the cut
    // face (the cut face on one side of it), and a direction of zeros, are
    // refused too. Without the plane check a tilted line turns the sector
    // out of the cut plane, where its first station cuts the wall
    // askew; a sector about the line as given (not laid into the plane)
    // starts off the plane by its tilt; the shares taken from the gate's
    // fit and not from the named line say nothing of it. The other tests
    // find the axis from the walls.
    #[test]
    fn a_line_named_by_hand_is_the_axis_of_a_half_model_whatever_its_walls_say() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let (v, t, cut) = half_wall(&bumpy(0.3));
        assert!(matches!(
            half_model(&v, &t, &cut, cut_face()),
            Err(NoHalf::Turned(_))
        ));
        let (sector, fit) =
            half_about(&v, &t, &cut, cut_face(), Vec3::ZERO, z).expect("a half model by hand");
        assert!(fit.turned > 0.3 && fit.turned < 0.4, "{fit:?}");
        assert!(fit.revolved > fit.turned, "{fit:?}");
        assert_eq!(sector.angle, std::f64::consts::PI);
        assert!((sector.origin - Vec3::new(0.0, 0.0, -0.81)).length() < 1e-12);
        // the line the fit finds, named in other ways
        let (v, t, cut) = half_wall(&vec![bowl(0.5); 49]);
        let (found, _) = half_model(&v, &t, &cut, cut_face()).expect("a half model");
        let (s, c) = 0.5f64.to_radians().sin_cos();
        for (point, direction) in [
            (Vec3::ZERO, z),
            (Vec3::new(0.0, 0.0, 7.0), z * -3.0),
            (Vec3::new(0.0, 0.005, 0.0), Vec3::new(0.0, s, c)),
        ] {
            let (named, fit) =
                half_about(&v, &t, &cut, cut_face(), point, direction).expect("the same line");
            assert!((named.origin - found.origin).length() < 1e-9, "{named:?}");
            assert!((named.axis - found.axis).length() < 1e-9, "{named:?}");
            assert!((named.start - found.start).length() < 1e-9, "{named:?}");
            assert!(fit.turned > 1.0 - 1e-9, "{fit:?}");
        }
        // off the plane: the part's box is 9.2 across, so 0.092 is allowed
        let (s, c) = 1.5f64.to_radians().sin_cos();
        match half_about(&v, &t, &cut, cut_face(), Vec3::ZERO, Vec3::new(0.0, s, c)) {
            Err(NoHalf::OffPlane {
                degrees, distance, ..
            }) => assert!((degrees - 1.5).abs() < 1e-9 && distance < 1e-12),
            other => panic!("{other:?}"),
        }
        match half_about(&v, &t, &cut, cut_face(), Vec3::new(0.0, 0.1, 0.0), z) {
            Err(NoHalf::OffPlane {
                degrees,
                distance,
                allowed,
            }) => assert!(
                degrees < 1e-9 && (distance - 0.1).abs() < 1e-12 && allowed > 0.09 && allowed < 0.1,
                "{allowed}"
            ),
            other => panic!("{other:?}"),
        }
        // beside the cut face, and no direction
        assert_eq!(
            half_about(&v, &t, &cut, cut_face(), Vec3::new(3.5, 0.0, 0.0), z).map(|_| ()),
            Err(NoHalf::OneSided)
        );
        assert_eq!(
            half_about(&v, &t, &cut, cut_face(), Vec3::ZERO, Vec3::ZERO).map(|_| ()),
            Err(NoHalf::NoAxis)
        );
    }

    // Invariant: a section off the axis without corners (a round one, the
    // section of a ring) has the four anchors of a round pipe at every
    // station: the points of its loop at 45° + 90° m about its centroid,
    // counted from the direction of the axis towards the outside, which
    // are no sharp corners, so the catalogue lays the O-grid into it with
    // its ring sides along the axis and across it. Here a quarter of a
    // torus with a section of 20 flat pieces, the facet lines numbered
    // from different points of it: the anchors lie within the sag of the
    // facets (0.02) of (2 ± 0.354, ± 0.354) at every station, in one
    // order, and the five blocks carried round the axis in two segments
    // pass the check and fill the torus. Without the anchors the ring is refused (no corners: no
    // layout); anchors at 0° + 90° m turn the O-grid by 45°; anchors
    // called sharp get one block with four flat corners. The other
    // sectors of these tests have corners.
    #[test]
    fn a_round_section_off_the_axis_gets_the_four_anchors_of_a_round_pipe() {
        use crate::block::propose::{CarryOptions, carry, catalogue};
        use crate::block::{check, grid};
        let angle = std::f64::consts::FRAC_PI_2;
        let section: Vec<(f64, f64)> = (0..20)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 20.0;
                (2.0 + 0.5 * a.cos(), 0.5 * a.sin())
            })
            .collect();
        let (v, t, s) = ring_wall(&vec![section; 13], angle, 7);
        let ss = stations(&v, &t, &s, 16, 1).unwrap();
        assert_eq!(ss.axis, None);
        assert!(ss.sharp_at.iter().all(|&sharp| !sharp));
        assert!(ss.rounded.is_empty());
        let d = 0.5 * std::f64::consts::FRAC_1_SQRT_2;
        let expected = [(2.0 + d, d), (2.0 + d, -d), (2.0 - d, -d), (2.0 - d, d)];
        for (k, ring) in ss.rings.iter().enumerate() {
            assert!(ring.corners.is_empty());
            let lengths = arc(&ring.points);
            let n = ring.points.len();
            let at: Vec<(f64, f64)> = ss.anchors[k]
                .iter()
                .map(|&a| {
                    let i = lengths.partition_point(|&l| l <= a).clamp(1, n) - 1;
                    let share = (a - lengths[i]) / (lengths[i + 1] - lengths[i]);
                    let (p, q) = (ring.points[i], ring.points[(i + 1) % n]);
                    rz(p + (q - p) * share)
                })
                .collect();
            assert_eq!(at.len(), 4);
            for m in 0..4 {
                let off = (at[m].0 - expected[m].0).hypot(at[m].1 - expected[m].1);
                assert!(off < 0.02, "station {k}: {at:?}");
            }
        }
        let st = read(&ss);
        let layout = catalogue(&st, 0.5).unwrap();
        assert_eq!(layout.name, "ogrid");
        let o = CarryOptions {
            max_turn_deg: 360.0,
            bend_rate: f64::INFINITY,
            change_rate: f64::INFINITY,
            along_longest: true,
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        assert_eq!(b.topology.blocks.len(), 10);
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        let volume: f64 = g.volumes().iter().sum();
        // a quarter of the torus: angle * 2 * pi * 0.5^2; the 20 flat
        // pieces of the section take 1.6 % of it and the few straight
        // cells of this grid along each quarter of the circle 3.7 % more
        let exact = angle * 2.0 * std::f64::consts::PI * 0.25;
        assert!((volume - exact).abs() < 0.08 * exact, "{volume} {exact}");
        assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
    }

    // Invariant: the four anchors of a section without corners are the
    // crossings of four rays from its centroid, and a section a ray meets
    // more than once has no such anchors: it is refused, not given the
    // nearest or the farthest crossing, between which nothing chooses. A
    // rectangle 2.3 by 2 has its anchors where the diagonals from its
    // centroid meet its two long sides, in the loop's order; the same
    // rectangle with a slot cut in from one side, across the first ray,
    // has none. A ray through a point of the loop (the corner of a square
    // about its centroid) meets the two pieces that end there and is one
    // crossing. Taking the outermost crossing gives the slotted section
    // anchors; counting the two pieces at a corner as two crossings
    // refuses the square. The sections of the other tests are convex, and
    // none has a point on a ray but by rounding.
    #[test]
    fn a_section_without_corners_has_anchors_when_its_rays_meet_it_once() {
        let s = Sector {
            origin: Vec3::ZERO,
            axis: Vec3::new(0.0, 0.0, 1.0),
            start: Vec3::new(1.0, 0.0, 0.0),
            angle: std::f64::consts::FRAC_PI_2,
        };
        // a loop in the half-plane y = 0 from (height, radius) points,
        // counter-clockwise from the axis' direction outwards, about the
        // centroid given
        let loop_of = |at: &[(f64, f64)], centroid: (f64, f64)| Ring {
            level: 0.0,
            points: at.iter().map(|&(z, r)| Vec3::new(r, 0.0, z)).collect(),
            normal: s.turn(0.0),
            centroid: Vec3::new(centroid.1, 0.0, centroid.0),
            area: 1.0,
            flatness: 0.0,
            corners: Vec::new(),
            planar: true,
        };
        let whole = [(-1.0, 4.0), (1.3, 4.0), (1.3, 6.0), (-1.0, 6.0)];
        let anchors = quarters(&loop_of(&whole, (0.15, 5.0)), &s, 0.0).expect("a rectangle");
        // the loop: 2.3 along the side at radius 4, 2 up, 2.3 back along
        // the side at radius 6, 2 down. The diagonals from (0.15, 5) reach
        // the side at radius 6 at the heights 1.15 and -0.85, and the
        // side at radius 4 at -0.85 and 1.15
        let expected = [4.3 + 0.15, 4.3 + 2.15, 0.15, 2.15];
        for m in 0..4 {
            assert!((anchors[m] - expected[m]).abs() < 1e-9, "{anchors:?}");
        }
        let slotted = [
            (-1.0, 4.0),
            (1.3, 4.0),
            (1.3, 5.4),
            (0.2, 5.4),
            (0.2, 5.6),
            (1.3, 5.6),
            (1.3, 6.0),
            (-1.0, 6.0),
        ];
        assert_eq!(quarters(&loop_of(&slotted, (0.12, 4.975)), &s, 0.0), None);
        let square = [(-1.0, 4.0), (1.0, 4.0), (1.0, 6.0), (-1.0, 6.0)];
        let corners = quarters(&loop_of(&square, (0.0, 5.0)), &s, 0.0).expect("a square");
        for (m, &corner) in [4.0, 6.0, 8.0, 2.0].iter().enumerate() {
            let off: f64 = corners[m] - corner;
            assert!(
                off.abs() < 1e-9 || (off.abs() - 8.0).abs() < 1e-9,
                "{corners:?}"
            );
        }
    }
}
