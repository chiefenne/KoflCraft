//! The interface between a rotor zone and the stator around it, a surface
//! of revolution about the rotor axis, as a triangulation for the
//! tetrahedral scaffold (MD-02, MD-05, MD-20, MD-21). The surface is the
//! meridian profile, a polyline of (r, z) points, turned about the axis.
//!
//! Each profile segment is cut into pieces of the local size, and each cut
//! point becomes a ring of points around the axis with as many points as
//! its circumference over the local size; a point on the axis is one apex.
//! Neighbouring rings are joined by a zipper (Christiansen & Sederberg
//! 1978, "Conversion of complex contour line definitions into polygonal
//! element mosaics": always advance on the ring whose next point is nearer
//! in angle), so rings of different counts meet without a hanging node.
//! An end of the profile on the domain boundary takes the ring the caller
//! gives (the remeshed wall's points on that circle), so the interface
//! meets the wall in shared points. Every triangle faces out of the rotor.

use mesh_core::geometry::Vec3;

/// The axis frame of a surface of revolution.
#[derive(Clone, Copy, Debug)]
pub struct AxisFrame {
    pub origin: Vec3,
    /// Unit axis.
    pub axis: Vec3,
    e1: Vec3,
    e2: Vec3,
}

impl AxisFrame {
    pub fn new(origin: Vec3, axis: Vec3) -> Result<Self, String> {
        let l = axis.length();
        if !(l.is_finite() && l > 0.0) || !origin.is_finite() {
            return Err("the axis must be a finite nonzero vector through a finite origin".into());
        }
        let a = axis * (1.0 / l);
        // the coordinate axis least parallel to the rotor axis
        let pick = if a.x.abs() <= a.y.abs() && a.x.abs() <= a.z.abs() {
            Vec3::new(1.0, 0.0, 0.0)
        } else if a.y.abs() <= a.z.abs() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let e1 = {
            let v = pick - a * pick.dot(a);
            v * (1.0 / v.length())
        };
        let e2 = a.cross(e1);
        Ok(Self {
            origin,
            axis: a,
            e1,
            e2,
        })
    }

    /// The point at radius r, axial position z and angle theta.
    pub fn point(&self, r: f64, z: f64, theta: f64) -> Vec3 {
        self.origin + self.axis * z + (self.e1 * theta.cos() + self.e2 * theta.sin()) * r
    }

    /// (r, z, theta) of a point; theta in [0, 2 pi).
    pub fn cylindrical(&self, x: Vec3) -> (f64, f64, f64) {
        let d = x - self.origin;
        let z = d.dot(self.axis);
        let (c, s) = (d.dot(self.e1), d.dot(self.e2));
        let mut t = s.atan2(c);
        if t < 0.0 {
            t += std::f64::consts::TAU;
        }
        ((c * c + s * s).sqrt(), z, t)
    }
}

/// A rotor region: the volume a meridian profile encloses together with
/// the axis (and, for an end that is not on the axis, the domain boundary
/// there).
#[derive(Clone, Debug)]
pub struct RevolvedRegion {
    pub frame: AxisFrame,
    /// (r, z) points; r >= 0.
    pub profile: Vec<[f64; 2]>,
}

impl RevolvedRegion {
    pub fn new(origin: Vec3, axis: Vec3, profile: Vec<[f64; 2]>) -> Result<Self, String> {
        let frame = AxisFrame::new(origin, axis)?;
        if profile.len() < 2 {
            return Err("a profile needs at least two (r, z) points".into());
        }
        if profile
            .iter()
            .any(|p| !p[0].is_finite() || !p[1].is_finite() || p[0] < 0.0)
        {
            return Err("profile points must be finite with r >= 0".into());
        }
        let scale = profile
            .iter()
            .map(|p| p[0].abs().max(p[1].abs()))
            .fold(0.0, f64::max)
            .max(f64::MIN_POSITIVE);
        for w in profile.windows(2) {
            let (dr, dz) = (w[1][0] - w[0][0], w[1][1] - w[0][1]);
            if (dr * dr + dz * dz).sqrt() <= 1e-9 * scale {
                return Err("two consecutive profile points coincide".into());
            }
            if w[0][0] == 0.0 && w[1][0] == 0.0 {
                return Err("a profile segment lies on the axis".into());
            }
        }
        if profile[1..profile.len() - 1].iter().any(|p| p[0] == 0.0) {
            return Err("only the ends of a profile may lie on the axis".into());
        }
        let region = Self { frame, profile };
        if region.meridian_area().abs() <= 1e-12 * scale * scale {
            return Err("the profile encloses no area with the axis".into());
        }
        // the profile may not cross itself
        let poly = region.closed();
        let n = poly.len();
        for i in 0..n {
            for j in i + 2..n {
                if i == 0 && j == n - 1 {
                    continue;
                }
                if segments_cross(poly[i], poly[(i + 1) % n], poly[j], poly[(j + 1) % n]) {
                    return Err("the profile crosses itself".into());
                }
            }
        }
        Ok(region)
    }

    /// The meridian polygon closed along the axis: the profile, then the
    /// axis points below its ends.
    fn closed(&self) -> Vec<[f64; 2]> {
        let mut poly = self.profile.clone();
        let last = poly[poly.len() - 1];
        let first = poly[0];
        if last[0] > 0.0 {
            poly.push([0.0, last[1]]);
        }
        if first[0] > 0.0 {
            poly.push([0.0, first[1]]);
        }
        poly
    }

    /// Signed area of the closed meridian polygon (positive: counter-
    /// clockwise in the (r, z) plane).
    fn meridian_area(&self) -> f64 {
        let poly = self.closed();
        let n = poly.len();
        (0..n)
            .map(|i| {
                let (a, b) = (poly[i], poly[(i + 1) % n]);
                a[0] * b[1] - b[0] * a[1]
            })
            .sum::<f64>()
            * 0.5
    }

    /// Whether x lies in the rotor region (the closed meridian polygon,
    /// turned about the axis).
    pub fn contains(&self, x: Vec3) -> bool {
        let (r, z, _) = self.frame.cylindrical(x);
        let poly = self.closed();
        let n = poly.len();
        let mut inside = false;
        for i in 0..n {
            let (a, b) = (poly[i], poly[(i + 1) % n]);
            if (a[1] > z) != (b[1] > z) {
                let t = (z - a[1]) / (b[1] - a[1]);
                if r < a[0] + t * (b[0] - a[0]) {
                    inside = !inside;
                }
            }
        }
        inside
    }

    /// The ends of the profile that are not on the axis: (end, r, z), end 0
    /// the first point, 1 the last.
    pub fn open_ends(&self) -> Vec<(usize, f64, f64)> {
        let mut out = Vec::new();
        let (f, l) = (self.profile[0], self.profile[self.profile.len() - 1]);
        if f[0] > 0.0 {
            out.push((0, f[0], f[1]));
        }
        if l[0] > 0.0 {
            out.push((1, l[0], l[1]));
        }
        out
    }

    /// The unit normal, out of the region, of profile segment `s` in the
    /// (r, z) plane.
    fn outward(&self, s: usize) -> [f64; 2] {
        let (a, b) = (self.profile[s], self.profile[s + 1]);
        let (dr, dz) = (b[0] - a[0], b[1] - a[1]);
        let l = (dr * dr + dz * dz).sqrt();
        // counter-clockwise polygon: outward is the tangent turned clockwise
        let sign = if self.meridian_area() > 0.0 {
            1.0
        } else {
            -1.0
        };
        [sign * dz / l, -sign * dr / l]
    }
}

fn segments_cross(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    let o = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
        (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    };
    let (d1, d2) = (o(a, b, c), o(a, b, d));
    let (d3, d4) = (o(c, d, a), o(c, d, b));
    ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
        && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
}

/// The triangulated interface.
#[derive(Clone, Debug, Default)]
pub struct RevolvedMesh {
    /// New points, numbered from the caller's `offset`.
    pub vertices: Vec<Vec3>,
    /// Triangles in the caller's numbering, facing out of the region.
    pub triangles: Vec<[usize; 3]>,
    pub stats: RevolvedStats,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct RevolvedStats {
    pub rings: usize,
    pub triangles: usize,
    /// Smallest and largest number of points on a ring (apexes excluded).
    pub ring_points: [usize; 2],
    /// Shortest and longest edge.
    pub edge_lengths: [f64; 2],
    /// Exact area of the surface of revolution of the profile.
    pub exact_area: f64,
    /// Area of the triangles.
    pub area: f64,
}

/// A ring: global ids and angles, sorted by angle.
struct Ring {
    ids: Vec<usize>,
    theta: Vec<f64>,
}

/// Triangulate the interface of `region` at the local `size`. `rims[end]`
/// gives, for an open end of the profile (see
/// [`RevolvedRegion::open_ends`]), the ids and positions of the points
/// already on that circle (the wall's points), which become that end's
/// ring. New points are numbered from `offset`.
pub fn mesh_revolved(
    region: &RevolvedRegion,
    size: &dyn Fn(Vec3) -> f64,
    rims: [Option<&[(usize, Vec3)]>; 2],
    offset: usize,
) -> Result<RevolvedMesh, String> {
    let f = &region.frame;
    let prof = &region.profile;
    let tau = std::f64::consts::TAU;
    // the smallest size around a circle, sampled at 32 angles
    let ring_size = |r: f64, z: f64| -> f64 {
        (0..32)
            .map(|k| size(f.point(r, z, tau * k as f64 / 32.0)))
            .fold(f64::INFINITY, f64::min)
    };
    // the meridian points of each segment
    let mut points: Vec<[f64; 2]> = vec![prof[0]];
    let mut segment_of: Vec<usize> = Vec::new(); // segment of the band ending at point i+1
    for s in 0..prof.len() - 1 {
        let (a, b) = (prof[s], prof[s + 1]);
        let l = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt();
        // points at equal steps of the integral of ds / h along the
        // segment (h the ring size there), so the meridian spacing follows
        // the local size as the ring counts do
        const SAMPLES: usize = 64;
        let at = |t: f64| ring_size(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]));
        let hs: Vec<f64> = (0..=SAMPLES)
            .map(|k| at(k as f64 / SAMPLES as f64))
            .collect();
        if hs.iter().any(|h| !(h.is_finite() && *h > 0.0)) {
            return Err("the size at the interface is not positive".into());
        }
        let mut cumulative = vec![0.0f64; SAMPLES + 1];
        for k in 0..SAMPLES {
            let ds = l / SAMPLES as f64;
            cumulative[k + 1] = cumulative[k] + ds * 0.5 * (1.0 / hs[k] + 1.0 / hs[k + 1]);
        }
        let total = cumulative[SAMPLES];
        let n = (total.round() as usize).max(1);
        if n > 1_000_000 {
            return Err(
                "the interface needs more than a million points along a profile segment".into(),
            );
        }
        let mut k = 0;
        for i in 1..=n {
            let t = if i == n {
                1.0
            } else {
                let target = total * i as f64 / n as f64;
                while cumulative[k + 1] < target {
                    k += 1;
                }
                let w = (target - cumulative[k]) / (cumulative[k + 1] - cumulative[k]);
                (k as f64 + w) / SAMPLES as f64
            };
            points.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
            segment_of.push(s);
        }
    }
    let last = points.len() - 1;
    let mut vertices: Vec<Vec3> = Vec::new();
    let new_id = |x: Vec3, vertices: &mut Vec<Vec3>| {
        vertices.push(x);
        offset + vertices.len() - 1
    };
    let mut rings: Vec<Ring> = Vec::with_capacity(points.len());
    let mut ring_points = [usize::MAX, 0];
    for (i, &[r, z]) in points.iter().enumerate() {
        let end = if i == 0 {
            Some(0)
        } else if i == last {
            Some(1)
        } else {
            None
        };
        let rim = end.and_then(|e| rims[e]);
        if r == 0.0 {
            if rim.is_some() {
                return Err("a profile end on the axis takes no rim".into());
            }
            let id = new_id(f.point(0.0, z, 0.0), &mut vertices);
            rings.push(Ring {
                ids: vec![id],
                theta: vec![0.0],
            });
            continue;
        }
        let ring = match rim {
            Some(rim) => {
                if rim.len() < 3 {
                    return Err(format!(
                        "the interface meets the boundary at r = {r}, z = {z}, but the wall has only {} points on that circle",
                        rim.len()
                    ));
                }
                let mut pts: Vec<(f64, usize)> = rim
                    .iter()
                    .map(|&(id, x)| (f.cylindrical(x).2, id))
                    .collect();
                pts.sort_by(|a, b| a.0.total_cmp(&b.0));
                Ring {
                    ids: pts.iter().map(|p| p.1).collect(),
                    theta: pts.iter().map(|p| p.0).collect(),
                }
            }
            None => {
                if end.is_some() {
                    return Err(format!(
                        "the profile ends off the axis at r = {r}, z = {z}; such an end must lie on the domain boundary"
                    ));
                }
                let h = ring_size(r, z);
                let n = ((tau * r / h).round() as usize).max(6);
                if n > 1_000_000 {
                    return Err("the interface needs more than a million points on a ring".into());
                }
                // rings alternate by half a step, so zipped bands of equal
                // counts get no long diagonals in one direction
                let shift = if i % 2 == 1 { 0.5 } else { 0.0 };
                let theta: Vec<f64> = (0..n)
                    .map(|k| tau * (k as f64 + shift) / n as f64)
                    .collect();
                let ids = theta
                    .iter()
                    .map(|&t| new_id(f.point(r, z, t), &mut vertices))
                    .collect();
                Ring { ids, theta }
            }
        };
        ring_points[0] = ring_points[0].min(ring.ids.len());
        ring_points[1] = ring_points[1].max(ring.ids.len());
        rings.push(ring);
    }
    // positions of the rim ids (the caller's points)
    let rim_pos: std::collections::HashMap<usize, Vec3> = rims
        .iter()
        .flatten()
        .flat_map(|r| r.iter().copied())
        .collect();
    if rim_pos.keys().any(|&id| id >= offset) {
        return Err("rim point ids must lie below the offset of the new points".into());
    }
    let mut triangles: Vec<[usize; 3]> = Vec::new();
    for i in 0..rings.len() - 1 {
        let (a, b) = (&rings[i], &rings[i + 1]);
        let s = segment_of[i];
        let before = triangles.len();
        zip(a, b, &mut triangles);
        // orient out of the region: compare with the segment's outward
        // normal at each triangle's centroid
        let nrm = region.outward(s);
        let pos = |id: usize| -> Vec3 {
            rim_pos
                .get(&id)
                .copied()
                .unwrap_or_else(|| vertices[id - offset])
        };
        for t in &mut triangles[before..] {
            let p = t.map(&pos);
            let c = (p[0] + p[1] + p[2]) * (1.0 / 3.0);
            let (_, _, th) = f.cylindrical(c);
            let radial = f.point(1.0, 0.0, th) - f.origin;
            let out = radial * nrm[0] + f.axis * nrm[1];
            if (p[1] - p[0]).cross(p[2] - p[0]).dot(out) < 0.0 {
                t.swap(1, 2);
            }
        }
    }
    let at = |id: usize| {
        rim_pos
            .get(&id)
            .copied()
            .unwrap_or_else(|| vertices[id - offset])
    };
    let mut edge = [f64::INFINITY, 0.0f64];
    let mut area = 0.0;
    for t in &triangles {
        let p = t.map(at);
        for k in 0..3 {
            let l = (p[(k + 1) % 3] - p[k]).length();
            edge[0] = edge[0].min(l);
            edge[1] = edge[1].max(l);
        }
        let a = 0.5 * (p[1] - p[0]).cross(p[2] - p[0]).length();
        if a <= 0.0 {
            return Err("the interface has a degenerate triangle".into());
        }
        area += a;
    }
    let exact_area: f64 = prof
        .windows(2)
        .map(|w| {
            let l = ((w[1][0] - w[0][0]).powi(2) + (w[1][1] - w[0][1]).powi(2)).sqrt();
            std::f64::consts::PI * (w[0][0] + w[1][0]) * l
        })
        .sum();
    Ok(RevolvedMesh {
        stats: RevolvedStats {
            rings: rings.len(),
            triangles: triangles.len(),
            ring_points,
            edge_lengths: edge,
            exact_area,
            area,
        },
        vertices,
        triangles,
    })
}

/// Join two rings (each sorted by angle, closed) by a band of triangles;
/// an apex (one point) is joined by a fan.
fn zip(a: &Ring, b: &Ring, out: &mut Vec<[usize; 3]>) {
    let (na, nb) = (a.ids.len(), b.ids.len());
    if na == 1 || nb == 1 {
        let (apex, ring) = if na == 1 {
            (a.ids[0], b)
        } else {
            (b.ids[0], a)
        };
        let n = ring.ids.len();
        for k in 0..n {
            out.push([apex, ring.ids[k], ring.ids[(k + 1) % n]]);
        }
        return;
    }
    let tau = std::f64::consts::TAU;
    // start both rings at their point nearest to angle 0
    let (mut i, mut j) = (0usize, 0usize);
    let angle = |r: &Ring, k: usize| r.theta[k % r.ids.len()] + tau * (k / r.ids.len()) as f64;
    while i < na || j < nb {
        let advance_a = if i == na {
            false
        } else if j == nb {
            true
        } else {
            // advance on the ring whose next point is nearer in angle
            angle(a, i + 1) <= angle(b, j + 1)
        };
        if advance_a {
            out.push([a.ids[i % na], a.ids[(i + 1) % na], b.ids[j % nb]]);
            i += 1;
        } else {
            out.push([a.ids[i % na], b.ids[(j + 1) % nb], b.ids[j % nb]]);
            j += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tank_rotor() -> RevolvedRegion {
        RevolvedRegion::new(
            Vec3::ZERO,
            Vec3::new(0.0, 0.0, 1.0),
            vec![[0.0, 0.06], [0.06, 0.06], [0.06, 0.11], [0.0, 0.11]],
        )
        .unwrap()
    }

    /// Invariant: a closed interface is a closed, consistently oriented
    /// surface whose enclosed volume is the turned meridian area (to the
    /// polygon error), every edge shared by exactly two triangles.
    #[test]
    fn closed_interface_is_watertight_and_outward() {
        let region = tank_rotor();
        let m = mesh_revolved(&region, &|_| 0.008, [None, None], 0).unwrap();
        let mut edges: std::collections::HashMap<(usize, usize), i32> = Default::default();
        for t in &m.triangles {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *edges.entry((a, b)).or_default() += 1;
                assert!(
                    !edges.contains_key(&(a, b)) || edges[&(a, b)] == 1,
                    "edge twice in one direction"
                );
            }
        }
        for &(a, b) in edges.keys() {
            assert_eq!(edges.get(&(b, a)), Some(&1), "open or non-manifold edge");
        }
        let v6: f64 = m
            .triangles
            .iter()
            .map(|t| {
                let p = t.map(|i| m.vertices[i]);
                p[0].dot(p[1].cross(p[2]))
            })
            .sum();
        let exact = std::f64::consts::PI * 0.06 * 0.06 * 0.05;
        assert!(v6 > 0.0, "triangles face inward");
        assert!(
            (v6 / 6.0 / exact - 1.0).abs() < 0.01,
            "volume {} vs {exact}",
            v6 / 6.0
        );
        assert!((m.stats.area / m.stats.exact_area - 1.0).abs() < 0.01);
        assert!(region.contains(Vec3::new(0.03, 0.01, 0.08)));
        assert!(!region.contains(Vec3::new(0.07, 0.0, 0.08)));
    }

    /// Invariant: an open end takes exactly the given rim points and no
    /// new point on its circle; the profile with an off-axis end needs one.
    #[test]
    fn open_end_uses_the_rim() {
        let region = RevolvedRegion::new(
            Vec3::ZERO,
            Vec3::new(0.0, 0.0, 1.0),
            vec![
                [0.0, 0.0],
                [0.05, 0.0],
                [0.05, 0.02],
                [0.01, 0.02],
                [0.01, 0.1],
            ],
        )
        .unwrap();
        assert_eq!(region.open_ends(), vec![(1, 0.01, 0.1)]);
        assert!(mesh_revolved(&region, &|_| 0.005, [None, None], 0).is_err());
        let f = region.frame;
        let rim: Vec<(usize, Vec3)> = (0..13)
            .map(|k| {
                (
                    k,
                    f.point(0.01, 0.1, std::f64::consts::TAU * k as f64 / 13.0),
                )
            })
            .collect();
        let m = mesh_revolved(&region, &|_| 0.005, [None, Some(&rim)], 100).unwrap();
        let used: std::collections::BTreeSet<usize> = m
            .triangles
            .iter()
            .flatten()
            .copied()
            .filter(|&v| v < 100)
            .collect();
        assert_eq!(used.len(), 13);
        assert!(m.vertices.iter().all(|x| x.z < 0.1 - 1e-12));
        assert!(region.contains(Vec3::new(0.005, 0.0, 0.05)));
        assert!(!region.contains(Vec3::new(0.02, 0.0, 0.05)));
    }

    #[test]
    fn bad_profiles_are_refused() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        assert!(RevolvedRegion::new(Vec3::ZERO, z, vec![[0.0, 0.0]]).is_err());
        assert!(RevolvedRegion::new(Vec3::ZERO, z, vec![[0.0, 0.0], [0.0, 1.0]]).is_err());
        assert!(
            RevolvedRegion::new(
                Vec3::ZERO,
                Vec3::ZERO,
                vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]
            )
            .is_err()
        );
        assert!(
            RevolvedRegion::new(
                Vec3::ZERO,
                z,
                vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 0.5], [0.0, 0.5]]
            )
            .is_err()
        );
    }
}
