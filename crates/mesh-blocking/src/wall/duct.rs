//! Sections of a duct on the wall: the loops a plane cuts, the section
//! under the pointer, its plane squared to the duct, the march of a section
//! along the duct that stops where the duct ends or branches, and the four
//! corners of a block face on a section. Every cut walks the triangle tree
//! (round 4 timed a section of a pipe of a million triangles at 0.02 s).

use std::collections::{HashMap, VecDeque};

use mesh_algorithms::block::attach::unit;
use mesh_core::geometry::Vec3;

use super::Wall;

/// A loop or an open line where a plane cuts the wall.
#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    /// Its points in order; a closed loop does not repeat the first.
    pub points: Vec<Vec3>,
    pub closed: bool,
    /// The centre of the area a closed loop bounds (the mean of the points
    /// for an open line).
    pub centre: Vec3,
    /// The unit normal of the cutting plane.
    pub normal: Vec3,
}

/// Two unit vectors spanning the plane of normal `n`, right-handed with it.
pub(super) fn basis(n: Vec3) -> (Vec3, Vec3) {
    let helper = if n.x.abs() < 0.8 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = unit(helper.cross(n)).unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    (u, n.cross(u))
}

impl Section {
    fn new(points: Vec<Vec3>, closed: bool, normal: Vec3) -> Self {
        let mean = points.iter().fold(Vec3::ZERO, |s, &p| s + p) / points.len().max(1) as f64;
        let mut centre = mean;
        if closed && points.len() >= 3 {
            let (u, v) = basis(normal);
            let flat: Vec<(f64, f64)> = points
                .iter()
                .map(|&p| ((p - mean).dot(u), (p - mean).dot(v)))
                .collect();
            let (mut area, mut cx, mut cy) = (0.0, 0.0, 0.0);
            for i in 0..flat.len() {
                let (a, b) = (flat[i], flat[(i + 1) % flat.len()]);
                let w = a.0 * b.1 - b.0 * a.1;
                area += w;
                cx += (a.0 + b.0) * w;
                cy += (a.1 + b.1) * w;
            }
            if area.abs() > 1e-300 {
                centre = mean + u * (cx / (3.0 * area)) + v * (cy / (3.0 * area));
            }
        }
        Self {
            points,
            closed,
            centre,
            normal,
        }
    }

    /// Its length (round a closed loop).
    pub fn length(&self) -> f64 {
        let n = self.points.len();
        let segs = if self.closed { n } else { n.saturating_sub(1) };
        (0..segs)
            .map(|i| (self.points[(i + 1) % n] - self.points[i]).length())
            .sum()
    }

    /// The mean distance of its points from its centre: its size.
    pub fn radius(&self) -> f64 {
        self.points
            .iter()
            .map(|&p| (p - self.centre).length())
            .sum::<f64>()
            / self.points.len().max(1) as f64
    }

    /// The distance of `p` from the polyline.
    pub fn distance(&self, p: Vec3) -> f64 {
        let n = self.points.len();
        let segs = if self.closed { n } else { n.saturating_sub(1) };
        (0..segs)
            .map(|i| {
                let (a, b) = (self.points[i], self.points[(i + 1) % n]);
                let d = b - a;
                let l2 = d.dot(d);
                let t = if l2 > 0.0 {
                    ((p - a).dot(d) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (a + d * t - p).length()
            })
            .fold(f64::INFINITY, f64::min)
    }
}

/// Chains segments into polylines; a chain whose ends meet is closed.
fn chain(segments: &[(Vec3, Vec3)], tol: f64) -> Vec<(Vec<Vec3>, bool)> {
    let key = |p: Vec3| {
        [
            (p.x / tol).round() as i64,
            (p.y / tol).round() as i64,
            (p.z / tol).round() as i64,
        ]
    };
    let mut at: HashMap<[i64; 3], Vec<(usize, bool)>> = HashMap::new();
    for (i, s) in segments.iter().enumerate() {
        at.entry(key(s.0)).or_default().push((i, true));
        at.entry(key(s.1)).or_default().push((i, false));
    }
    let mut used = vec![false; segments.len()];
    let mut out = Vec::new();
    for start in 0..segments.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut pts = VecDeque::from([segments[start].0, segments[start].1]);
        for front in [false, true] {
            loop {
                let end = if front { pts[0] } else { pts[pts.len() - 1] };
                let Some(&(i, first)) = at
                    .get(&key(end))
                    .and_then(|v| v.iter().find(|t| !used[t.0]))
                else {
                    break;
                };
                used[i] = true;
                let other = if first { segments[i].1 } else { segments[i].0 };
                if front {
                    pts.push_front(other);
                } else {
                    pts.push_back(other);
                }
            }
        }
        let mut pts: Vec<Vec3> = pts.into();
        let closed = pts.len() > 3 && key(pts[0]) == key(pts[pts.len() - 1]);
        if closed {
            pts.pop();
        }
        out.push((pts, closed));
    }
    out
}

/// Why a march stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MarchStop {
    /// It went the whole distance.
    Reached,
    /// The duct ends ahead: no closed section there.
    End,
    /// The duct branches or widens ahead: the section's size jumps.
    Branch,
}

/// Where a march of a section along a duct arrived.
#[derive(Clone, Debug, PartialEq)]
pub struct March {
    /// The section where it stopped (squared to the duct).
    pub section: Section,
    /// How far it went along the way the centres run.
    pub travelled: f64,
    pub stop: MarchStop,
}

/// A size of a section may change by this share in one step before the
/// march calls it a branch.
const SIZE_JUMP: f64 = 0.2;

impl Wall {
    /// The loops and open lines where the plane through `origin` with
    /// `normal` cuts the wall's triangles.
    pub fn cut(&self, origin: Vec3, normal: Vec3) -> Vec<Section> {
        let Some(n) = unit(normal) else {
            return Vec::new();
        };
        let segments = self.surface().plane_segments(origin, n);
        chain(&segments, 1e-7 * self.diagonal().max(1e-300))
            .into_iter()
            .map(|(p, closed)| Section::new(p, closed, n))
            .collect()
    }

    /// The section a plane cuts whose centre lies closest to `near`.
    pub fn section(&self, origin: Vec3, normal: Vec3, near: Vec3) -> Option<Section> {
        self.cut(origin, normal)
            .into_iter()
            .filter(|s| s.points.len() >= 3)
            .min_by(|a, b| {
                (a.centre - near)
                    .length()
                    .total_cmp(&(b.centre - near).length())
            })
    }

    /// The closed section through `p` (within a hair) whose plane has
    /// `normal`, its length; infinite when there is none.
    fn loop_length_through(&self, p: Vec3, normal: Vec3) -> f64 {
        let tol = 1e-6 * self.diagonal();
        self.cut(p, normal)
            .into_iter()
            .filter(|s| s.closed && s.distance(p) < tol.max(1e-300))
            .map(|s| s.length())
            .fold(f64::INFINITY, f64::min)
    }

    /// The section of a duct through the wall point `p`: of the planes
    /// through `p` that stand on the wall there (they hold its normal), the
    /// one whose closed cut through `p` is shortest. Returns the plane's
    /// unit normal (a sign of no meaning).
    pub fn duct_normal(&self, p: Vec3) -> Option<Vec3> {
        let wall = self.closest(p)?;
        let (u, v) = basis(wall.normal);
        let dir = |a: f64| u * a.cos() + v * a.sin();
        let length = |a: f64| self.loop_length_through(wall.point, dir(a));
        let step = 10f64.to_radians();
        let best = (0..18)
            .map(|k| k as f64 * step)
            .map(|a| (a, length(a)))
            .min_by(|x, y| x.1.total_cmp(&y.1))
            .filter(|t| t.1.is_finite())?;
        // golden-section search in the bracket round the best, to 0.01°
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let (mut lo, mut hi) = (best.0 - step, best.0 + step);
        let (mut a, mut b) = (hi - g * (hi - lo), lo + g * (hi - lo));
        let (mut fa, mut fb) = (length(a), length(b));
        while hi - lo > 0.01f64.to_radians() {
            if fa < fb {
                hi = b;
                (b, fb) = (a, fa);
                a = hi - g * (hi - lo);
                fa = length(a);
            } else {
                lo = a;
                (a, fa) = (b, fb);
                b = lo + g * (hi - lo);
                fb = length(b);
            }
        }
        Some(dir(0.5 * (lo + hi)))
    }

    /// The section near `centre` whose plane is turned from `normal` so
    /// that the closed section is shortest: squared to the duct (a copy of
    /// a section otherwise keeps its tilt, round 4). The plane passes
    /// through the section's own centre in the end. `None` where the plane
    /// cuts no closed section round `centre`.
    pub fn square(&self, centre: Vec3, normal: Vec3) -> Option<Section> {
        let n0 = unit(normal)?;
        let first = self.section(centre, n0, centre).filter(|s| s.closed)?;
        let size = first.radius().max(1e-12 * self.diagonal());
        let length = |n: Vec3, c: Vec3| {
            self.section(c, n, c)
                .filter(|s| s.closed && (s.centre - c).length() < size)
                .map_or(f64::INFINITY, |s| s.length())
        };
        let mut c = first.centre;
        let mut n = n0;
        let mut best = length(n, c);
        let mut step = 4f64.to_radians();
        // pattern search over the two tilts of the plane
        while step > 0.01f64.to_radians() {
            let (u, v) = basis(n);
            let mut moved = false;
            for d in [u, u * -1.0, v, v * -1.0] {
                let Some(m) = unit(n + d * step.tan()) else {
                    continue;
                };
                let l = length(m, c);
                if l < best {
                    best = l;
                    n = m;
                    moved = true;
                    break;
                }
            }
            if !moved {
                step *= 0.5;
            }
            // keep the plane through the section's own centre
            if let Some(s) = self
                .section(c, n, c)
                .filter(|s| s.closed && (s.centre - c).length() < size)
            {
                c = s.centre;
            }
        }
        if n.dot(n0) < 0.0 {
            n = n * -1.0;
        }
        self.section(c, n, c).filter(|s| s.closed)
    }

    /// Moves a section along a duct by `distance` (its sign: along or
    /// against `normal`): in small steps along the normal, each time put
    /// back on the centre of the section it cuts and turned to the way the
    /// centres run, squared at the end. Stops early where the duct ends
    /// (no closed section ahead) or branches (the size jumps).
    pub fn march(&self, centre: Vec3, normal: Vec3, distance: f64) -> Option<March> {
        let n0 = unit(normal)?;
        let start = self.section(centre, n0, centre).filter(|s| s.closed)?;
        let size = start.radius().max(1e-9 * self.diagonal());
        let dir = if distance < 0.0 { -1.0 } else { 1.0 };
        let steps = ((distance.abs() / (0.12 * size)).ceil() as usize).clamp(1, 2000);
        let h = distance.abs() / steps as f64;
        let (mut c, mut n) = (start.centre, n0);
        let mut last = size;
        let mut travelled = 0.0;
        let mut stop = MarchStop::Reached;
        for _ in 0..steps {
            let ahead = c + n * (dir * h);
            let Some(next) = self.section(ahead, n, ahead) else {
                stop = MarchStop::End;
                break;
            };
            if !next.closed || (next.centre - ahead).length() > 2.0 * size {
                stop = MarchStop::End;
                break;
            }
            if (next.radius() - last).abs() > SIZE_JUMP * last {
                stop = MarchStop::Branch;
                break;
            }
            last = next.radius();
            // turn to the way the centres run, then cut again squarely
            let Some(run) = unit(next.centre - c) else {
                break;
            };
            let turned = unit(n + run * dir).unwrap_or(n);
            let c2 = self
                .section(next.centre, turned, next.centre)
                .filter(|s| s.closed && (s.centre - next.centre).length() < size)
                .map_or(next.centre, |s| s.centre);
            let step = c2 - c;
            let l = step.length();
            if l < 1e-12 * self.diagonal() {
                break;
            }
            n = unit(turned + step * (dir / l)).unwrap_or(turned);
            c = c + step * (h / l);
            if let Some(s) = self
                .section(c, n, c)
                .filter(|s| s.closed && (s.centre - c).length() < size)
            {
                c = s.centre;
            }
            travelled += h;
        }
        let section = self
            .square(c, n)
            .or_else(|| self.section(c, n, c).filter(|s| s.closed))?;
        Some(March {
            section,
            travelled,
            stop,
        })
    }

    /// The four corners of a block face on a closed section,
    /// counter-clockwise about its normal: its four sharp corners (turns
    /// of more than `corner_deg`) when it has exactly four, else the four
    /// points furthest out along the diagonals of its own axes.
    pub fn section_corners(&self, section: &Section, corner_deg: f64) -> Option<[Vec3; 4]> {
        if !section.closed || section.points.len() < 4 {
            return None;
        }
        let n = section.normal;
        let c = section.centre;
        let (u, v) = basis(n);
        let flat: Vec<(f64, f64)> = section
            .points
            .iter()
            .map(|&p| ((p - c).dot(u), (p - c).dot(v)))
            .collect();
        let m = flat.len();
        let cos_limit = corner_deg.to_radians().cos();
        let sharp: Vec<usize> = (0..m)
            .filter(|&i| {
                let (a, b, d) = (flat[(i + m - 1) % m], flat[i], flat[(i + 1) % m]);
                let (e0, e1) = ((b.0 - a.0, b.1 - a.1), (d.0 - b.0, d.1 - b.1));
                let (l0, l1) = (e0.0.hypot(e0.1), e1.0.hypot(e1.1));
                l0 > 0.0 && l1 > 0.0 && (e0.0 * e1.0 + e0.1 * e1.1) / (l0 * l1) < cos_limit
            })
            .collect();
        let mut picked: Vec<usize> = if sharp.len() == 4 {
            sharp
        } else {
            // the loop's own axes: its largest and smallest spread
            let (mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0);
            for f in &flat {
                sxx += f.0 * f.0;
                sxy += f.0 * f.1;
                syy += f.1 * f.1;
            }
            let angle = 0.5 * (2.0 * sxy).atan2(sxx - syy);
            let (ax, ay) = ((angle.cos(), angle.sin()), (-angle.sin(), angle.cos()));
            let along = |k: usize, sx: f64, sy: f64| {
                sx * (flat[k].0 * ax.0 + flat[k].1 * ax.1)
                    + sy * (flat[k].0 * ay.0 + flat[k].1 * ay.1)
            };
            let far = |sx: f64, sy: f64| {
                (0..m)
                    .max_by(|&i, &j| along(i, sx, sy).total_cmp(&along(j, sx, sy)))
                    .unwrap_or(0)
            };
            vec![
                far(1.0, 1.0),
                far(-1.0, 1.0),
                far(-1.0, -1.0),
                far(1.0, -1.0),
            ]
        };
        picked.sort_by(|&i, &j| {
            flat[i]
                .1
                .atan2(flat[i].0)
                .total_cmp(&flat[j].1.atan2(flat[j].0))
        });
        picked.dedup();
        let pts = &section.points;
        (picked.len() == 4).then(|| {
            [
                pts[picked[0]],
                pts[picked[1]],
                pts[picked[2]],
                pts[picked[3]],
            ]
        })
    }
}
