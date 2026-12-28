//! The curves of a 2D outline: straight lines, circular arcs and smooth
//! curves through many points. Every curve has the parameter t from 0 to 1,
//! proportional to its length.

use super::{P2, add, cross, dist, dot, norm, scale, sub, unit};

/// One curve of an outline, with a direction of travel.
#[derive(Clone, Debug, PartialEq)]
pub enum Curve {
    Line {
        a: P2,
        b: P2,
    },
    /// A circular arc from the angle `start` (radians, from the x axis)
    /// through `sweep`, counter-clockwise when positive.
    Arc {
        centre: P2,
        radius: f64,
        start: f64,
        sweep: f64,
    },
    /// A curve through `points`, close enough together that the chords
    /// between them are the curve; `at` is the length up to each point.
    Smooth {
        points: Vec<P2>,
        at: Vec<f64>,
    },
}

impl Curve {
    pub fn line(a: P2, b: P2) -> Self {
        Self::Line { a, b }
    }

    /// The arc about `centre` from `a` to `b`, counter-clockwise or not.
    /// The radius is the distance of `a`; a full circle when a equals b.
    pub fn arc(centre: P2, a: P2, b: P2, counter_clockwise: bool) -> Self {
        let radius = dist(centre, a);
        let start = (a[1] - centre[1]).atan2(a[0] - centre[0]);
        let end = (b[1] - centre[1]).atan2(b[0] - centre[0]);
        let tau = std::f64::consts::TAU;
        let mut sweep = (end - start).rem_euclid(tau);
        if dist(a, b) <= 1e-12 * radius.max(1e-300) {
            sweep = tau;
        } else if sweep <= 0.0 {
            sweep += tau;
        }
        if !counter_clockwise {
            sweep -= tau;
            if sweep == 0.0 {
                sweep = -tau;
            }
        }
        Self::Arc {
            centre,
            radius,
            start,
            sweep,
        }
    }

    /// A smooth curve through at least two points.
    pub fn smooth(points: Vec<P2>) -> Option<Self> {
        if points.len() < 2 {
            return None;
        }
        let mut at = Vec::with_capacity(points.len());
        let mut s = 0.0;
        at.push(0.0);
        for w in points.windows(2) {
            s += dist(w[0], w[1]);
            at.push(s);
        }
        (s > 0.0 && s.is_finite()).then_some(Self::Smooth { points, at })
    }

    pub fn length(&self) -> f64 {
        match self {
            Self::Line { a, b } => dist(*a, *b),
            Self::Arc { radius, sweep, .. } => radius * sweep.abs(),
            Self::Smooth { at, .. } => at.last().copied().unwrap_or(0.0),
        }
    }

    /// The segment of a smooth curve that holds length `s`, and the share
    /// of the segment before it.
    fn piece(at: &[f64], s: f64) -> (usize, f64) {
        let n = at.len();
        if n < 2 {
            return (0, 0.0);
        }
        let i = at.partition_point(|&x| x <= s).clamp(1, n - 1) - 1;
        let d = at[i + 1] - at[i];
        let f = if d > 0.0 { (s - at[i]) / d } else { 0.0 };
        (i, f.clamp(0.0, 1.0))
    }

    pub fn point(&self, t: f64) -> P2 {
        match self {
            Self::Line { a, b } => add(*a, scale(sub(*b, *a), t)),
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                let w = start + t * sweep;
                [centre[0] + radius * w.cos(), centre[1] + radius * w.sin()]
            }
            Self::Smooth { points, at } => {
                let (i, f) = Self::piece(at, t * self.length());
                match (points.get(i), points.get(i + 1)) {
                    (Some(&p), Some(&q)) => add(p, scale(sub(q, p), f)),
                    (Some(&p), None) => p,
                    _ => [0.0, 0.0],
                }
            }
        }
    }

    pub fn start(&self) -> P2 {
        match self {
            Self::Line { a, .. } => *a,
            Self::Smooth { points, .. } => points.first().copied().unwrap_or([0.0, 0.0]),
            Self::Arc { .. } => self.point(0.0),
        }
    }

    pub fn end(&self) -> P2 {
        match self {
            Self::Line { b, .. } => *b,
            Self::Smooth { points, .. } => points.last().copied().unwrap_or([0.0, 0.0]),
            Self::Arc { .. } => self.point(1.0),
        }
    }

    /// The direction of a smooth curve at its point i: along the chord
    /// between its neighbours.
    fn vertex_tangent(points: &[P2], i: usize) -> P2 {
        let n = points.len();
        let a = points[i.saturating_sub(1)];
        let b = points[(i + 1).min(n - 1)];
        unit(sub(b, a))
    }

    /// The signed curvature of a smooth curve at its point i (the circle
    /// through the point and its neighbours); zero at the two ends.
    fn vertex_curvature(points: &[P2], i: usize) -> f64 {
        if i == 0 || i + 1 >= points.len() {
            return 0.0;
        }
        let (a, b, c) = (points[i - 1], points[i], points[i + 1]);
        let (u, v, w) = (sub(b, a), sub(c, b), sub(c, a));
        let d = norm(u) * norm(v) * norm(w);
        if d > 0.0 { 2.0 * cross(u, v) / d } else { 0.0 }
    }

    /// The unit direction of travel.
    pub fn tangent(&self, t: f64) -> P2 {
        match self {
            Self::Line { a, b } => unit(sub(*b, *a)),
            Self::Arc { start, sweep, .. } => {
                let w = start + t * sweep;
                let s = sweep.signum();
                [-s * w.sin(), s * w.cos()]
            }
            Self::Smooth { points, at } => {
                let (i, f) = Self::piece(at, t * self.length());
                if points.len() < 2 {
                    return [1.0, 0.0];
                }
                let j = (i + 1).min(points.len() - 1);
                let (u, v) = (
                    Self::vertex_tangent(points, i),
                    Self::vertex_tangent(points, j),
                );
                let d = unit(add(scale(u, 1.0 - f), scale(v, f)));
                if norm(d) > 0.0 { d } else { u }
            }
        }
    }

    /// The signed curvature: positive where the curve turns left.
    pub fn curvature(&self, t: f64) -> f64 {
        match self {
            Self::Line { .. } => 0.0,
            Self::Arc { radius, sweep, .. } => sweep.signum() / radius,
            Self::Smooth { points, at } => {
                let (i, f) = Self::piece(at, t * self.length());
                if points.len() < 3 {
                    return 0.0;
                }
                let j = (i + 1).min(points.len() - 1);
                // the ends take the curvature next to them
                let k = |v: usize| Self::vertex_curvature(points, v.clamp(1, points.len() - 2));
                k(i) * (1.0 - f) + k(j) * f
            }
        }
    }

    /// The same curve travelled the other way.
    pub fn reversed(&self) -> Self {
        match self {
            Self::Line { a, b } => Self::Line { a: *b, b: *a },
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Self::Arc {
                centre: *centre,
                radius: *radius,
                start: start + sweep,
                sweep: -sweep,
            },
            Self::Smooth { points, at } => {
                let total = at.last().copied().unwrap_or(0.0);
                Self::Smooth {
                    points: points.iter().rev().copied().collect(),
                    at: at.iter().rev().map(|s| total - s).collect(),
                }
            }
        }
    }

    /// The part between the parameters t0 < t1.
    pub fn between(&self, t0: f64, t1: f64) -> Self {
        match self {
            Self::Line { .. } => Self::Line {
                a: self.point(t0),
                b: self.point(t1),
            },
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Self::Arc {
                centre: *centre,
                radius: *radius,
                start: start + t0 * sweep,
                sweep: (t1 - t0) * sweep,
            },
            Self::Smooth { points, at } => {
                let total = self.length();
                let (s0, s1) = (t0 * total, t1 * total);
                let mut p = vec![self.point(t0)];
                for (q, &s) in points.iter().zip(at) {
                    if s > s0 && s < s1 {
                        p.push(*q);
                    }
                }
                p.push(self.point(t1));
                Self::smooth(p).unwrap_or_else(|| Self::Line {
                    a: self.point(t0),
                    b: self.point(t1),
                })
            }
        }
    }

    /// Parameters, from 0 to 1, whose chords stay within `deviation` of the
    /// curve and are no longer than `longest`.
    pub fn sample(&self, deviation: f64, longest: f64) -> Vec<f64> {
        let length = self.length();
        let mut n = if longest > 0.0 {
            (length / longest).ceil().max(1.0)
        } else {
            1.0
        };
        match self {
            Self::Line { .. } => {}
            Self::Arc { radius, sweep, .. } => {
                // sagitta r (1 - cos(w/2)) within the deviation
                let c = (1.0 - deviation / radius).clamp(-1.0, 1.0);
                let step = (2.0 * c.acos()).max(1e-3);
                n = n.max((sweep.abs() / step).ceil());
            }
            Self::Smooth { at, .. } => {
                let mut t: Vec<f64> = vec![0.0];
                for &s in at.iter().skip(1) {
                    let from = t.last().copied().unwrap_or(0.0) * length;
                    let pieces = if longest > 0.0 {
                        ((s - from) / longest).ceil().max(1.0) as usize
                    } else {
                        1
                    };
                    for k in 1..=pieces {
                        t.push((from + (s - from) * k as f64 / pieces as f64) / length);
                    }
                }
                if let Some(last) = t.last_mut() {
                    *last = 1.0;
                }
                return t;
            }
        }
        let n = n.min(1e7) as usize;
        (0..=n).map(|k| k as f64 / n as f64).collect()
    }

    /// The curve after a map of the plane that keeps shapes (a shift, a
    /// turn, a mirror image or an even scale): `map` moves a point.
    pub fn mapped(&self, map: &dyn Fn(P2) -> P2) -> Self {
        match self {
            Self::Line { a, b } => Self::Line {
                a: map(*a),
                b: map(*b),
            },
            Self::Arc { centre, sweep, .. } => {
                let (c, a, m) = (map(*centre), map(self.start()), map(self.point(0.5)));
                let radius = dist(c, a);
                let start = (a[1] - c[1]).atan2(a[0] - c[0]);
                // a mirror image turns the other way: the middle point says
                let side = cross(sub(a, c), sub(m, c));
                let sweep = if side >= 0.0 {
                    sweep.abs()
                } else {
                    -sweep.abs()
                };
                Self::Arc {
                    centre: c,
                    radius,
                    start,
                    sweep,
                }
            }
            Self::Smooth { points, .. } => {
                let p: Vec<P2> = points.iter().map(|&q| map(q)).collect();
                let (a, b) = (map(self.start()), map(self.end()));
                Self::smooth(p).unwrap_or(Self::Line { a, b })
            }
        }
    }

    /// The largest distance of `p` from the curve, measured on a fine
    /// sampling (for reports).
    pub fn distance(&self, p: P2) -> f64 {
        match self {
            Self::Line { a, b } => segment_distance(p, *a, *b),
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                let w = (p[1] - centre[1]).atan2(p[0] - centre[0]);
                let tau = std::f64::consts::TAU;
                let along = if *sweep >= 0.0 {
                    (w - start).rem_euclid(tau)
                } else {
                    (start - w).rem_euclid(tau)
                };
                if along <= sweep.abs() {
                    (dist(p, *centre) - radius).abs()
                } else {
                    dist(p, self.start()).min(dist(p, self.end()))
                }
            }
            Self::Smooth { points, .. } => points
                .windows(2)
                .map(|w| segment_distance(p, w[0], w[1]))
                .fold(f64::INFINITY, f64::min),
        }
    }
}

/// The distance of p from the segment a-b.
pub fn segment_distance(p: P2, a: P2, b: P2) -> f64 {
    let d = sub(b, a);
    let l2 = dot(d, d);
    let t = if l2 > 0.0 {
        (dot(sub(p, a), d) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    dist(p, add(a, scale(d, t)))
}
