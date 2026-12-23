//! Exact CAD geometry: the surfaces and curves of a B-rep, and the closest
//! point of each to a point (STP-07, BS-07).
//!
//! **Analytic surfaces** (plane, cylinder, cone, sphere, torus) are kept in
//! their own form with a right-handed frame (origin, x, y, z = axis), as
//! STEP defines them (ISO 10303-42 `elementary_surface`), and their closest
//! points are closed forms: the radial direction for the cylinder and
//! sphere, the nearest point of the generator line in the meridian
//! half-plane for the cone, the nearest point of the tube circle for the
//! torus.
//!
//! **Free-form surfaces and all edge curves** are rational B-splines
//! (NURBS). Points and derivatives come from the B-spline basis functions
//! and their derivatives (Piegl and Tiller, *The NURBS Book*, 2nd ed., 1997,
//! algorithms A2.1 FindSpan and A2.3 DersBasisFuns), the rational ones by
//! the quotient rule on the homogeneous form (ibid. 4.2, 4.5). The closest
//! point ("point inversion", ibid. 6.1) starts from the nearest of a grid
//! of samples (a few per knot span) and runs Newton steps on
//! f(u) = C′(u)·(C(u) − p) = 0 for a curve, and on
//! (S − p)·S_u = 0, (S − p)·S_v = 0 for a surface, clamped to the parameter
//! domain (wrapped for a closed direction).
//!
//! Written from the cited book and the STEP schema (clean room, LIC-03).

// The basis-function algorithms index several arrays by the same span
// offsets, as the book writes them.
#![allow(clippy::needless_range_loop)]

use crate::Vec3;

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// A right-handed orthonormal frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub origin: Vec3,
    pub x: Vec3,
    pub y: Vec3,
    pub z: Vec3,
}

impl Frame {
    /// The frame of a STEP placement: z the axis, x the reference direction
    /// made normal to z, y = z × x. `None` for a degenerate placement.
    pub fn from_axes(origin: Vec3, axis: Vec3, reference: Vec3) -> Option<Self> {
        let z = unit(axis)?;
        let x = unit(reference - z * reference.dot(z)).or_else(|| {
            let a = if z.x.abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            unit(a - z * a.dot(z))
        })?;
        Some(Self {
            origin,
            x,
            y: z.cross(x),
            z,
        })
    }

    /// Local coordinates of `p`.
    pub fn local(&self, p: Vec3) -> Vec3 {
        let d = p - self.origin;
        Vec3::new(d.dot(self.x), d.dot(self.y), d.dot(self.z))
    }

    /// The point of local coordinates `l`.
    pub fn global(&self, l: Vec3) -> Vec3 {
        self.origin + self.x * l.x + self.y * l.y + self.z * l.z
    }

    /// A direction in local coordinates to global.
    pub fn direction(&self, l: Vec3) -> Vec3 {
        self.x * l.x + self.y * l.y + self.z * l.z
    }
}

/// A rigid motion with a uniform scale: x ↦ s R x + t (an assembly
/// placement, then the unit conversion).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    /// Rows of the rotation.
    pub rotation: [Vec3; 3],
    pub translation: Vec3,
    pub scale: f64,
}

impl Placement {
    pub const IDENTITY: Self = Self {
        rotation: [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        translation: Vec3::ZERO,
        scale: 1.0,
    };

    pub fn point(&self, p: Vec3) -> Vec3 {
        self.vector(p) + self.translation
    }

    /// A vector, rotated and scaled.
    pub fn vector(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.rotation[0].dot(v),
            self.rotation[1].dot(v),
            self.rotation[2].dot(v),
        ) * self.scale
    }

    /// A direction, rotated only.
    pub fn direction(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.rotation[0].dot(v),
            self.rotation[1].dot(v),
            self.rotation[2].dot(v),
        )
    }

    /// `self` after `inner` (x ↦ self(inner(x))).
    pub fn after(&self, inner: &Self) -> Self {
        let col = |j: usize| {
            Vec3::new(
                inner.rotation[0].dot(e(j)),
                inner.rotation[1].dot(e(j)),
                inner.rotation[2].dot(e(j)),
            )
        };
        let cols = [
            self.direction(col(0)),
            self.direction(col(1)),
            self.direction(col(2)),
        ];
        let rotation = [
            Vec3::new(cols[0].x, cols[1].x, cols[2].x),
            Vec3::new(cols[0].y, cols[1].y, cols[2].y),
            Vec3::new(cols[0].z, cols[1].z, cols[2].z),
        ];
        Self {
            rotation,
            translation: self.point(inner.translation),
            scale: self.scale * inner.scale,
        }
    }

    fn frame(&self, f: &Frame) -> Frame {
        Frame {
            origin: self.point(f.origin),
            x: self.direction(f.x),
            y: self.direction(f.y),
            z: self.direction(f.z),
        }
    }
}

fn e(j: usize) -> Vec3 {
    match j {
        0 => Vec3::new(1.0, 0.0, 0.0),
        1 => Vec3::new(0.0, 1.0, 0.0),
        _ => Vec3::new(0.0, 0.0, 1.0),
    }
}

// ------------------------------------------------------------------ basis

/// The knot span index of `u` for `n + 1` control points of degree `p`
/// (A2.1): the span i with knots[i] ≤ u < knots[i + 1], the last one at the
/// end of the domain.
fn find_span(n: usize, p: usize, u: f64, knots: &[f64]) -> usize {
    if u >= knots[n + 1] {
        return n;
    }
    if u <= knots[p] {
        return p;
    }
    let (mut lo, mut hi) = (p, n + 1);
    let mut mid = (lo + hi) / 2;
    while u < knots[mid] || u >= knots[mid + 1] {
        if u < knots[mid] {
            hi = mid;
        } else {
            lo = mid;
        }
        mid = (lo + hi) / 2;
    }
    mid
}

/// Degrees whose basis functions are evaluated without heap memory.
const STACK_DEGREE: usize = 15;

/// The non-zero basis functions at a parameter and their first two
/// derivatives ([`basis_ders`]): `at(k, j)` is the k-th derivative of
/// N_{i−p+j,p}.
struct Basis {
    stride: usize,
    values: BasisValues,
}

// the stack variant is the point: no heap memory per evaluation
#[allow(clippy::large_enum_variant)]
enum BasisValues {
    Stack([f64; 3 * (STACK_DEGREE + 1)]),
    Heap(Vec<f64>),
}

impl Basis {
    #[inline]
    fn at(&self, k: usize, j: usize) -> f64 {
        match &self.values {
            BasisValues::Stack(v) => v[k * self.stride + j],
            BasisValues::Heap(v) => v[k * self.stride + j],
        }
    }
}

/// The non-zero basis functions at `u` in span `i` of degree `p` and their
/// first two derivatives (A2.3); on the stack up to [`STACK_DEGREE`].
fn basis_ders(i: usize, u: f64, p: usize, knots: &[f64]) -> Basis {
    let n = p + 1;
    if p <= STACK_DEGREE {
        const M: usize = STACK_DEGREE + 1;
        let mut ndu = [0.0; M * M];
        let mut left = [0.0; M];
        let mut right = [0.0; M];
        let mut a = [0.0; 2 * M];
        let mut ders = [0.0; 3 * M];
        basis_ders_in(
            i,
            u,
            p,
            knots,
            &mut ndu[..n * n],
            &mut left[..n],
            &mut right[..n],
            &mut a[..2 * n],
            &mut ders[..3 * n],
        );
        Basis {
            stride: n,
            values: BasisValues::Stack(ders),
        }
    } else {
        let mut ndu = vec![0.0; n * n];
        let mut left = vec![0.0; n];
        let mut right = vec![0.0; n];
        let mut a = vec![0.0; 2 * n];
        let mut ders = vec![0.0; 3 * n];
        basis_ders_in(
            i, u, p, knots, &mut ndu, &mut left, &mut right, &mut a, &mut ders,
        );
        Basis {
            stride: n,
            values: BasisValues::Heap(ders),
        }
    }
}

/// [`basis_ders`] in buffers of `p + 1` columns (row-major): `ndu` p + 1
/// rows, `a` two, `ders` three (cleared here).
#[allow(clippy::too_many_arguments)]
fn basis_ders_in(
    i: usize,
    u: f64,
    p: usize,
    knots: &[f64],
    ndu: &mut [f64],
    left: &mut [f64],
    right: &mut [f64],
    a: &mut [f64],
    ders: &mut [f64],
) {
    let w = p + 1;
    // derivatives above the degree vanish
    let d = 2.min(p);
    ders.fill(0.0);
    ndu[0] = 1.0;
    for j in 1..=p {
        left[j] = u - knots[i + 1 - j];
        right[j] = knots[i + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            ndu[j * w + r] = right[r + 1] + left[j - r];
            let temp = if ndu[j * w + r] != 0.0 {
                ndu[r * w + j - 1] / ndu[j * w + r]
            } else {
                0.0
            };
            ndu[r * w + j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j * w + j] = saved;
    }
    for j in 0..=p {
        ders[j] = ndu[j * w + p];
    }
    for r in 0..=p {
        let (mut s1, mut s2) = (0usize, 1usize);
        a[0] = 1.0;
        for k in 1..=d {
            let mut dd = 0.0;
            let rk = r as isize - k as isize;
            let pk = p as isize - k as isize;
            if r >= k {
                let den = ndu[(pk + 1) as usize * w + rk as usize];
                a[s2 * w] = if den != 0.0 { a[s1 * w] / den } else { 0.0 };
                dd = a[s2 * w] * ndu[rk as usize * w + pk as usize];
            }
            let j1 = if rk >= -1 { 1 } else { (-rk) as usize };
            let j2 = if (r as isize - 1) <= pk { k - 1 } else { p - r };
            for j in j1..=j2 {
                let col = (rk + j as isize) as usize;
                let den = ndu[(pk + 1) as usize * w + col];
                a[s2 * w + j] = if den != 0.0 {
                    (a[s1 * w + j] - a[s1 * w + j - 1]) / den
                } else {
                    0.0
                };
                dd += a[s2 * w + j] * ndu[col * w + pk as usize];
            }
            if r as isize <= pk {
                let den = ndu[(pk + 1) as usize * w + r];
                a[s2 * w + k] = if den != 0.0 {
                    -a[s1 * w + k - 1] / den
                } else {
                    0.0
                };
                dd += a[s2 * w + k] * ndu[r * w + pk as usize];
            }
            ders[k * w + r] = dd;
            std::mem::swap(&mut s1, &mut s2);
        }
    }
    // the derivatives carry the factors p, p(p − 1) (A2.3)
    let mut f = p as f64;
    for k in 1..=d {
        for v in &mut ders[k * w..(k + 1) * w] {
            *v *= f;
        }
        f *= p as f64 - k as f64;
    }
}

/// Homogeneous point (w x, w y, w z, w).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct H {
    v: Vec3,
    w: f64,
}

impl H {
    fn add(self, o: H, s: f64) -> H {
        H {
            v: self.v + o.v * s,
            w: self.w + o.w * s,
        }
    }
}

// ------------------------------------------------------------------ curves

/// A rational B-spline curve.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsCurve {
    pub degree: usize,
    /// Control points and weights.
    pub points: Vec<Vec3>,
    pub weights: Vec<f64>,
    /// The full (expanded) knot vector, `points.len() + degree + 1` long.
    pub knots: Vec<f64>,
}

/// The closest point of a curve.
#[derive(Clone, Copy, Debug)]
pub struct CurvePoint {
    pub point: Vec3,
    pub tangent: Vec3,
    pub parameter: f64,
    /// At the start or the end of the curve.
    pub at_end: bool,
}

impl NurbsCurve {
    /// `None` when the counts do not fit or a value is not finite.
    pub fn new(
        degree: usize,
        points: Vec<Vec3>,
        weights: Vec<f64>,
        knots: Vec<f64>,
    ) -> Option<Self> {
        let ok = degree >= 1
            && points.len() > degree
            && weights.len() == points.len()
            && knots.len() == points.len() + degree + 1
            && points.iter().all(|p| p.is_finite())
            && weights.iter().all(|w| w.is_finite() && *w > 0.0)
            && knots.iter().all(|k| k.is_finite())
            && knots.windows(2).all(|w| w[0] <= w[1])
            && knots[degree] < knots[points.len()];
        ok.then_some(Self {
            degree,
            points,
            weights,
            knots,
        })
    }

    /// The parameter domain.
    pub fn domain(&self) -> (f64, f64) {
        (self.knots[self.degree], self.knots[self.points.len()])
    }

    /// The point and first two derivatives at `u`.
    pub fn eval(&self, u: f64) -> (Vec3, Vec3, Vec3) {
        let p = self.degree;
        let n = self.points.len() - 1;
        let (a, b) = self.domain();
        let u = u.clamp(a, b);
        let span = find_span(n, p, u, &self.knots);
        let ders = basis_ders(span, u, p, &self.knots);
        let mut h = [H::default(); 3];
        for (k, hk) in h.iter_mut().enumerate() {
            for j in 0..=p {
                let i = span - p + j;
                let w = self.weights[i];
                *hk = hk.add(
                    H {
                        v: self.points[i] * w,
                        w,
                    },
                    ders.at(k, j),
                );
            }
        }
        rational3(h)
    }

    pub fn point(&self, u: f64) -> Vec3 {
        self.eval(u).0
    }

    /// The closest point of the curve to `q`.
    pub fn closest(&self, q: Vec3) -> CurvePoint {
        let (a, b) = self.domain();
        let spans = self.knots.windows(2).filter(|w| w[1] > w[0]).count().max(1);
        let samples = (spans * 8).clamp(16, 4096);
        let mut best = (a, f64::INFINITY);
        for k in 0..=samples {
            let u = a + (b - a) * k as f64 / samples as f64;
            let d = (self.point(u) - q).length();
            if d < best.1 {
                best = (u, d);
            }
        }
        // A closed curve (a full circle) has its two ends at one point: the
        // nearest sample there may be either end, and Newton from it must go
        // on through the seam rather than stop at the clamp.
        let size = self
            .points
            .iter()
            .fold(0.0f64, |m, p| m.max((*p - self.points[0]).length()));
        let closed = (self.point(a) - self.point(b)).length() <= 1e-9 * size.max(f64::MIN_POSITIVE);
        let mut u = best.0;
        for _ in 0..40 {
            let (c, d1, d2) = self.eval(u);
            let r = c - q;
            let f = d1.dot(r);
            let df = d2.dot(r) + d1.dot(d1);
            if df <= 0.0 || !df.is_finite() {
                break;
            }
            let step = u - f / df;
            let next = if closed && step < a {
                step + (b - a)
            } else if closed && step > b {
                step - (b - a)
            } else {
                step.clamp(a, b)
            };
            if (next - u).abs() <= 1e-15 * (b - a).abs().max(1.0) {
                u = next;
                break;
            }
            u = next;
        }
        if (self.point(u) - q).length() > best.1 {
            u = best.0;
        }
        let (point, d1, _) = self.eval(u);
        let tangent = unit(d1).unwrap_or(Vec3::ZERO);
        let tol = 1e-12 * (b - a).abs().max(1.0);
        CurvePoint {
            point,
            tangent,
            parameter: u,
            at_end: !closed && (u <= a + tol || u >= b - tol),
        }
    }

    /// The curve after a placement.
    pub fn placed(&self, m: &Placement) -> Self {
        Self {
            points: self.points.iter().map(|p| m.point(*p)).collect(),
            ..self.clone()
        }
    }

    /// The curve with the knot `u` once more (Boehm 1980, A5.1 of Piegl
    /// and Tiller): the same points at the same parameters.
    fn with_knot(&self, u: f64) -> Self {
        let p = self.degree;
        let n = self.points.len() - 1;
        let k = find_span(n, p, u, &self.knots);
        let h = |i: usize| H {
            v: self.points[i] * self.weights[i],
            w: self.weights[i],
        };
        let mut hs: Vec<H> = Vec::with_capacity(n + 2);
        for i in 0..=n + 1 {
            hs.push(if i + p <= k {
                h(i)
            } else if i > k {
                h(i - 1)
            } else {
                let a = (u - self.knots[i]) / (self.knots[i + p] - self.knots[i]);
                H {
                    v: h(i - 1).v * (1.0 - a) + h(i).v * a,
                    w: h(i - 1).w * (1.0 - a) + h(i).w * a,
                }
            });
        }
        let mut knots = self.knots.clone();
        knots.insert(k + 1, u);
        Self {
            degree: p,
            points: hs.iter().map(|h| h.v / h.w).collect(),
            weights: hs.iter().map(|h| h.w).collect(),
            knots,
        }
    }

    /// The part of the curve between the parameters `t0` < `t1` as a curve
    /// of its own, with the same parameters. `None` where the two do not
    /// lie in the domain in that order.
    pub fn between(&self, t0: f64, t1: f64) -> Option<Self> {
        let (a, b) = self.domain();
        let near = 1e-12 * (b - a).abs().max(f64::MIN_POSITIVE);
        // a parameter next to a knot is that knot
        let snap = |t: f64| {
            self.knots
                .iter()
                .copied()
                .find(|k| (k - t).abs() <= near)
                .unwrap_or(t)
        };
        let (t0, t1) = (snap(t0.clamp(a, b)), snap(t1.clamp(a, b)));
        if t0 >= t1 || !t0.is_finite() || !t1.is_finite() {
            return None;
        }
        let p = self.degree;
        let mut c = self.clone();
        for t in [t0, t1] {
            // the ends of the domain are full already
            if t == a || t == b {
                continue;
            }
            let have = c.knots.iter().filter(|k| **k == t).count();
            for _ in have..p {
                c = c.with_knot(t);
            }
        }
        let j0 = c.knots.iter().rposition(|k| *k == t0)?;
        let j1 = c.knots.iter().position(|k| *k == t1)?;
        if j0 < p || j1 <= j0 || j1 + p > c.knots.len() {
            return None;
        }
        let mut knots = vec![t0];
        knots.extend_from_slice(&c.knots[j0 + 1 - p..j1 + p]);
        knots.push(t1);
        Self::new(
            p,
            c.points[j0 - p..j1].to_vec(),
            c.weights[j0 - p..j1].to_vec(),
            knots,
        )
    }
}

/// Point and two derivatives of a rational curve from its homogeneous ones
/// (quotient rule).
fn rational3(h: [H; 3]) -> (Vec3, Vec3, Vec3) {
    let w = h[0].w;
    let c = h[0].v / w;
    let d1 = (h[1].v - c * h[1].w) / w;
    let d2 = (h[2].v - d1 * (2.0 * h[1].w) - c * h[2].w) / w;
    (c, d1, d2)
}

// ------------------------------------------------------------------ surfaces

/// A rational B-spline surface; control points indexed `[u][v]` as
/// `points[i * count_v + j]`.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsSurface {
    pub degree_u: usize,
    pub degree_v: usize,
    pub count_u: usize,
    pub count_v: usize,
    pub points: Vec<Vec3>,
    pub weights: Vec<f64>,
    pub knots_u: Vec<f64>,
    pub knots_v: Vec<f64>,
    /// Whether the surface closes in u and in v (both ends of the
    /// parameter meet: a swept circle, a revolved profile), found once.
    closed: [bool; 2],
}

impl NurbsSurface {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        degree_u: usize,
        degree_v: usize,
        count_u: usize,
        count_v: usize,
        points: Vec<Vec3>,
        weights: Vec<f64>,
        knots_u: Vec<f64>,
        knots_v: Vec<f64>,
    ) -> Option<Self> {
        let ok = degree_u >= 1
            && degree_v >= 1
            && count_u > degree_u
            && count_v > degree_v
            && points.len() == count_u * count_v
            && weights.len() == points.len()
            && knots_u.len() == count_u + degree_u + 1
            && knots_v.len() == count_v + degree_v + 1
            && points.iter().all(|p| p.is_finite())
            && weights.iter().all(|w| w.is_finite() && *w > 0.0)
            && knots_u.windows(2).all(|w| w[0] <= w[1])
            && knots_v.windows(2).all(|w| w[0] <= w[1])
            && knots_u[degree_u] < knots_u[count_u]
            && knots_v[degree_v] < knots_v[count_v];
        if !ok {
            return None;
        }
        let mut out = Self {
            degree_u,
            degree_v,
            count_u,
            count_v,
            points,
            weights,
            knots_u,
            knots_v,
            closed: [false; 2],
        };
        let ((u0, u1), (v0, v1)) = out.domain();
        let size = out
            .points
            .iter()
            .fold(0.0f64, |m, p| m.max((*p - out.points[0]).length()))
            .max(f64::MIN_POSITIVE);
        let closed_u = [0.0, 0.5, 1.0].iter().all(|f| {
            let v = v0 + (v1 - v0) * f;
            (out.eval(u0, v)[0] - out.eval(u1, v)[0]).length() <= 1e-9 * size
        });
        let closed_v = [0.0, 0.5, 1.0].iter().all(|f| {
            let u = u0 + (u1 - u0) * f;
            (out.eval(u, v0)[0] - out.eval(u, v1)[0]).length() <= 1e-9 * size
        });
        out.closed = [closed_u, closed_v];
        Some(out)
    }

    pub fn domain(&self) -> ((f64, f64), (f64, f64)) {
        (
            (self.knots_u[self.degree_u], self.knots_u[self.count_u]),
            (self.knots_v[self.degree_v], self.knots_v[self.count_v]),
        )
    }

    /// Point, S_u, S_v, S_uu, S_uv, S_vv at (u, v).
    pub fn eval(&self, u: f64, v: f64) -> [Vec3; 6] {
        let ((u0, u1), (v0, v1)) = self.domain();
        let (u, v) = (u.clamp(u0, u1), v.clamp(v0, v1));
        let (p, q) = (self.degree_u, self.degree_v);
        let su = find_span(self.count_u - 1, p, u, &self.knots_u);
        let sv = find_span(self.count_v - 1, q, v, &self.knots_v);
        let nu = basis_ders(su, u, p, &self.knots_u);
        let nv = basis_ders(sv, v, q, &self.knots_v);
        // homogeneous derivatives (k, l) for k + l ≤ 2
        let mut h = [[H::default(); 3]; 3];
        for (k, row) in h.iter_mut().enumerate() {
            for (l, hkl) in row.iter_mut().enumerate().take(3 - k) {
                for a in 0..=p {
                    let i = su - p + a;
                    for b in 0..=q {
                        let j = sv - q + b;
                        let idx = i * self.count_v + j;
                        let w = self.weights[idx];
                        *hkl = hkl.add(
                            H {
                                v: self.points[idx] * w,
                                w,
                            },
                            nu.at(k, a) * nv.at(l, b),
                        );
                    }
                }
            }
        }
        let w = h[0][0].w;
        let s = h[0][0].v / w;
        let su_ = (h[1][0].v - s * h[1][0].w) / w;
        let sv_ = (h[0][1].v - s * h[0][1].w) / w;
        let suu = (h[2][0].v - su_ * (2.0 * h[1][0].w) - s * h[2][0].w) / w;
        let svv = (h[0][2].v - sv_ * (2.0 * h[0][1].w) - s * h[0][2].w) / w;
        let suv = (h[1][1].v - su_ * h[0][1].w - sv_ * h[1][0].w - s * h[1][1].w) / w;
        [s, su_, sv_, suu, suv, svv]
    }

    /// Parameters brought into the domain along a closed direction: a
    /// loop that runs once round a closed surface is unwrapped to
    /// parameters a period on (see `trimmed`), where the evaluation would
    /// clamp them to the seam.
    pub fn within(&self, u: f64, v: f64) -> (f64, f64) {
        let ((u0, u1), (v0, v1)) = self.domain();
        let turn = |x: f64, lo: f64, hi: f64, closed: bool| {
            if closed && hi > lo && (x < lo || x > hi) {
                lo + (x - lo).rem_euclid(hi - lo)
            } else {
                x
            }
        };
        (
            turn(u, u0, u1, self.closed[0]),
            turn(v, v0, v1, self.closed[1]),
        )
    }

    /// The closest point of the surface to `q` and the unit normal there
    /// (S_u × S_v), with the parameters.
    pub fn closest(&self, q: Vec3, hint: Option<(f64, f64)>) -> Option<(Vec3, Vec3, (f64, f64))> {
        let ((u0, u1), (v0, v1)) = self.domain();
        let hint = hint.map(|(u, v)| self.within(u, v));
        let mut best = (u0, v0, f64::INFINITY);
        // the evaluation at the best start, for Newton's first step and the
        // fallback (evaluated once)
        let mut at_best = None;
        let mut consider = |u: f64, v: f64| {
            let e = self.eval(u, v);
            let d = (e[0] - q).length();
            if d < best.2 {
                best = (u, v, d);
                at_best = Some(e);
            }
        };
        if let Some((u, v)) = hint {
            consider(u, v);
        }
        let spans_u = self
            .knots_u
            .windows(2)
            .filter(|w| w[1] > w[0])
            .count()
            .max(1);
        let spans_v = self
            .knots_v
            .windows(2)
            .filter(|w| w[1] > w[0])
            .count()
            .max(1);
        let (mu, mv) = ((spans_u * 4).clamp(8, 64), (spans_v * 4).clamp(8, 64));
        if hint.is_none() {
            for a in 0..=mu {
                for b in 0..=mv {
                    consider(
                        u0 + (u1 - u0) * a as f64 / mu as f64,
                        v0 + (v1 - v0) * b as f64 / mv as f64,
                    );
                }
            }
        }
        let (mut u, mut v, mut e) = self.descend(q, (best.0, best.1), at_best);
        if (e[0] - q).length() > best.2 {
            u = best.0;
            v = best.1;
            e = at_best.unwrap_or_else(|| self.eval(u, v));
        }
        // A surface that closes on itself along a part of its border only
        // (a loft from a circle to an open profile): the way down that ends
        // there may go on from the other end of the parameter.
        for (i, (lo, hi)) in [(u0, u1), (v0, v1)].into_iter().enumerate() {
            let at = [u, v][i];
            if self.closed[i] || (at != lo && at != hi) {
                continue;
            }
            let mut other = [u, v];
            other[i] = if at == lo { hi } else { lo };
            let there = self.eval(other[0], other[1]);
            let d = (e[0] - q).length();
            if (there[0] - e[0]).length() <= 1e-6 * d {
                let (a, b, f) = self.descend(q, (other[0], other[1]), Some(there));
                if (f[0] - q).length() < (1.0 - 1e-6) * d {
                    (u, v, e) = (a, b, f);
                }
            }
        }
        let [s, su, sv, ..] = e;
        let n = self.normal(u, v, su, sv)?;
        Some((s, n, (u, v)))
    }

    /// Newton's method for the closest point to `q` from the parameters
    /// `from` (whose evaluation is `start`, if it is known): the parameters
    /// it ends at and the evaluation there.
    fn descend(
        &self,
        q: Vec3,
        from: (f64, f64),
        mut start: Option<[Vec3; 6]>,
    ) -> (f64, f64, [Vec3; 6]) {
        let ((u0, u1), (v0, v1)) = self.domain();
        // A surface closed in u or v (a swept circle, a revolved profile)
        // has its seam where both ends of that parameter meet: Newton goes
        // on through the seam rather than stop at the clamp.
        let [closed_u, closed_v] = self.closed;
        let step = |x: f64, lo: f64, hi: f64, closed: bool| {
            if closed && x < lo {
                x + (hi - lo)
            } else if closed && x > hi {
                x - (hi - lo)
            } else {
                x.clamp(lo, hi)
            }
        };
        let (mut u, mut v) = from;
        for _ in 0..50 {
            let [s, su, sv, suu, suv, svv] = start.take().unwrap_or_else(|| self.eval(u, v));
            let r = s - q;
            let (f, g) = (r.dot(su), r.dot(sv));
            let j11 = su.dot(su) + r.dot(suu);
            let j12 = su.dot(sv) + r.dot(suv);
            let j22 = sv.dot(sv) + r.dot(svv);
            let det = j11 * j22 - j12 * j12;
            let (du, dv) = if det.abs() > 1e-300 && j11 > 0.0 && det > 0.0 {
                ((j22 * f - j12 * g) / det, (j11 * g - j12 * f) / det)
            } else {
                // Gauss–Newton step where the Hessian is not positive
                let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
                let det = a * c - b * b;
                if det.abs() <= 1e-300 {
                    break;
                }
                ((c * f - b * g) / det, (a * g - b * f) / det)
            };
            let (nu, nv) = (
                step(u - du, u0, u1, closed_u),
                step(v - dv, v0, v1, closed_v),
            );
            let moved =
                wrapped(nu - u, u1 - u0, closed_u).abs() + wrapped(nv - v, v1 - v0, closed_v).abs();
            u = nu;
            v = nv;
            if moved <= 1e-15 * ((u1 - u0).abs() + (v1 - v0).abs()).max(1.0) {
                break;
            }
        }
        (u, v, self.eval(u, v))
    }

    /// The unit normal at (u, v) from the derivatives `su` and `sv` there.
    /// Where S_u × S_v is zero (a row of control points that is one point,
    /// the tip of a rounded cap) it is the normal a little towards the
    /// middle of the domain, which the surface's normal tends to.
    fn normal(&self, u: f64, v: f64, su: Vec3, sv: Vec3) -> Option<Vec3> {
        let n = su.cross(sv);
        if n.length() > 1e-12 * (su.dot(su) + sv.dot(sv)) {
            return unit(n);
        }
        let ((u0, u1), (v0, v1)) = self.domain();
        let to = |x: f64, a: f64, b: f64| x + (0.5 * (a + b) - x) * 1e-5;
        let [_, du, dv, ..] = self.eval(to(u, u0, u1), to(v, v0, v1));
        unit(du.cross(dv)).or_else(|| unit(n))
    }

    pub fn placed(&self, m: &Placement) -> Self {
        Self {
            points: self.points.iter().map(|p| m.point(*p)).collect(),
            ..self.clone()
        }
    }
}

/// A parameter change `d`, taken the short way round when the parameter
/// wraps with `period`.
fn wrapped(d: f64, period: f64, closed: bool) -> f64 {
    if closed && d.abs() > 0.5 * period {
        d - period.copysign(d)
    } else {
        d
    }
}

/// An exact CAD surface.
#[derive(Clone, Debug, PartialEq)]
pub enum CadSurface {
    Plane {
        frame: Frame,
    },
    /// The cylinder of `radius` about the frame's z axis.
    Cylinder {
        frame: Frame,
        radius: f64,
    },
    /// The cone about the frame's z axis with `radius` at z = 0 and the
    /// half angle `semi_angle` (radians): radius + z tan(semi_angle).
    Cone {
        frame: Frame,
        radius: f64,
        semi_angle: f64,
    },
    Sphere {
        frame: Frame,
        radius: f64,
    },
    /// The torus about the frame's z axis: the circle of radius `major` in
    /// the xy plane, swept by a circle of radius `minor`.
    Torus {
        frame: Frame,
        major: f64,
        minor: f64,
    },
    Nurbs(Box<NurbsSurface>),
}

impl CadSurface {
    /// The kind as a word (for reports and patch selection).
    pub fn kind(&self) -> &'static str {
        match self {
            Self::Plane { .. } => "plane",
            Self::Cylinder { .. } => "cylinder",
            Self::Cone { .. } => "cone",
            Self::Sphere { .. } => "sphere",
            Self::Torus { .. } => "torus",
            Self::Nurbs(_) => "bspline",
        }
    }

    /// The closest point of the surface to `p` and the unit normal there
    /// (the surface's own normal: radial outward for the cylinder, sphere,
    /// torus and cone, the frame's z for the plane, S_u × S_v for a NURBS).
    pub fn closest(&self, p: Vec3) -> Option<(Vec3, Vec3)> {
        match self {
            Self::Plane { frame } => {
                let l = frame.local(p);
                Some((p - frame.z * l.z, frame.z))
            }
            Self::Cylinder { frame, radius } => {
                let l = frame.local(p);
                let rho = l.x.hypot(l.y);
                let (cx, cy) = if rho > 0.0 {
                    (l.x / rho, l.y / rho)
                } else {
                    (1.0, 0.0)
                };
                let n = frame.direction(Vec3::new(cx, cy, 0.0));
                Some((frame.global(Vec3::new(radius * cx, radius * cy, l.z)), n))
            }
            Self::Sphere { frame, radius } => {
                let d = p - frame.origin;
                let n = unit(d).unwrap_or(frame.z);
                Some((frame.origin + n * *radius, n))
            }
            Self::Torus {
                frame,
                major,
                minor,
            } => {
                let l = frame.local(p);
                let rho = l.x.hypot(l.y);
                let (cx, cy) = if rho > 0.0 {
                    (l.x / rho, l.y / rho)
                } else {
                    (1.0, 0.0)
                };
                // in the meridian half-plane (radial, z)
                let (dr, dz) = (rho - major, l.z);
                let len = dr.hypot(dz);
                let (nr, nz) = if len > 0.0 {
                    (dr / len, dz / len)
                } else {
                    (1.0, 0.0)
                };
                let r = major + minor * nr;
                let z = minor * nz;
                let n = frame.direction(Vec3::new(nr * cx, nr * cy, nz));
                Some((frame.global(Vec3::new(r * cx, r * cy, z)), n))
            }
            Self::Cone {
                frame,
                radius,
                semi_angle,
            } => {
                let l = frame.local(p);
                let rho = l.x.hypot(l.y);
                let (cx, cy) = if rho > 0.0 {
                    (l.x / rho, l.y / rho)
                } else {
                    (1.0, 0.0)
                };
                // generator: (z, r) = (0, radius) + t (cos a, sin a)
                let (ca, sa) = (semi_angle.cos(), semi_angle.sin());
                let t = (l.z * ca + (rho - radius) * sa).max(if sa > 0.0 {
                    -radius / sa
                } else {
                    f64::NEG_INFINITY
                });
                let (z, r) = (t * ca, radius + t * sa);
                let r = r.max(0.0);
                let n = frame.direction(Vec3::new(ca * cx, ca * cy, -sa));
                Some((frame.global(Vec3::new(r * cx, r * cy, z)), n))
            }
            Self::Nurbs(s) => s.closest(p, None).map(|(q, n, _)| (q, n)),
        }
    }

    /// The surface after a placement (rotation, translation, uniform scale).
    pub fn placed(&self, m: &Placement) -> Self {
        let s = m.scale;
        match self {
            Self::Plane { frame } => Self::Plane {
                frame: m.frame(frame),
            },
            Self::Cylinder { frame, radius } => Self::Cylinder {
                frame: m.frame(frame),
                radius: radius * s,
            },
            Self::Cone {
                frame,
                radius,
                semi_angle,
            } => Self::Cone {
                frame: m.frame(frame),
                radius: radius * s,
                semi_angle: *semi_angle,
            },
            Self::Sphere { frame, radius } => Self::Sphere {
                frame: m.frame(frame),
                radius: radius * s,
            },
            Self::Torus {
                frame,
                major,
                minor,
            } => Self::Torus {
                frame: m.frame(frame),
                major: major * s,
                minor: minor * s,
            },
            Self::Nurbs(n) => Self::Nurbs(Box::new(n.placed(m))),
        }
    }
}

/// Surface parameters (STP-07). Every surface has a right-handed
/// parameterisation, S_u × S_v along the normal [`CadSurface::closest`]
/// returns: (x, y) of the frame for the plane; (angle about z, z) for the
/// cylinder; (angle, distance along the generator from the reference
/// circle) for the cone; (longitude, latitude) for the sphere; (angle
/// about z, angle about the tube circle) for the torus; (u, v) for a NURBS.
impl CadSurface {
    /// The period of each parameter (2π for the angles), `None` where open.
    pub fn periods(&self) -> [Option<f64>; 2] {
        let tau = std::f64::consts::TAU;
        match self {
            Self::Plane { .. } | Self::Nurbs(_) => [None, None],
            Self::Cylinder { .. } | Self::Cone { .. } | Self::Sphere { .. } => [Some(tau), None],
            Self::Torus { .. } => [Some(tau), Some(tau)],
        }
    }

    /// The point and unit normal at parameters (u, v).
    pub fn at(&self, u: f64, v: f64) -> Option<(Vec3, Vec3)> {
        let (cu, su) = (u.cos(), u.sin());
        match self {
            Self::Plane { frame } => Some((frame.global(Vec3::new(u, v, 0.0)), frame.z)),
            Self::Cylinder { frame, radius } => Some((
                frame.global(Vec3::new(radius * cu, radius * su, v)),
                frame.direction(Vec3::new(cu, su, 0.0)),
            )),
            Self::Cone {
                frame,
                radius,
                semi_angle,
            } => {
                let (ca, sa) = (semi_angle.cos(), semi_angle.sin());
                let r = radius + v * sa;
                Some((
                    frame.global(Vec3::new(r * cu, r * su, v * ca)),
                    frame.direction(Vec3::new(ca * cu, ca * su, -sa)),
                ))
            }
            Self::Sphere { frame, radius } => {
                let (cv, sv) = (v.cos(), v.sin());
                let n = frame.direction(Vec3::new(cv * cu, cv * su, sv));
                Some((frame.origin + n * *radius, n))
            }
            Self::Torus {
                frame,
                major,
                minor,
            } => {
                let (cv, sv) = (v.cos(), v.sin());
                let r = major + minor * cv;
                Some((
                    frame.global(Vec3::new(r * cu, r * su, minor * sv)),
                    frame.direction(Vec3::new(cv * cu, cv * su, sv)),
                ))
            }
            Self::Nurbs(s) => {
                let (u, v) = s.within(u, v);
                let [p, du, dv, ..] = s.eval(u, v);
                Some((p, s.normal(u, v, du, dv)?))
            }
        }
    }

    /// The closest point, its unit normal and its parameters; `hint`
    /// (parameters near the answer) only speeds up a NURBS. Angles are in
    /// (−π, π]; a point on an axis (or a pole) takes angle 0.
    pub fn locate(&self, p: Vec3, hint: Option<(f64, f64)>) -> Option<(Vec3, Vec3, (f64, f64))> {
        let angle = |x: f64, y: f64| {
            if x == 0.0 && y == 0.0 {
                0.0
            } else {
                y.atan2(x)
            }
        };
        let uv = match self {
            Self::Nurbs(s) => return s.closest(p, hint),
            Self::Plane { frame } => {
                let l = frame.local(p);
                (l.x, l.y)
            }
            Self::Cylinder { frame, .. } => {
                let l = frame.local(p);
                (angle(l.x, l.y), l.z)
            }
            Self::Cone {
                frame,
                radius,
                semi_angle,
            } => {
                let l = frame.local(p);
                let (ca, sa) = (semi_angle.cos(), semi_angle.sin());
                let rho = l.x.hypot(l.y);
                let t = (l.z * ca + (rho - radius) * sa).max(if sa > 0.0 {
                    -radius / sa
                } else {
                    f64::NEG_INFINITY
                });
                (angle(l.x, l.y), t)
            }
            Self::Sphere { frame, .. } => {
                let l = frame.local(p);
                (angle(l.x, l.y), angle(l.x.hypot(l.y), l.z))
            }
            Self::Torus { frame, major, .. } => {
                let l = frame.local(p);
                let rho = l.x.hypot(l.y);
                (angle(l.x, l.y), angle(rho - major, l.z))
            }
        };
        let (q, n) = self.at(uv.0, uv.1)?;
        Some((q, n, uv))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn quarter_circle() -> NurbsCurve {
        // the rational quadratic quarter circle of radius 2 in the xy plane
        let w = std::f64::consts::FRAC_1_SQRT_2;
        NurbsCurve::new(
            2,
            vec![
                Vec3::new(2.0, 0.0, 0.0),
                Vec3::new(2.0, 2.0, 0.0),
                Vec3::new(0.0, 2.0, 0.0),
            ],
            vec![1.0, w, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        )
        .unwrap()
    }

    /// Invariant: a part of a curve is the same curve between its two
    /// parameters: a rational circle of four quarter arcs (knots of
    /// multiplicity two inside) and a cubic with single knots give the same
    /// points and tangents at the same parameters to 1e-13, whether the cut
    /// falls on a knot or between two, and the part starts and ends at the
    /// cut. A part taken without the weights leaves the circle; one whose
    /// control points start one too early starts at another point.
    #[test]
    fn a_part_of_a_curve_is_the_same_curve() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let circle = NurbsCurve::new(
            2,
            [
                (1.0, 0.0),
                (1.0, 1.0),
                (0.0, 1.0),
                (-1.0, 1.0),
                (-1.0, 0.0),
                (-1.0, -1.0),
                (0.0, -1.0),
                (1.0, -1.0),
                (1.0, 0.0),
            ]
            .map(|(x, y)| Vec3::new(x, y, 0.5))
            .to_vec(),
            vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap();
        let cubic = NurbsCurve::new(
            3,
            vec![
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 2.0, 0.0),
                Vec3::new(2.0, -1.0, 1.0),
                Vec3::new(3.0, 0.5, 0.0),
                Vec3::new(4.0, 1.0, -1.0),
                Vec3::new(5.0, 0.0, 0.0),
            ],
            vec![1.0, 2.0, 0.5, 1.0, 1.5, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0],
        )
        .unwrap();
        for c in [&circle, &cubic] {
            let (a, b) = c.domain();
            let at = |x: f64| a + (b - a) * x;
            for (x0, x1) in [
                (0.0, 1.0),
                (0.1, 0.9),
                (0.25, 0.5),
                (0.3, 0.31),
                (0.0, 0.4),
                (0.6, 1.0),
            ] {
                let part = c.between(at(x0), at(x1)).unwrap();
                assert_eq!(part.domain(), (at(x0), at(x1)));
                for k in 0..=20 {
                    let t = at(x0 + (x1 - x0) * k as f64 / 20.0);
                    let (p, d, _) = c.eval(t);
                    let (q, e, _) = part.eval(t);
                    assert!((p - q).length() < 1e-13, "{x0} {x1} {t}");
                    assert!((d - e).length() < 1e-11 * d.length(), "{x0} {x1} {t}");
                }
            }
            assert!(c.between(at(0.5), at(0.5)).is_none());
            assert!(c.between(at(0.7), at(0.2)).is_none());
        }
    }

    /// Invariant: the rational quadratic quarter circle is the circle to
    /// rounding: points at radius 2 to 1e-14, the closest point of a point
    /// off the circle at its angle, tangents normal to the radius, the first
    /// derivative matching central differences; ends are flagged. Basis
    /// functions without the weights (a polynomial curve) miss the circle by
    /// 6 % of the radius; a wrong derivative order misses the differences.
    #[test]
    fn a_rational_quarter_circle_is_exact() {
        let c = quarter_circle();
        for k in 0..=100 {
            let u = k as f64 / 100.0;
            let (p, d1, _) = c.eval(u);
            assert!((p.length() - 2.0).abs() < 1e-14, "{u} {}", p.length());
            assert!(p.dot(d1).abs() < 1e-12 * d1.length());
            if k > 0 && k < 100 {
                let h = 1e-6;
                let fd = (c.point(u + h) - c.point(u - h)) / (2.0 * h);
                assert!((fd - d1).length() < 1e-6 * d1.length());
            }
        }
        for k in 1..50 {
            let a = std::f64::consts::FRAC_PI_2 * k as f64 / 50.0;
            let q = Vec3::new(3.1 * a.cos(), 3.1 * a.sin(), 0.7);
            let cp = c.closest(q);
            assert!((cp.point.y.atan2(cp.point.x) - a).abs() < 1e-10);
            assert!((cp.point.length() - 2.0).abs() < 1e-14);
            assert!(!cp.at_end);
        }
        let cp = c.closest(Vec3::new(3.0, -1.0, 0.0));
        assert!(cp.at_end && (cp.point - Vec3::new(2.0, 0.0, 0.0)).length() < 1e-14);
    }

    /// Invariant: a Bézier curve with its control points evenly along a
    /// line is that line at its parameter (linear precision), at degree 3
    /// (basis functions on the stack) and at degree 17 (past
    /// [`STACK_DEGREE`], on the heap), with the first derivative the line's
    /// direction and the second zero. A buffer row length that is not the
    /// degree's would mix the derivative rows.
    #[test]
    fn bezier_lines_are_lines_at_any_degree() {
        let (a, b) = (Vec3::new(1.0, -2.0, 0.5), Vec3::new(4.0, 2.0, -1.5));
        for p in [3usize, STACK_DEGREE + 2] {
            let points: Vec<Vec3> = (0..=p)
                .map(|k| a + (b - a) * (k as f64 / p as f64))
                .collect();
            let knots: Vec<f64> = (0..2 * (p + 1))
                .map(|k| if k <= p { 0.0 } else { 1.0 })
                .collect();
            let c = NurbsCurve::new(p, points, vec![1.0; p + 1], knots).unwrap();
            for k in 0..=20 {
                let u = k as f64 / 20.0;
                let (x, d1, d2) = c.eval(u);
                assert!((x - (a + (b - a) * u)).length() < 1e-12, "{p} {u}");
                assert!((d1 - (b - a)).length() < 1e-9, "{p} {u} {d1:?}");
                assert!(d2.length() < 1e-6, "{p} {u} {d2:?}");
            }
        }
    }

    /// Invariant: the closest point of a closed curve (a full circle as four
    /// rational quarters, seam at angle 0) is the foot of the query also
    /// just before the seam, and a closed curve has no ends. Clamping the
    /// Newton step at the domain made every point within one sample of
    /// the seam on the far side project onto the seam (2.8 mm off on a
    /// 43 mm liner); the quarter-circle test above has no seam to cross.
    #[test]
    fn closest_point_crosses_the_seam_of_a_closed_curve() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let r = 0.043;
        let pts = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let c = NurbsCurve::new(
            2,
            pts.iter()
                .map(|&(x, y)| Vec3::new(r * x, r * y, -0.01))
                .collect(),
            vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap();
        for deg in [-10.0f64, -3.7, -0.5, 0.5, 3.7, 10.0, 179.0] {
            let a = deg.to_radians();
            let q = Vec3::new(0.05 * a.cos(), 0.05 * a.sin(), -0.008);
            let cp = c.closest(q);
            let foot = Vec3::new(r * a.cos(), r * a.sin(), -0.01);
            assert!((cp.point - foot).length() < 1e-12, "{deg}: {:?}", cp.point);
            assert!(!cp.at_end);
        }
    }

    /// Invariant: on a B-spline tube closed in u (a swept full circle, seam
    /// at u = 0 and u = 4), the closest point of a point just before the
    /// seam is its foot also when the start (a hint, as a trimmed face
    /// passes its nearest sample) lies on the other side of the seam.
    /// Clamping the Newton step at the domain stopped it on the seam.
    #[test]
    fn closest_point_crosses_the_seam_of_a_closed_surface() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let xy = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (i, &(x, y)) in xy.iter().enumerate() {
            for z in [0.0, 1.0] {
                points.push(Vec3::new(x, y, z));
                weights.push(if i % 2 == 1 { w } else { 1.0 });
            }
        }
        let tube = NurbsSurface::new(
            2,
            1,
            9,
            2,
            points,
            weights,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .unwrap();
        for (deg, hint) in [(-2.0f64, 0.0), (-0.5, 0.0), (2.0, 4.0), (0.5, 4.0)] {
            let a = deg.to_radians();
            let q = Vec3::new(1.3 * a.cos(), 1.3 * a.sin(), 0.4);
            let (p, _, _) = tube.closest(q, Some((hint, 0.4))).unwrap();
            assert!(
                (p - Vec3::new(a.cos(), a.sin(), 0.4)).length() < 1e-12,
                "{deg}: {p:?}"
            );
        }
    }

    /// Invariant: a bicubic B-spline surface reproduces    /// Invariant: a bicubic B-spline surface reproduces the plane it was
    /// built on exactly, the closest point of a point above it is its foot
    /// with the plane's normal, and second derivatives vanish; a rational
    /// biquadratic cylinder patch keeps its points at the radius and finds
    /// the radial foot. Second derivatives with the wrong sign would make
    /// Newton walk away from the cylinder's foot.
    #[test]
    fn nurbs_surfaces_find_their_feet() {
        let (nu, nv) = (5, 4);
        let mut pts = Vec::new();
        for i in 0..nu {
            for j in 0..nv {
                let (x, y) = (i as f64 / (nu - 1) as f64, j as f64 / (nv - 1) as f64);
                pts.push(Vec3::new(x * 2.0, y, 0.5 * x + 0.25 * y));
            }
        }
        let ku = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let kv = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let s = NurbsSurface::new(3, 3, nu, nv, pts, vec![1.0; nu * nv], ku, kv).unwrap();
        let n = unit(Vec3::new(-0.25, -0.25, 1.0)).unwrap();
        for k in 0..20 {
            let foot = Vec3::new(0.2 + 0.08 * k as f64, 0.1 + 0.04 * k as f64, 0.0);
            let foot = Vec3::new(foot.x, foot.y, 0.25 * foot.x + 0.25 * foot.y);
            let q = foot + n * 0.3;
            let (c, nn, _) = s.closest(q, None).unwrap();
            assert!((c - foot).length() < 1e-12, "{k} {:e}", (c - foot).length());
            assert!((nn - n).length() < 1e-12);
        }
        // a quarter cylinder of radius 1 along z: quadratic in u, linear in v
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for (p, wt) in [
            (Vec3::new(1.0, 0.0, 0.0), 1.0),
            (Vec3::new(1.0, 1.0, 0.0), w),
            (Vec3::new(0.0, 1.0, 0.0), 1.0),
        ] {
            for z in [0.0, 2.0] {
                pts.push(Vec3::new(p.x, p.y, z));
                ws.push(wt);
            }
        }
        let cyl = NurbsSurface::new(
            2,
            1,
            3,
            2,
            pts,
            ws,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .unwrap();
        for k in 1..20 {
            let a = std::f64::consts::FRAC_PI_2 * k as f64 / 20.0;
            let q = Vec3::new(1.7 * a.cos(), 1.7 * a.sin(), 0.1 * k as f64);
            let (c, nn, _) = cyl.closest(q, None).unwrap();
            let r = c.x.hypot(c.y);
            assert!((r - 1.0).abs() < 1e-13, "{r}");
            assert!((c.y.atan2(c.x) - a).abs() < 1e-11);
            assert!((c.z - 0.1 * k as f64).abs() < 1e-12);
            assert!(nn.dot(Vec3::new(c.x, c.y, 0.0)).abs() > 1.0 - 1e-12);
        }
    }

    /// Invariant: the analytic surfaces' closest points lie on them (a cone
    /// of half angle 20°, a torus, a sphere, a cylinder in a turned frame)
    /// and the offset from the foot is along the normal; placing a surface
    /// by a rotation, translation and scale moves the foot of a placed
    /// point by the same motion. A cone foot taken radially (not normal to
    /// the generator) fails the normal test.
    #[test]
    fn analytic_feet_are_normal_projections() {
        let frame = Frame::from_axes(
            Vec3::new(0.3, -0.2, 0.1),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let surfaces = [
            CadSurface::Cylinder { frame, radius: 0.7 },
            CadSurface::Cone {
                frame,
                radius: 0.5,
                semi_angle: 20f64.to_radians(),
            },
            CadSurface::Sphere { frame, radius: 0.9 },
            CadSurface::Torus {
                frame,
                major: 1.0,
                minor: 0.25,
            },
            CadSurface::Plane { frame },
        ];
        let m = Placement {
            rotation: [
                Vec3::new(0.0, -1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
            translation: Vec3::new(5.0, 1.0, -2.0),
            scale: 0.001,
        };
        for s in &surfaces {
            for k in 0..30 {
                let t = k as f64 * 0.37;
                let p = Vec3::new(1.2 * t.cos(), 1.1 * t.sin(), 0.4 * (t * 0.7).sin());
                let (q, n) = s.closest(p).unwrap();
                let d = p - q;
                assert!(
                    d.cross(n).length() < 1e-12 * d.length().max(1.0),
                    "{} {k}",
                    s.kind()
                );
                assert!(
                    (s.closest(q).unwrap().0 - q).length() < 1e-12,
                    "{}",
                    s.kind()
                );
                let placed = s.placed(&m);
                let (qp, _) = placed.closest(m.point(p)).unwrap();
                assert!((qp - m.point(q)).length() < 1e-14, "{}", s.kind());
            }
        }
    }

    /// Invariant: `locate` agrees with `closest` (same foot and normal),
    /// `at` at the located parameters gives that foot back, and every
    /// parameterisation is right-handed: S_u × S_v (central differences)
    /// points along the returned normal. A left-handed one would turn every
    /// trimming loop inside out.
    #[test]
    fn surface_parameters_are_right_handed() {
        let frame = Frame::from_axes(
            Vec3::new(0.3, -0.2, 0.1),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let surfaces = [
            CadSurface::Plane { frame },
            CadSurface::Cylinder { frame, radius: 0.7 },
            CadSurface::Cone {
                frame,
                radius: 0.5,
                semi_angle: 20f64.to_radians(),
            },
            CadSurface::Sphere { frame, radius: 0.9 },
            CadSurface::Torus {
                frame,
                major: 1.0,
                minor: 0.25,
            },
        ];
        for s in &surfaces {
            for k in 0..30 {
                let t = k as f64 * 0.37;
                let p = Vec3::new(1.2 * t.cos(), 1.1 * t.sin(), 0.4 * (t * 0.7).sin());
                let (q, n, (u, v)) = s.locate(p, None).unwrap();
                let (q2, n2) = s.closest(p).unwrap();
                assert!(
                    (q - q2).length() < 1e-12 && (n - n2).length() < 1e-12,
                    "{}",
                    s.kind()
                );
                let (q3, _) = s.at(u, v).unwrap();
                assert!((q3 - q).length() < 1e-12, "{} {k}", s.kind());
                let h = 1e-6;
                let su = s.at(u + h, v).unwrap().0 - s.at(u - h, v).unwrap().0;
                let sv = s.at(u, v + h).unwrap().0 - s.at(u, v - h).unwrap().0;
                assert!(su.cross(sv).dot(n) > 0.0, "{} {k}", s.kind());
            }
        }
    }
}
