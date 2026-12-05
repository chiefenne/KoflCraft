//! Exact orientation and in-sphere signs for 3D Delaunay construction, and
//! the planar orientation of the block face overlay.
//!
//! Each predicate is first evaluated in floating point; when the result is
//! smaller than a bound on its rounding error, it is evaluated again in
//! exact floating-point expansion arithmetic (Shewchuk, *Adaptive Precision
//! Floating-Point Arithmetic and Fast Robust Geometric Predicates*, Discrete
//! & Computational Geometry 18, 1997: two-sum, two-product, expansion growth
//! and scaling with zero elimination). The error bound used here is a
//! generous multiple of the paper's first-stage bound, so the filter only
//! falls through more often than needed, never less.

#![allow(clippy::needless_range_loop)] // parallel per-vertex and per-face arrays

use mesh_core::geometry::Vec3;
use std::cmp::Ordering;

type Expansion = Vec<f64>;

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bv = x - a;
    let av = x - bv;
    (x, (a - av) + (b - bv))
}

fn two_product(a: f64, b: f64) -> (f64, f64) {
    let x = a * b;
    (x, a.mul_add(b, -x))
}

fn grow(e: &[f64], b: f64) -> Expansion {
    let mut out = Vec::with_capacity(e.len() + 1);
    let mut q = b;
    for &c in e {
        let (s, h) = two_sum(q, c);
        if h != 0.0 {
            out.push(h);
        }
        q = s;
    }
    if q != 0.0 || out.is_empty() {
        out.push(q);
    }
    out
}

fn add(e: &[f64], f: &[f64]) -> Expansion {
    let mut out = e.to_vec();
    for &c in f {
        out = grow(&out, c);
    }
    out
}

fn scale(e: &[f64], b: f64) -> Expansion {
    let mut out = Vec::with_capacity(2 * e.len());
    scale_each(e, b, |v| out.push(v));
    out
}

/// The components of `e` times `b`, smallest first, handed to `emit` one
/// by one (the scaling of an expansion with zero elimination).
fn scale_each(e: &[f64], b: f64, mut emit: impl FnMut(f64)) {
    let Some((&first, rest)) = e.split_first() else {
        emit(0.0);
        return;
    };
    let mut any = false;
    let (mut q, h) = two_product(first, b);
    if h != 0.0 {
        emit(h);
        any = true;
    }
    for &c in rest {
        let (t1, t0) = two_product(c, b);
        let (s, h) = two_sum(q, t0);
        if h != 0.0 {
            emit(h);
            any = true;
        }
        let (s2, h2) = two_sum(t1, s);
        if h2 != 0.0 {
            emit(h2);
            any = true;
        }
        q = s2;
    }
    if q != 0.0 || !any {
        emit(q);
    }
}

fn mul(e: &[f64], f: &[f64]) -> Expansion {
    let mut out = vec![0.0];
    for &c in f {
        out = add(&out, &scale(e, c));
    }
    out
}

fn neg(e: &[f64]) -> Expansion {
    e.iter().map(|v| -v).collect()
}

fn diff(a: f64, b: f64) -> Expansion {
    let (x, y) = two_sum(a, -b);
    if y == 0.0 { vec![x] } else { vec![y, x] }
}

fn sign(e: &[f64]) -> Ordering {
    e.iter()
        .rev()
        .find(|v| **v != 0.0)
        .map_or(Ordering::Equal, |v| v.total_cmp(&0.0))
}

fn det3(m: [[&Expansion; 3]; 3]) -> Expansion {
    let minor = |a: &Expansion, b: &Expansion, c: &Expansion, d: &Expansion| {
        add(&mul(a, b), &neg(&mul(c, d)))
    };
    let t0 = mul(m[0][0], &minor(m[1][1], m[2][2], m[1][2], m[2][1]));
    let t1 = mul(m[0][1], &minor(m[1][0], m[2][2], m[1][2], m[2][0]));
    let t2 = mul(m[0][2], &minor(m[1][0], m[2][1], m[1][1], m[2][0]));
    add(&add(&t0, &neg(&t1)), &t2)
}

/// An expansion of at most `N` components held on the stack. The exact
/// 2 × 2 and 3 × 3 determinants of point differences (the orientation
/// predicates) run on these: the same steps as `grow`, `add`, `scale`,
/// `mul`, `neg` and `det3` above, in the same order, so the components come
/// out bit for bit the same, but without a heap allocation. A 3 × 3
/// determinant made several hundred allocations; the overlap of two meshes
/// asks for tens of millions of them on every thread, and the allocator of
/// macOS aborted under that load (KE2b, a 16-thread Intel Mac).
#[derive(Clone, Copy)]
struct Fixed<const N: usize> {
    len: usize,
    c: [f64; N],
}

impl<const N: usize> Fixed<N> {
    fn of(values: &[f64]) -> Self {
        let mut out = Self {
            len: values.len(),
            c: [0.0; N],
        };
        out.c[..values.len()].copy_from_slice(values);
        out
    }

    fn as_slice(&self) -> &[f64] {
        &self.c[..self.len]
    }

    /// `grow` in place: every component is read before its slot (or an
    /// earlier one) is written.
    fn grow(&mut self, b: f64) {
        let mut q = b;
        let mut k = 0;
        for i in 0..self.len {
            let (s, h) = two_sum(q, self.c[i]);
            if h != 0.0 {
                self.c[k] = h;
                k += 1;
            }
            q = s;
        }
        if q != 0.0 || k == 0 {
            self.c[k] = q;
            k += 1;
        }
        self.len = k;
    }

    /// `add` in place.
    fn add(&mut self, f: &[f64]) {
        for &c in f {
            self.grow(c);
        }
    }

    fn negate(&mut self) {
        for v in &mut self.c[..self.len] {
            *v = -*v;
        }
    }

    /// `mul`: the scaled copies of `e` are added as they come.
    fn mul(e: &[f64], f: &[f64]) -> Self {
        let mut out = Self::of(&[0.0]);
        for &c in f {
            scale_each(e, c, |v| out.grow(v));
        }
        out
    }
}

/// A point difference: two components.
fn diff_fixed(a: f64, b: f64) -> Fixed<2> {
    let (x, y) = two_sum(a, -b);
    if y == 0.0 {
        Fixed::of(&[x])
    } else {
        Fixed::of(&[y, x])
    }
}

/// `det3` of point differences on the stack. Sizes, from len(e + f) <=
/// len(e) + len(f), len(e·b) <= 2 len(e) and the 0 that `mul` starts from:
/// a product of two differences at most 9 components, a 2 × 2 minor 18, a
/// term 1 + 18 · 4 = 73, the determinant 219.
fn det3_fixed(m: &[[Fixed<2>; 3]; 3]) -> Fixed<219> {
    let minor = |a: &Fixed<2>, b: &Fixed<2>, c: &Fixed<2>, d: &Fixed<2>| {
        let mut out = Fixed::<18>::of(Fixed::<9>::mul(a.as_slice(), b.as_slice()).as_slice());
        let mut cd = Fixed::<9>::mul(c.as_slice(), d.as_slice());
        cd.negate();
        out.add(cd.as_slice());
        out
    };
    let t0 = Fixed::<73>::mul(
        m[0][0].as_slice(),
        minor(&m[1][1], &m[2][2], &m[1][2], &m[2][1]).as_slice(),
    );
    let mut t1 = Fixed::<73>::mul(
        m[0][1].as_slice(),
        minor(&m[1][0], &m[2][2], &m[1][2], &m[2][0]).as_slice(),
    );
    let t2 = Fixed::<73>::mul(
        m[0][2].as_slice(),
        minor(&m[1][0], &m[2][1], &m[1][1], &m[2][0]).as_slice(),
    );
    t1.negate();
    let mut out = Fixed::<219>::of(t0.as_slice());
    out.add(t1.as_slice());
    out.add(t2.as_slice());
    out
}

/// The exact det[u, v, w] of the rows `rows[k] = p_k − q_k`.
fn det3_of_differences(rows: [(Vec3, Vec3); 3]) -> Fixed<219> {
    let m = rows.map(|(p, q)| {
        [
            diff_fixed(p.x, q.x),
            diff_fixed(p.y, q.y),
            diff_fixed(p.z, q.z),
        ]
    });
    det3_fixed(&m)
}

const BOUND: f64 = 1e-13;

/// The sign of det[b − a, c − a] for points of the plane: positive when
/// a, b, c turn counterclockwise, zero when they are collinear.
pub fn orient2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Ordering {
    let l = (b[0] - a[0]) * (c[1] - a[1]);
    let r = (b[1] - a[1]) * (c[0] - a[0]);
    let det = l - r;
    if det.abs() > BOUND * (l.abs() + r.abs()) {
        return det.total_cmp(&0.0);
    }
    let (bx, by) = (diff_fixed(b[0], a[0]), diff_fixed(b[1], a[1]));
    let (cx, cy) = (diff_fixed(c[0], a[0]), diff_fixed(c[1], a[1]));
    let mut det = Fixed::<18>::of(Fixed::<9>::mul(bx.as_slice(), cy.as_slice()).as_slice());
    let mut right = Fixed::<9>::mul(by.as_slice(), cx.as_slice());
    right.negate();
    det.add(right.as_slice());
    sign(det.as_slice())
}

/// The sign of det[b − a, c − a, d − a]: positive when a, b, c, d form a
/// positively oriented tetrahedron.
pub fn orient3d(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Ordering {
    let (u, v, w) = (b - a, c - a, d - a);
    let det = u.x * (v.y * w.z - v.z * w.y) - u.y * (v.x * w.z - v.z * w.x)
        + u.z * (v.x * w.y - v.y * w.x);
    let perm = (u.x.abs() * ((v.y * w.z).abs() + (v.z * w.y).abs()))
        + (u.y.abs() * ((v.x * w.z).abs() + (v.z * w.x).abs()))
        + (u.z.abs() * ((v.x * w.y).abs() + (v.y * w.x).abs()));
    if det.abs() > BOUND * perm {
        return det.total_cmp(&0.0);
    }
    sign(det3_of_differences([(b, a), (c, a), (d, a)]).as_slice())
}

/// det[u, v, w] in floating point, and whether its sign is beyond doubt
/// (the filter of [`orient3d`]).
fn rounded_det(u: Vec3, v: Vec3, w: Vec3) -> (f64, bool) {
    let det = u.x * (v.y * w.z - v.z * w.y) - u.y * (v.x * w.z - v.z * w.x)
        + u.z * (v.x * w.y - v.y * w.x);
    let perm = (u.x.abs() * ((v.y * w.z).abs() + (v.z * w.y).abs()))
        + (u.y.abs() * ((v.x * w.z).abs() + (v.z * w.x).abs()))
        + (u.z.abs() * ((v.x * w.y).abs() + (v.y * w.x).abs()));
    (det, det.abs() > BOUND * perm)
}

/// The floating-point value of det[b − a, c − a, d − a], and whether its
/// sign is beyond doubt. When it is not, [`orient3d`] gives the exact sign.
/// For callers that need the value as well (an interpolation weight) and
/// keep their own table of the exact signs.
pub fn orient3d_rounded(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> (f64, bool) {
    rounded_det(b - a, c - a, d - a)
}

/// The floating-point value of det[b − a, c − a, d − a] and the sum of the
/// sizes of its terms. The value has lost about log10(sum / |value|) of
/// its sixteen digits to cancellation.
pub fn orient3d_sized(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> (f64, f64) {
    let (u, v, w) = (b - a, c - a, d - a);
    let det = u.x * (v.y * w.z - v.z * w.y) - u.y * (v.x * w.z - v.z * w.x)
        + u.z * (v.x * w.y - v.y * w.x);
    let perm = (u.x.abs() * ((v.y * w.z).abs() + (v.z * w.y).abs()))
        + (u.y.abs() * ((v.x * w.z).abs() + (v.z * w.x).abs()))
        + (u.z.abs() * ((v.x * w.y).abs() + (v.y * w.x).abs()));
    (det, perm)
}

/// det[b − a, c − a, d − a] computed exactly and rounded once: its sign is
/// the one of [`orient3d`] and its value is right to the last digits also
/// where the four points lie almost in one plane. For a caller that needs
/// the ratio of two such determinants (where an edge passes a plane it
/// almost lies in).
pub fn orient3d_value(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> f64 {
    let exact = det3_of_differences([(b, a), (c, a), (d, a)]);
    let exact = exact.as_slice();
    // the components rise in size and do not overlap: their sum from the
    // small end is the rounded value, and it keeps the sign
    let value: f64 = exact.iter().sum();
    match sign(exact) {
        Ordering::Equal => 0.0,
        Ordering::Greater => value.max(f64::MIN_POSITIVE),
        Ordering::Less => value.min(-f64::MIN_POSITIVE),
    }
}

/// The floating-point value of det[b − a, c − a, q − p], and whether its
/// sign is beyond doubt; see [`orient3d_step`].
pub fn orient3d_step_rounded(a: Vec3, b: Vec3, c: Vec3, p: Vec3, q: Vec3) -> (f64, bool) {
    rounded_det(b - a, c - a, q - p)
}

/// The sign of det[b − a, c − a, q − p]: positive when the step from p to q
/// leads to the side of the plane a, b, c from which a, b, c turn
/// counterclockwise, zero when the step is parallel to the plane. It
/// compares the distances of p and q from the plane without either of them
/// being a point of it.
pub fn orient3d_step(a: Vec3, b: Vec3, c: Vec3, p: Vec3, q: Vec3) -> Ordering {
    let (det, certain) = orient3d_step_rounded(a, b, c, p, q);
    if certain {
        return det.total_cmp(&0.0);
    }
    sign(det3_of_differences([(b, a), (c, a), (q, p)]).as_slice())
}

/// Positive when `e` lies strictly inside the circumsphere of the
/// positively oriented tetrahedron a, b, c, d, zero on it, negative outside.
pub fn insphere(a: Vec3, b: Vec3, c: Vec3, d: Vec3, e: Vec3) -> Ordering {
    let p = [a - e, b - e, c - e, d - e];
    let l = p.map(|q| q.dot(q));
    let m3 = |i: usize, j: usize, k: usize| {
        let (u, v, w) = (p[i], p[j], p[k]);
        u.x * (v.y * w.z - v.z * w.y) - u.y * (v.x * w.z - v.z * w.x)
            + u.z * (v.x * w.y - v.y * w.x)
    };
    let pm3 = |i: usize, j: usize, k: usize| {
        let (u, v, w) = (p[i], p[j], p[k]);
        u.x.abs() * ((v.y * w.z).abs() + (v.z * w.y).abs())
            + u.y.abs() * ((v.x * w.z).abs() + (v.z * w.x).abs())
            + u.z.abs() * ((v.x * w.y).abs() + (v.y * w.x).abs())
    };
    // det of rows (x, y, z, l) expanded along the lifted column
    let det = -l[0] * m3(1, 2, 3) + l[1] * m3(0, 2, 3) - l[2] * m3(0, 1, 3) + l[3] * m3(0, 1, 2);
    let perm =
        l[0] * pm3(1, 2, 3) + l[1] * pm3(0, 2, 3) + l[2] * pm3(0, 1, 3) + l[3] * pm3(0, 1, 2);
    // With rows a−e … d−e, det < 0 means inside for positive orientation.
    if det.abs() > BOUND * perm {
        return (-det).total_cmp(&0.0);
    }
    let rows: Vec<[Expansion; 3]> = [a, b, c, d]
        .iter()
        .map(|q| [diff(q.x, e.x), diff(q.y, e.y), diff(q.z, e.z)])
        .collect();
    let lift: Vec<Expansion> = rows
        .iter()
        .map(|r| {
            add(
                &add(&mul(&r[0], &r[0]), &mul(&r[1], &r[1])),
                &mul(&r[2], &r[2]),
            )
        })
        .collect();
    let minor = |i: usize, j: usize, k: usize| {
        det3([
            [&rows[i][0], &rows[i][1], &rows[i][2]],
            [&rows[j][0], &rows[j][1], &rows[j][2]],
            [&rows[k][0], &rows[k][1], &rows[k][2]],
        ])
    };
    let t0 = neg(&mul(&lift[0], &minor(1, 2, 3)));
    let t1 = mul(&lift[1], &minor(0, 2, 3));
    let t2 = neg(&mul(&lift[2], &minor(0, 1, 3)));
    let t3 = mul(&lift[3], &minor(0, 1, 2));
    let det = add(&add(&t0, &t1), &add(&t2, &t3));
    sign(&neg(&det))
}

/// One entry of an offset determinant.
#[derive(Clone, Copy, Debug)]
pub enum Entry {
    /// The number one (the row of barycentric weights).
    One,
    /// Zero by construction: the two sites are equidistant from the point.
    Zero,
    /// |v − k|² − |v − s|², positive when `v` is closer to `s`.
    Offset { v: Vec3, s: Vec3, k: Vec3 },
}

impl Entry {
    /// Rounded value and a bound on its rounding error.
    fn approximate(self) -> (f64, f64) {
        match self {
            Entry::One => (1.0, 0.0),
            Entry::Zero => (0.0, 0.0),
            Entry::Offset { v, s, k } => {
                let mut value = 0.0;
                let mut size = 0.0;
                for (v, s, k) in [(v.x, s.x, k.x), (v.y, s.y, k.y), (v.z, s.z, k.z)] {
                    value += (s - k) * (2.0 * v - s - k);
                    size += (s.abs() + k.abs()) * (2.0 * v.abs() + s.abs() + k.abs());
                }
                (value, 16.0 * f64::EPSILON * size)
            }
        }
    }

    fn exact(self) -> Expansion {
        match self {
            Entry::One => vec![1.0],
            Entry::Zero => vec![0.0],
            Entry::Offset { v, s, k } => {
                let mut sum = vec![0.0];
                for (v, s, k) in [(v.x, s.x, k.x), (v.y, s.y, k.y), (v.z, s.z, k.z)] {
                    // (s − k)(2v − s − k); doubling is exact
                    let t = grow(&diff(2.0 * v, s), -k);
                    sum = add(&sum, &mul(&diff(s, k), &t));
                }
                sum
            }
        }
    }
}

fn minor_indices(n: usize, skip: usize) -> impl Iterator<Item = usize> {
    (0..n).filter(move |&j| j != skip)
}

/// Determinant (or permanent) of the rows `rows` and columns `cols` of `m`
/// by expansion along the first of the rows.
fn float_det(m: &[[f64; 4]; 4], rows: &[usize], cols: &[usize], permanent: bool) -> f64 {
    let Some((&r, rest)) = rows.split_first() else {
        return 1.0;
    };
    let mut sum = 0.0;
    for (j, &c) in cols.iter().enumerate() {
        let sub: Vec<usize> = minor_indices(cols.len(), j).map(|i| cols[i]).collect();
        let term = m[r][c] * float_det(m, rest, &sub, permanent);
        sum += if permanent || j % 2 == 0 { term } else { -term };
    }
    sum
}

fn exact_det(m: &[Vec<Expansion>], rows: &[usize], cols: &[usize]) -> Expansion {
    let Some((&r, rest)) = rows.split_first() else {
        return vec![1.0];
    };
    let mut sum = vec![0.0];
    for (j, &c) in cols.iter().enumerate() {
        if sign(&m[r][c]) == Ordering::Equal {
            continue;
        }
        let sub: Vec<usize> = minor_indices(cols.len(), j).map(|i| cols[i]).collect();
        let term = mul(&m[r][c], &exact_det(m, rest, &sub));
        sum = add(&sum, &if j % 2 == 0 { term } else { neg(&term) });
    }
    sum
}

/// The exact sign of the determinant of the leading n × n block (n ≤ 4).
pub fn offset_det_sign(n: usize, m: &[[Entry; 4]; 4]) -> Ordering {
    let index: Vec<usize> = (0..n).collect();
    let mut value = [[0.0; 4]; 4];
    let mut upper = [[0.0; 4]; 4];
    let mut lower = [[0.0; 4]; 4];
    for i in 0..n {
        for j in 0..n {
            let (v, e) = m[i][j].approximate();
            value[i][j] = v;
            lower[i][j] = v.abs();
            upper[i][j] = v.abs() + e;
        }
    }
    let det = float_det(&value, &index, &index, false);
    let high = float_det(&upper, &index, &index, true);
    let low = float_det(&lower, &index, &index, true);
    // entry errors spread through every product, plus the rounding of the
    // products and sums themselves
    let bound = (high - low) + 64.0 * f64::EPSILON * high;
    if det.abs() > bound {
        return det.total_cmp(&0.0);
    }
    let exact: Vec<Vec<Expansion>> = (0..n)
        .map(|i| (0..n).map(|j| m[i][j].exact()).collect())
        .collect();
    sign(&exact_det(&exact, &index, &index))
}

/// Side of a point that is fixed by bisectors on a simplex, relative to one
/// more bisector, after Lévy's side predicates (PCK, 2016) for restricted
/// Voronoi diagrams.
///
/// The point q lies on the simplex with the corners `corners` (one to four
/// of them: a point, an edge, a triangle or a tetrahedron) and on the
/// bisectors of the site `s` with each site of `on` (one fewer than the
/// corners). The result is the sign of |q − o|² − |q − s|²: `Greater` when q
/// is closer to `s`, `Equal` when it is on the bisector of `s` and `o`.
/// `None` when the bisectors do not fix a point of the simplex's plane.
///
/// `tied(corner, site)` says that the site is equidistant from that corner
/// with `s` by construction; that offset is then zero and not computed.
///
/// With barycentric weights λ of q, Σ λ = 1 and Σ λ f_k = 0 for each k of
/// `on`, where f_k is the offset of bisector k at a corner. Cramer's rule
/// gives Σ λ f_o as the quotient of two determinants of these offsets.
pub fn bisector_side(
    corners: &[Vec3],
    s: Vec3,
    on: &[Vec3],
    o: Vec3,
    tied: &dyn Fn(usize, Option<usize>) -> bool,
) -> Option<Ordering> {
    if on.len() + 1 != corners.len() {
        return None;
    }
    offset_side(corners.len(), &|j, site| {
        if tied(j, site) {
            Entry::Zero
        } else {
            let k = site.map_or(o, |i| on[i]);
            Entry::Offset {
                v: corners[j],
                s,
                k,
            }
        }
    })
}

/// As [`bisector_side`], from the offsets themselves: `offset(j, None)` is
/// the offset of the tested bisector at corner j of `n` corners, and
/// `offset(j, Some(i))` that of the i-th of the n − 1 bisectors the point is
/// on. The caller may take each offset from its own table of squared
/// distances, as long as every offset is the difference of two entries of
/// one table; the answer is then the same whichever site of the point the
/// offsets are taken from.
pub fn offset_side(n: usize, offset: &dyn Fn(usize, Option<usize>) -> Entry) -> Option<Ordering> {
    if n == 0 || n > 4 {
        return None;
    }
    let mut top = [[Entry::Zero; 4]; 4];
    let mut bottom = [[Entry::Zero; 4]; 4];
    for j in 0..n {
        top[0][j] = offset(j, None);
        bottom[0][j] = Entry::One;
        for i in 0..n - 1 {
            top[i + 1][j] = offset(j, Some(i));
            bottom[i + 1][j] = top[i + 1][j];
        }
    }
    let below = offset_det_sign(n, &bottom);
    if below == Ordering::Equal {
        return None;
    }
    let above = offset_det_sign(n, &top);
    Some(if below == Ordering::Less {
        above.reverse()
    } else {
        above
    })
}

#[cfg(test)]
mod tests {

    /// Invariant: the planar orientation is exact for points a rounding
    /// error off a line, where the naive determinant has the wrong sign or
    /// zero (the overlay's collinear test relies on it).
    #[test]
    fn orient2d_is_exact_near_a_line() {
        let a = [0.5, 0.5];
        let b = [12.0, 12.0];
        let c = [24.0, 24.0];
        assert_eq!(orient2d(a, b, c), Ordering::Equal);
        assert_eq!(
            orient2d(a, b, [24.0, 24.0 + 24.0 * f64::EPSILON]),
            Ordering::Greater
        );
        assert_eq!(
            orient2d([0.0, 0.0], [1.0, 0.0], [0.5, 1e-300]),
            Ordering::Greater
        );
        assert_eq!(
            orient2d([0.0, 0.0], [1.0, 0.0], [0.5, -1e-300]),
            Ordering::Less
        );
    }
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// Invariant: the unit corner tetrahedron is positive, its mirror
    /// negative, and a coplanar point exactly zero even when the
    /// floating-point evaluation rounds. A wrong sign convention or a filter
    /// that trusts a rounded zero fails here.
    #[test]
    fn orientation_signs_are_exact() {
        let (a, b, c) = (v(0., 0., 0.), v(1., 0., 0.), v(0., 1., 0.));
        assert_eq!(orient3d(a, b, c, v(0., 0., 1.)), Ordering::Greater);
        assert_eq!(orient3d(a, c, b, v(0., 0., 1.)), Ordering::Less);
        let (p, q, r) = (v(0.1, 0.2, 0.3), v(1.7, 0.4, 0.9), v(0.3, 2.9, 1.3));
        for t in [0.1, 0.3, 1e-3, 1.0 / 3.0] {
            let s = p + (q - p) * t + (r - p) * (1.0 - t);
            let exact = orient3d(p, q, r, s);
            // s is the rounded image of a coplanar point; the exact sign must
            // agree with a tiny exact perturbation along the normal.
            let n = (q - p).cross(r - p);
            let up = s + n * 1e-9;
            assert_eq!(orient3d(p, q, r, up), Ordering::Greater);
            let _ = exact;
        }
        assert_eq!(orient3d(a, b, c, v(0.5, 0.25, 0.0)), Ordering::Equal);
        assert_eq!(
            orient3d(a, b, v(2., 0., 0.), v(1e-300, 1., 0.)),
            Ordering::Equal
        );
    }

    /// Invariant: the orientation predicates' determinants on the stack
    /// take the steps of the heap expansions: over points on a plane,
    /// rounded and lifted by last bits, with coordinates of mixed sizes,
    /// their components equal those of `det3` (and of the heap 2 × 2) bit
    /// for bit, so the values of `orient3d_value` did not change. A changed
    /// order of steps fails here, a capacity that is too small panics.
    #[test]
    fn the_stack_determinants_are_the_heap_ones_bit_for_bit() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut longest = 0;
        for k in 0..20_000 {
            // every coordinate of its own size, so that the differences keep
            // two components and the products long expansions
            let point = |next: &mut dyn FnMut() -> f64| {
                let mut coordinate = || (next() - 0.5) * 10f64.powi((next() * 24.0) as i32 - 12);
                v(coordinate(), coordinate(), coordinate())
            };
            let (a, b, c) = (point(&mut next), point(&mut next), point(&mut next));
            let (s, t) = (next(), next());
            let on = a + (b - a) * s + (c - a) * t;
            let d = match k % 3 {
                0 => on,
                1 => v(on.x, on.y, on.z * (1.0 + (k % 7) as f64 * f64::EPSILON)),
                _ => point(&mut next),
            };
            let rows = [b, c, d].map(|p| [diff(p.x, a.x), diff(p.y, a.y), diff(p.z, a.z)]);
            let heap = det3([
                [&rows[0][0], &rows[0][1], &rows[0][2]],
                [&rows[1][0], &rows[1][1], &rows[1][2]],
                [&rows[2][0], &rows[2][1], &rows[2][2]],
            ]);
            let stack = det3_of_differences([(b, a), (c, a), (d, a)]);
            longest = longest.max(stack.len);
            let bits = |e: &[f64]| e.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(stack.as_slice()), bits(&heap), "case {k}");
            let heap2 = add(
                &mul(&rows[0][0], &rows[1][1]),
                &neg(&mul(&rows[0][1], &rows[1][0])),
            );
            let mut stack2 = Fixed::<18>::of(
                Fixed::<9>::mul(
                    diff_fixed(b.x, a.x).as_slice(),
                    diff_fixed(c.y, a.y).as_slice(),
                )
                .as_slice(),
            );
            let mut right = Fixed::<9>::mul(
                diff_fixed(b.y, a.y).as_slice(),
                diff_fixed(c.x, a.x).as_slice(),
            );
            right.negate();
            stack2.add(right.as_slice());
            assert_eq!(bits(stack2.as_slice()), bits(&heap2), "2 x 2, case {k}");
        }
        assert!(longest > 16, "the cases reach long expansions ({longest})");
    }

    /// Keep rule (SW-18). Invariant (MOT-14): the exact value of the
    /// orientation determinant has the sign of the exact predicate and the
    /// right size where the rounded determinant is noise: a point lifted
    /// off the plane x + y + z = 1 by one or a few last bits gives a
    /// determinant in proportion to the lift. The overlap of two meshes
    /// places a clipped vertex by the ratio of two such values; with the
    /// rounded determinant the vertex lands anywhere on its edge, which
    /// no test of signs sees.
    #[test]
    fn the_orientation_value_is_exact_near_zero() {
        let (a, b, c) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
        let on = v(0.25, 0.25, 0.5);
        assert_eq!(orient3d_value(a, b, c, on), 0.0);
        let lift = |bits: f64| v(0.25, 0.25, 0.5 + bits * f64::EPSILON);
        let one = orient3d_value(a, b, c, lift(1.0));
        assert!(one != 0.0);
        for bits in [-3.0, -1.0, 2.0, 5.0] {
            let value = orient3d_value(a, b, c, lift(bits));
            assert_eq!(value.total_cmp(&0.0), orient3d(a, b, c, lift(bits)));
            assert!(
                (value / one - bits).abs() < 1e-12,
                "{bits}: {value} against {one}"
            );
        }
        // in general position it is the rounded determinant
        let d = v(0.3, 0.9, 0.7);
        let (det, _) = orient3d_sized(a, b, c, d);
        assert!((orient3d_value(a, b, c, d) - det).abs() < 1e-15);
    }

    /// Invariant (MOT-14): the step predicate is the orientation of the
    /// plane with the point a + (q − p), exactly, also when the step is
    /// parallel to the plane to the last bit or a rounding error off it. A
    /// wrong row order or a filter that trusts a rounded zero fails here;
    /// the overlap kernel takes the side of a clipped vertex from it.
    #[test]
    fn the_step_predicate_is_exact() {
        // small integers: a + (q − p) is exact, so orient3d is the reference
        let mut seed = 11u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) % 7) as f64 - 3.0
        };
        let mut zeros = 0;
        for _ in 0..2000 {
            let mut point = || v(next(), next(), next());
            let (a, b, c, p, q) = (point(), point(), point(), point(), point());
            let want = orient3d(a, b, c, a + (q - p));
            assert_eq!(orient3d_step(a, b, c, p, q), want);
            assert_eq!(orient3d_step(a, b, c, q, p), want.reverse());
            zeros += usize::from(want == Ordering::Equal);
        }
        assert!(zeros > 50, "{zeros} parallel steps");
        // a step in the plane up to rounding: the plane x + y + z = 1
        let (a, b, c) = (v(1., 0., 0.), v(0., 1., 0.), v(0., 0., 1.));
        let (p, q) = (v(0.125, 0.25, 0.625), v(0.5, 0.25, 0.25));
        assert_eq!(orient3d_step(a, b, c, p, q), Ordering::Equal);
        let lifted = v(0.5, 0.25, 0.25 + f64::EPSILON);
        assert_eq!(orient3d_step(a, b, c, p, lifted), Ordering::Greater);
        assert_eq!(orient3d_step(a, b, c, lifted, p), Ordering::Less);
    }

    /// Invariant: the centroid is inside, a far point outside, and a fifth
    /// point of the same sphere exactly on it.
    #[test]
    fn insphere_signs_are_exact() {
        let (a, b, c, d) = (v(1., 0., 0.), v(0., 1., 0.), v(-1., 0., 0.), v(0., 0., 1.));
        assert_eq!(orient3d(a, b, c, d), Ordering::Greater);
        assert_eq!(insphere(a, b, c, d, v(0., 0., 0.2)), Ordering::Greater);
        assert_eq!(insphere(a, b, c, d, v(3., 0., 0.)), Ordering::Less);
        assert_eq!(insphere(a, b, c, d, v(0., -1., 0.)), Ordering::Equal);
        assert_eq!(insphere(a, b, c, d, v(0., 0., -1.)), Ordering::Equal);
    }

    /// Invariant: the side of a Voronoi vertex is exact. Four sites on an
    /// integer sphere fix its centre inside a tetrahedron; a fifth site on
    /// the same sphere is exactly on, and one a rounding step inside or
    /// outside is strictly on its side. A filter that trusts a rounded
    /// value, or a wrong sign for a negative denominator, fails here; so
    /// does an answer that depends on the order of the corners.
    #[test]
    fn side_of_a_voronoi_vertex_is_exact() {
        let corners = [
            v(-7., -5., -6.),
            v(9., -4., -5.),
            v(-3., 8., -4.),
            v(1., 2., 11.),
        ];
        let s = v(3., 0., 0.);
        let on = [v(0., 3., 0.), v(0., 0., 3.), v(-3., 0., 0.)];
        let free = |_: usize, _: Option<usize>| false;
        let side = |c: &[Vec3], o: Vec3| bisector_side(c, s, &on, o, &free);
        assert_eq!(side(&corners, v(2., 2., 1.)), Some(Ordering::Equal));
        assert_eq!(
            side(&corners, v(2., 2., 1.0 + f64::EPSILON)),
            Some(Ordering::Greater)
        );
        assert_eq!(
            side(&corners, v(2., 2., 1.0 - f64::EPSILON)),
            Some(Ordering::Less)
        );
        let turned = [corners[1], corners[0], corners[2], corners[3]];
        assert_eq!(
            side(&turned, v(2., 2., 1.0 - f64::EPSILON)),
            Some(Ordering::Less)
        );
        // three bisectors through one line fix no point
        let line = [v(0., 3., 0.), v(0., -3., 0.), v(-3., 0., 0.)];
        assert_eq!(
            bisector_side(&corners, s, &line, v(9., 9., 9.), &free),
            None
        );
    }

    /// Invariant: the two cells of a bisector face take the same decision.
    /// A vertex on an edge and on the bisector of s and t is closer to a
    /// third site k than to s exactly when it is closer to k than to t.
    /// With rounded coordinates the two views disagree near a tie (the
    /// defect of the tolerance tests); the sites here are a rounding step
    /// from a tie on purpose.
    #[test]
    fn both_cells_of_a_face_agree() {
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let free = |_: usize, _: Option<usize>| false;
        let mut strict = 0;
        for _ in 0..2000 {
            let a = v(next(), next(), next());
            let b = v(next() + 1.0, next(), next());
            let s = v(next(), next() + 0.5, next());
            let t = v(next() + 1.0, next() + 0.5, next());
            // a site at almost the same distance from the vertex as s and t
            let q = {
                let f = |p: Vec3| (p - t).dot(p - t) - (p - s).dot(p - s);
                let (fa, fb) = (f(a), f(b));
                a + (b - a) * (fa / (fa - fb))
            };
            let r = (q - s).length();
            let d = v(next() - 0.5, next() - 0.5, next() - 0.5);
            let k = q + d * (r / d.length() * (1.0 + (next() - 0.5) * 4.0 * f64::EPSILON));
            let from_s = bisector_side(&[a, b], s, &[t], k, &free);
            let from_t = bisector_side(&[a, b], t, &[s], k, &free);
            assert!(from_s.is_some());
            assert_eq!(from_s, from_t);
            strict += usize::from(from_s != Some(Ordering::Equal));
        }
        assert!(strict > 1900);
    }

    /// Invariant: a tie by construction is an exact zero. Two sites meant to
    /// be equidistant from a corner are a rounding step apart in stored
    /// coordinates; with the tie declared, the corner is on their bisector.
    #[test]
    fn declared_tie_is_on_the_bisector() {
        let corner = v(0.1, 0.2, 0.3);
        let s = corner + v(0.6, 0.0, 0.8) * 0.7;
        let o = corner + v(0.0, 0.6, 0.8) * 0.7;
        let free = |_: usize, _: Option<usize>| false;
        let tie = |_: usize, _: Option<usize>| true;
        assert_ne!(
            bisector_side(&[corner], s, &[], o, &free),
            Some(Ordering::Equal)
        );
        assert_eq!(
            bisector_side(&[corner], s, &[], o, &tie),
            Some(Ordering::Equal)
        );
    }
}
