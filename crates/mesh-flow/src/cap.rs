//! The surface that closes an opening: the plane of a flat rim, the
//! surface of the face the hole is in, or a smooth sheet through a rim that
//! lies on neither (FS-13).

use mesh_step::Vec3;
use mesh_step::cad::{CadSurface, Frame, NurbsSurface};

use crate::part::{Part, Rim};

/// Control points of the sheet along each side.
const SHEET: usize = 24;
/// Points on the rim the sheet goes through.
const HELD: usize = 72;

impl Part {
    /// The surface of the cap over `rim`, and whether its own normal looks
    /// out of the part.
    pub(crate) fn cap(&self, rim: &Rim) -> Result<(CadSurface, bool), String> {
        if rim.uneven <= self.tol {
            return plane(rim).map(|s| (s, true));
        }
        // the hole in the wall of a tube: the cap is the tube's own surface
        let outside: Vec<usize> = rim
            .runs()
            .filter_map(|&r| self.beside(r, false))
            .collect();
        let own = outside
            .first()
            .filter(|&&f| outside.iter().all(|&g| self.group[g] == self.group[f]));
        // or the surface of the CAD file that closes it
        for f in own.copied().into_iter().chain(self.cap_face(rim)) {
            let face = &self.brep.faces[f];
            let on = rim.loops.iter().flat_map(|l| self.round(l)).all(|i| {
                let p = self.mesh.points[i];
                face.surface
                    .closest(p)
                    .is_some_and(|(q, _)| (q - p).length() <= 10.0 * self.tol)
            });
            let looks = face
                .surface
                .closest(rim.centre)
                .map_or(0.0, |(_, n)| n.dot(rim.out));
            if on && looks.abs() > 0.3 {
                return Ok((face.surface.clone(), looks > 0.0));
            }
        }
        if rim.uneven <= 0.01 * rim.diameter() && rim.uneven <= 20.0 * self.tol {
            return plane(rim).map(|s| (s, true));
        }
        self.sheet(rim).map(|s| (s, true))
    }

    /// A smooth sheet through a rim: the thin plate spline (Duchon 1977)
    /// that has the rim's height over its mean plane, as a B-spline
    /// surface over that plane that reaches past the rim.
    fn sheet(&self, rim: &Rim) -> Result<CadSurface, String> {
        let frame = Frame::from_axes(rim.centre, rim.out, across(rim.out))
            .ok_or("an opening has no direction")?;
        let bad = || {
            format!(
                "the opening at {} is bent too much for a smooth cap; choose a flatter rim, or close it with a surface in the CAD program",
                crate::part::place(rim.centre)
            )
        };
        // points on the exact edges, evenly spread
        let total: usize = rim.runs().count();
        let each = HELD.div_ceil(total.max(1)).max(4);
        let mut held: Vec<Vec3> = Vec::new();
        for &(e, fw) in &rim.loops[0] {
            let c = &self.brep.edges[e].curve;
            let (a, b) = c.domain();
            for k in 0..each {
                let x = k as f64 / each as f64;
                let x = if fw { x } else { 1.0 - x };
                held.push(frame.local(c.point(a + (b - a) * x)));
            }
        }
        // the rim must be a simple line over the plane: it turns once about
        // the middle without going back
        let mut turned = 0.0;
        for i in 0..held.len() {
            let (p, q) = (held[i], held[(i + 1) % held.len()]);
            let way = (p.x * q.y - p.y * q.x).atan2(p.x * q.x + p.y * q.y);
            if way < -1e-6 {
                return Err(bad());
            }
            turned += way;
        }
        if (turned - std::f64::consts::TAU).abs() > 1e-3 {
            return Err(bad());
        }
        let reach = held
            .iter()
            .fold(0.0f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
        let scale = 1.0 / reach;
        let kernel = |dx: f64, dy: f64| {
            let r2 = dx * dx + dy * dy;
            if r2 > 0.0 { r2 * r2.ln() } else { 0.0 }
        };
        let n = held.len();
        let m = n + 3;
        let mut a = vec![vec![0.0; m + 1]; m];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = kernel(
                    (held[i].x - held[j].x) * scale,
                    (held[i].y - held[j].y) * scale,
                );
            }
            let row = [1.0, held[i].x * scale, held[i].y * scale];
            for (k, x) in row.into_iter().enumerate() {
                a[i][n + k] = x;
                a[n + k][i] = x;
            }
            a[i][m] = held[i].z * scale;
        }
        let w = solve(a).ok_or_else(bad)?;
        let height = |x: f64, y: f64| {
            let mut z = w[n] + w[n + 1] * x + w[n + 2] * y;
            for (p, w) in held.iter().zip(&w) {
                z += w * kernel(x - p.x * scale, y - p.y * scale);
            }
            z
        };
        // the spline's values on a grid, turned into the control points of a
        // cubic B-spline that takes them
        let half = 1.1;
        let at = |i: usize| -half + 2.0 * half * i as f64 / (SHEET - 1) as f64;
        let mut z: Vec<Vec<f64>> = (0..SHEET)
            .map(|i| (0..SHEET).map(|j| height(at(i), at(j))).collect())
            .collect();
        let knots = clamped(SHEET);
        let through = Through::new(&knots, SHEET).ok_or_else(bad)?;
        for row in &mut z {
            *row = through.controls(row);
        }
        for j in 0..SHEET {
            let column: Vec<f64> = z.iter().map(|r| r[j]).collect();
            for (r, c) in z.iter_mut().zip(through.controls(&column)) {
                r[j] = c;
            }
        }
        // x and y run evenly with the parameters
        let line: Vec<f64> = (0..SHEET).map(at).collect();
        let xy = through.controls(&line);
        let mut points = Vec::with_capacity(SHEET * SHEET);
        for i in 0..SHEET {
            for j in 0..SHEET {
                points.push(frame.global(Vec3::new(
                    xy[i] * reach,
                    xy[j] * reach,
                    z[i][j] * reach,
                )));
            }
        }
        let weights = vec![1.0; points.len()];
        NurbsSurface::new(
            3,
            3,
            SHEET,
            SHEET,
            points,
            weights,
            knots.clone(),
            knots,
        )
        .map(|s| CadSurface::Nurbs(Box::new(s)))
        .ok_or_else(bad)
    }
}

/// A direction that is not along `z`.
pub(crate) fn across(z: Vec3) -> Vec3 {
    if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    }
}

fn plane(rim: &Rim) -> Result<CadSurface, String> {
    Frame::from_axes(rim.centre, rim.out, across(rim.out))
        .map(|frame| CadSurface::Plane { frame })
        .ok_or_else(|| "an opening has no direction".into())
}

/// The clamped knots of a cubic with `n` control points over 0 to 1.
fn clamped(n: usize) -> Vec<f64> {
    let spans = n - 3;
    let mut k = vec![0.0; 3];
    k.extend((0..=spans).map(|i| i as f64 / spans as f64));
    k.extend([1.0; 3]);
    k
}

/// The matrix that turns values at even parameters into control points.
struct Through(Vec<Vec<f64>>);

impl Through {
    fn new(knots: &[f64], n: usize) -> Option<Self> {
        // the values of the basis functions at the even parameters
        let row = |i: usize| -> Vec<f64> {
            let u = i as f64 / (n - 1) as f64;
            let mut b: Vec<f64> = (0..knots.len() - 1)
                .map(|k| {
                    let last = u >= 1.0 && knots[k] < 1.0 && knots[k + 1] >= 1.0;
                    f64::from(u8::from((knots[k] <= u && u < knots[k + 1]) || last))
                })
                .collect();
            for p in 1..=3 {
                for k in 0..b.len() - p {
                    let part = |x: f64, d: f64| if d > 0.0 { x / d } else { 0.0 };
                    b[k] = part(u - knots[k], knots[k + p] - knots[k]) * b[k]
                        + part(knots[k + p + 1] - u, knots[k + p + 1] - knots[k + 1]) * b[k + 1];
                }
            }
            b.truncate(n);
            b
        };
        // its inverse, column by column
        let base: Vec<Vec<f64>> = (0..n).map(row).collect();
        let mut inverse = vec![vec![0.0; n]; n];
        for c in 0..n {
            let mut a = base.clone();
            for (r, line) in a.iter_mut().enumerate() {
                line.push(if r == c { 1.0 } else { 0.0 });
            }
            for (r, x) in solve(a)?.into_iter().enumerate() {
                inverse[r][c] = x;
            }
        }
        Some(Self(inverse))
    }

    fn controls(&self, values: &[f64]) -> Vec<f64> {
        self.0
            .iter()
            .map(|r| r.iter().zip(values).map(|(a, b)| a * b).sum())
            .collect()
    }
}

/// The solution of a linear system given with its right side as the last
/// column (Gauss with row exchange); `None` for a singular one.
fn solve(mut a: Vec<Vec<f64>>) -> Option<Vec<f64>> {
    let n = a.len();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c].abs() < 1e-13 {
            return None;
        }
        a.swap(c, p);
        let (above, below) = a.split_at_mut(c + 1);
        let pivot = &above[c];
        for row in below {
            let f = row[c] / pivot[c];
            if f != 0.0 {
                for (x, y) in row[c..].iter_mut().zip(&pivot[c..]) {
                    *x -= f * y;
                }
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let s: f64 = (i + 1..n).map(|j| a[i][j] * x[j]).sum();
        x[i] = (a[i][n] - s) / a[i][i];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}
