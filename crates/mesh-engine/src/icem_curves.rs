//! Curves of an ICEM CFD `.tin` geometry file, for the edges of an imported
//! blocking: the `bspline` and `unstruct_curve` records under `define_curve`
//! (layout read from the maintainer's files, see `research/icem-blk-format.md`),
//! sampled as polylines, and the piece of one between two block vertices.

use std::collections::HashMap;

type P = [f64; 3];

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn distance(a: P, b: P) -> f64 {
    dist(a, b)
}

/// The point of `poly` nearest to `p`, and its distance.
pub fn nearest(poly: &[P], p: P) -> Option<(P, f64)> {
    if poly.len() < 2 {
        return None;
    }
    let mut cum = vec![0.0];
    for w in poly.windows(2) {
        cum.push(cum.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
    }
    let (s, d) = locate(poly, &cum, p);
    Some((at(poly, &cum, s), d))
}

fn dist(a: P, b: P) -> f64 {
    let d = sub(a, b);
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Every curve of the file by name, as a polyline in the file's units.
pub fn read_curves(tin: &str) -> HashMap<String, Vec<P>> {
    let lines: Vec<&str> = tin.lines().collect();
    let mut out = HashMap::new();
    let mut i = 0;
    while i < lines.len() {
        let t: Vec<&str> = lines[i].split_whitespace().collect();
        i += 1;
        if t.first() != Some(&"define_curve") {
            continue;
        }
        let Some(name) = t
            .iter()
            .position(|w| *w == "name")
            .and_then(|k| t.get(k + 1))
        else {
            continue;
        };
        let mut j = i;
        while j < lines.len() && lines[j].trim().is_empty() {
            j += 1;
        }
        let Some(head) = lines.get(j) else { continue };
        let h: Vec<&str> = head.split_whitespace().collect();
        if h.first() == Some(&"bspline") {
            if let Some((poly, used)) = read_bspline(&lines[j + 1..]) {
                out.insert((*name).to_string(), poly);
                i = j + 1 + used;
            }
        } else if h.first() == Some(&"unstruct_curve") {
            let n: usize = h
                .iter()
                .position(|w| *w == "n_points")
                .and_then(|k| h.get(k + 1))
                .and_then(|s| s.parse().ok())
                .unwrap_or(0);
            let pts: Vec<P> = lines[j + 1..]
                .iter()
                .take(n)
                .filter_map(|l| {
                    let v: Vec<f64> = l
                        .split_whitespace()
                        .filter_map(|s| s.parse().ok())
                        .collect();
                    (v.len() >= 3).then(|| [v[0], v[1], v[2]])
                })
                .collect();
            let m: usize = h
                .iter()
                .position(|w| *w == "n_edges")
                .and_then(|k| h.get(k + 1))
                .and_then(|s| s.parse().ok())
                .unwrap_or(0);
            let edges: Vec<(usize, usize)> = lines[(j + 1 + n).min(lines.len())..]
                .iter()
                .take(m)
                .filter_map(|l| {
                    let v: Vec<usize> = l
                        .split_whitespace()
                        .filter_map(|s| s.parse().ok())
                        .collect();
                    (v.len() >= 2).then(|| (v[0], v[1]))
                })
                .collect();
            if pts.len() == n && n >= 2 {
                out.insert((*name).to_string(), chain(&pts, &edges));
            }
            i = j + 1 + n + m;
        }
    }
    out
}

/// The points of an `unstruct_curve` in the order its edges join them (the
/// file lists some out of order): from an end (a point on one edge) along
/// the edges; as listed when the edges do not form one chain.
fn chain(pts: &[P], edges: &[(usize, usize)]) -> Vec<P> {
    let n = pts.len();
    let mut next: Vec<Vec<usize>> = vec![Vec::new(); n];
    for &(a, b) in edges {
        if a < n && b < n && a != b {
            next[a].push(b);
            next[b].push(a);
        }
    }
    if edges.is_empty() || next.iter().any(|v| v.len() > 2) {
        return pts.to_vec();
    }
    let start = (0..n).find(|&k| next[k].len() == 1).unwrap_or(0);
    let mut order = vec![start];
    let mut seen = vec![false; n];
    seen[start] = true;
    let mut at = start;
    while let Some(&k) = next[at].iter().find(|&&k| !seen[k]) {
        seen[k] = true;
        order.push(k);
        at = k;
    }
    // a closed chain ends where it began
    if next[start].len() == 2 && order.len() == n {
        order.push(start);
    }
    if order.len() < n {
        return pts.to_vec();
    }
    order.iter().map(|&k| pts[k]).collect()
}

fn numbers(l: &str) -> Vec<f64> {
    l.split(|c: char| c == ',' || c.is_whitespace())
        .filter(|s| !s.is_empty())
        .filter_map(|s| s.parse().ok())
        .collect()
}

/// `n,order,rational`, `n + order` knots (any number of lines), `n` points.
fn read_bspline(lines: &[&str]) -> Option<(Vec<P>, usize)> {
    let head = numbers(lines.first()?);
    let (n, order, rational) = (
        *head.first()? as usize,
        *head.get(1)? as usize,
        *head.get(2)?,
    );
    let want = n + order;
    let mut knots: Vec<f64> = Vec::new();
    let mut k = 1;
    while knots.len() < want {
        knots.extend(numbers(lines.get(k)?));
        k += 1;
    }
    if knots.len() != want || n < order || order < 2 {
        return None;
    }
    let mut ctrl: Vec<[f64; 4]> = Vec::new();
    for l in lines.get(k..k + n)? {
        let v = numbers(l);
        if v.len() < 3 {
            return None;
        }
        let w = if rational != 0.0 && v.len() >= 4 {
            v[3]
        } else {
            1.0
        };
        ctrl.push([v[0], v[1], v[2], w]);
    }
    let (t0, t1) = (knots[order - 1], knots[n]);
    let samples = (8 * n).max(32);
    let mut poly = Vec::with_capacity(samples + 1);
    for s in 0..=samples {
        let t = t0 + (t1 - t0) * s as f64 / samples as f64;
        poly.push(de_boor(&knots, &ctrl, order - 1, t));
    }
    Some((poly, k + n - 1))
}

fn de_boor(knots: &[f64], ctrl: &[[f64; 4]], degree: usize, t: f64) -> P {
    let n = ctrl.len();
    let mut span = degree;
    while span + 1 < n && t >= knots[span + 1] {
        span += 1;
    }
    let mut d: Vec<[f64; 4]> = (0..=degree)
        .map(|j| {
            let c = ctrl[span - degree + j];
            [c[0] * c[3], c[1] * c[3], c[2] * c[3], c[3]]
        })
        .collect();
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let lo = knots[span - degree + j];
            let hi = knots[span + 1 + j - r];
            let a = if hi > lo { (t - lo) / (hi - lo) } else { 0.0 };
            let prev = d[j - 1];
            for (x, y) in d[j].iter_mut().zip(prev) {
                *x = (1.0 - a) * y + a * *x;
            }
        }
    }
    let r = d[degree];
    [r[0] / r[3], r[1] / r[3], r[2] / r[3]]
}

/// The members of a composite curve as one polyline (each member turned to
/// continue the one before it).
pub fn join(members: &[&Vec<P>]) -> Vec<P> {
    let mut out: Vec<P> = Vec::new();
    for m in members {
        let mut m: Vec<P> = (*m).clone();
        if let Some(&end) = out.last()
            && dist(m[0], end) > dist(*m.last().unwrap_or(&m[0]), end)
        {
            m.reverse();
        }
        if out.is_empty() && members.len() > 1 {
            // orient the first member towards the second
            let next = members[1];
            let (a, b) = (next[0], *next.last().unwrap_or(&next[0]));
            let far = |p: P| dist(p, a).min(dist(p, b));
            if far(m[0]) < far(*m.last().unwrap_or(&m[0])) {
                m.reverse();
            }
        }
        out.extend(m);
    }
    out
}

/// Arc length along `poly` of the point nearest to `p`, and its distance.
fn locate(poly: &[P], cum: &[f64], p: P) -> (f64, f64) {
    let mut best = (0.0, f64::INFINITY);
    for s in 0..poly.len() - 1 {
        let (a, b) = (poly[s], poly[s + 1]);
        let ab = sub(b, a);
        let l2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
        let ap = sub(p, a);
        let u = if l2 > 0.0 {
            ((ap[0] * ab[0] + ap[1] * ab[1] + ap[2] * ab[2]) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let q = [a[0] + u * ab[0], a[1] + u * ab[1], a[2] + u * ab[2]];
        let d = dist(p, q);
        if d < best.1 {
            best = (cum[s] + u * l2.sqrt(), d);
        }
    }
    best
}

fn at(poly: &[P], cum: &[f64], s: f64) -> P {
    let k = cum.partition_point(|&c| c <= s).clamp(1, poly.len() - 1);
    let (c0, c1) = (cum[k - 1], cum[k]);
    let u = if c1 > c0 { (s - c0) / (c1 - c0) } else { 0.0 };
    let (a, b) = (poly[k - 1], poly[k]);
    [
        a[0] + u * (b[0] - a[0]),
        a[1] + u * (b[1] - a[1]),
        a[2] + u * (b[2] - a[2]),
    ]
}

/// Points of `poly` between the points nearest to `a` and `z`, from `a` to
/// `z`, `count` of them evenly in arc length; `None` when the piece is
/// nearly straight or `a` or `z` is far from the curve (more than a tenth
/// of the distance between them).
pub fn piece(poly: &[P], a: P, z: P, count: usize) -> Option<Vec<P>> {
    if poly.len() < 2 {
        return None;
    }
    let mut cum = vec![0.0];
    for w in poly.windows(2) {
        cum.push(cum.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
    }
    let total = *cum.last()?;
    let chord = dist(a, z);
    if chord <= 0.0 || total <= 0.0 {
        return None;
    }
    let ((sa, da), (sz, dz)) = (locate(poly, &cum, a), locate(poly, &cum, z));
    if da > 0.1 * chord.max(1e-12) + 1e-9 * total || dz > 0.1 * chord.max(1e-12) + 1e-9 * total {
        return None;
    }
    let closed = dist(poly[0], poly[poly.len() - 1]) < 1e-6 * total;
    let direct = (sz - sa).abs();
    let (from, len, wrap) = if closed && total - direct < direct {
        // the short way round the seam
        if sz > sa {
            (sa, total - direct, -1.0)
        } else {
            (sa, total - direct, 1.0)
        }
    } else {
        (sa, direct, if sz >= sa { 1.0 } else { -1.0 })
    };
    // a piece much longer than its chord runs back and forth (a curve whose
    // members or points do not join in order): not a curve for this edge
    if len > 2.0 * chord {
        return None;
    }
    let pt = |t: f64| -> P {
        let s = from + wrap * t * len;
        at(poly, &cum, s.rem_euclid(total))
    };
    let mid: Vec<P> = (1..=count)
        .map(|k| pt(k as f64 / (count + 1) as f64))
        .collect();
    let ab = sub(z, a);
    let l2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
    // the points must advance from a to z (a piece that starts backwards or
    // turns back would fold the blocks at its ends)
    let mut last = 0.0;
    for &m in &mid {
        let am = sub(m, a);
        let t = (am[0] * ab[0] + am[1] * ab[1] + am[2] * ab[2]) / l2;
        if t <= last || t >= 1.0 {
            return None;
        }
        last = t;
    }
    // nearly straight: the points lie within 1e-3 of the chord
    let off = mid
        .iter()
        .map(|&p| {
            let ap = sub(p, a);
            let u = (ap[0] * ab[0] + ap[1] * ab[1] + ap[2] * ab[2]) / l2;
            dist(p, [a[0] + u * ab[0], a[1] + u * ab[1], a[2] + u * ab[2]])
        })
        .fold(0.0, f64::max);
    (off > 1e-3 * chord).then_some(mid)
}

/// The point at the fraction `u` of the arc length of `poly` between the
/// points nearest to `a` and `z` (the short way round a closed curve);
/// `None` when `a` or `z` lies farther than a tenth of their distance from it.
pub fn along(poly: &[P], a: P, z: P, u: f64) -> Option<P> {
    if poly.len() < 2 {
        return None;
    }
    let mut cum = vec![0.0];
    for w in poly.windows(2) {
        cum.push(cum.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
    }
    let total = *cum.last()?;
    let chord = dist(a, z);
    if chord <= 0.0 || total <= 0.0 {
        return None;
    }
    let ((sa, da), (sz, dz)) = (locate(poly, &cum, a), locate(poly, &cum, z));
    if da > 0.1 * chord || dz > 0.1 * chord {
        return None;
    }
    let closed = dist(poly[0], poly[poly.len() - 1]) < 1e-6 * total;
    let direct = sz - sa;
    let span = if closed && total - direct.abs() < direct.abs() {
        -(total - direct.abs()) * direct.signum()
    } else {
        direct
    };
    if span.abs() > 2.0 * chord {
        return None;
    }
    Some(at(poly, &cum, (sa + u * span).rem_euclid(total)))
}

/// A `.tin` surface as triangles (its trim is not applied), in file units.
pub struct Surface {
    pub name: String,
    tris: Vec<[P; 3]>,
    lo: P,
    hi: P,
}

/// Every `bspline` surface of the file (`define_surface … name N`, then an
/// optional trim, then `bspline` with `nu,nv,order_u,order_v,rational`,
/// the knots of u then v and `nu·nv` points), tessellated.
pub fn read_surfaces(tin: &str) -> Vec<Surface> {
    let lines: Vec<&str> = tin.lines().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let t: Vec<&str> = lines[i].split_whitespace().collect();
        i += 1;
        if t.first() != Some(&"define_surface") {
            continue;
        }
        let Some(name) = t
            .iter()
            .position(|w| *w == "name")
            .and_then(|k| t.get(k + 1))
        else {
            continue;
        };
        let mut j = i;
        while j < lines.len() && !lines[j].starts_with("define_") {
            if lines[j].starts_with("unstruct_mesh") {
                out.extend(read_mesh_surface(&lines[j..], name));
                break;
            }
            if lines[j].trim() == "bspline" && numbers(lines.get(j + 1).unwrap_or(&"")).len() == 5 {
                if let Some(s) = read_bspline_surface(&lines[j + 1..], name) {
                    out.push(s);
                }
                break;
            }
            j += 1;
        }
        i = j;
    }
    out
}

/// `unstruct_mesh n_points P n_triangles T`, then the points and the
/// triangles (three point numbers from 0).
fn read_mesh_surface(lines: &[&str], name: &str) -> Option<Surface> {
    let t: Vec<&str> = lines.first()?.split_whitespace().collect();
    let count = |key: &str| -> Option<usize> {
        let k = t.iter().position(|w| *w == key)?;
        t.get(k + 1)?.parse().ok()
    };
    let (n, m) = (count("n_points")?, count("n_triangles")?);
    let points: Vec<P> = lines
        .get(1..n.checked_add(1)?)?
        .iter()
        .map(|l| {
            let mut v = l.split_whitespace().map(|x| x.parse::<f64>().ok());
            Some([v.next()??, v.next()??, v.next()??])
        })
        .collect::<Option<_>>()?;
    let tris: Vec<[P; 3]> = lines
        .get(n + 1..n.checked_add(m)?.checked_add(1)?)?
        .iter()
        .map(|l| {
            let mut v = l
                .split_whitespace()
                .map(|x| points.get(x.parse::<usize>().ok()?).copied());
            Some([v.next()??, v.next()??, v.next()??])
        })
        .collect::<Option<_>>()?;
    Some(Surface::new(name.to_string(), tris))
}

impl Surface {
    fn new(name: String, tris: Vec<[P; 3]>) -> Self {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in tris.iter().flatten() {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        Self { name, tris, lo, hi }
    }
}

fn read_bspline_surface(lines: &[&str], name: &str) -> Option<Surface> {
    let h = numbers(lines.first()?);
    let (nu, nv, ou, ov, rational) = (
        h[0] as usize,
        h[1] as usize,
        h[2] as usize,
        h[3] as usize,
        h[4],
    );
    if nu < ou || nv < ov || ou < 2 || ov < 2 {
        return None;
    }
    let want = nu + ou + nv + ov;
    let mut knots = Vec::new();
    let mut k = 1;
    while knots.len() < want {
        knots.extend(numbers(lines.get(k)?));
        k += 1;
    }
    if knots.len() != want {
        return None;
    }
    let (ku, kv) = knots.split_at(nu + ou);
    let mut ctrl = Vec::with_capacity(nu * nv);
    for l in lines.get(k..k + nu * nv)? {
        let v = numbers(l);
        if v.len() < 3 {
            return None;
        }
        let w = if rational != 0.0 && v.len() >= 4 {
            v[3]
        } else {
            1.0
        };
        ctrl.push([v[0], v[1], v[2], w]);
    }
    let su = (3 * nu).clamp(8, 48);
    let sv = (3 * nv).clamp(8, 48);
    let grid = |u_fast: bool| -> Vec<P> {
        let mut g = Vec::with_capacity((su + 1) * (sv + 1));
        for b in 0..=sv {
            let v = kv[ov - 1] + (kv[nv] - kv[ov - 1]) * b as f64 / sv as f64;
            for a in 0..=su {
                let u = ku[ou - 1] + (ku[nu] - ku[ou - 1]) * a as f64 / su as f64;
                let col: Vec<[f64; 4]> = (0..nv)
                    .map(|jv| {
                        let row: Vec<[f64; 4]> = (0..nu)
                            .map(|iu| {
                                if u_fast {
                                    ctrl[iu + nu * jv]
                                } else {
                                    ctrl[jv + nv * iu]
                                }
                            })
                            .collect();
                        let p = de_boor(ku, &row, ou - 1, u);
                        let w = weight(ku, &row, ou - 1, u);
                        [p[0] * w, p[1] * w, p[2] * w, w]
                    })
                    .collect();
                // the homogeneous column back to points with weights for de Boor
                let col_pw: Vec<[f64; 4]> = col
                    .iter()
                    .map(|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3], c[3]])
                    .collect();
                g.push(de_boor(kv, &col_pw, ov - 1, v));
            }
        }
        g
    };
    let length = |g: &[P]| -> f64 {
        let mut s = 0.0;
        for b in 0..=sv {
            for a in 0..su {
                s += dist(g[a + (su + 1) * b], g[a + 1 + (su + 1) * b]);
            }
        }
        for b in 0..sv {
            for a in 0..=su {
                s += dist(g[a + (su + 1) * b], g[a + (su + 1) * (b + 1)]);
            }
        }
        s
    };
    let (g1, g2) = (grid(true), grid(false));
    let g = if length(&g1) <= length(&g2) { g1 } else { g2 };
    let mut tris = Vec::with_capacity(2 * su * sv);
    for b in 0..sv {
        for a in 0..su {
            let q = |x: usize, y: usize| g[x + (su + 1) * y];
            tris.push([q(a, b), q(a + 1, b), q(a + 1, b + 1)]);
            tris.push([q(a, b), q(a + 1, b + 1), q(a, b + 1)]);
        }
    }
    Some(Surface::new(name.to_string(), tris))
}

/// The weight of a rational curve at `t` (1 for a plain one).
fn weight(knots: &[f64], ctrl: &[[f64; 4]], degree: usize, t: f64) -> f64 {
    let ones: Vec<[f64; 4]> = ctrl.iter().map(|c| [c[3], 0.0, 0.0, 1.0]).collect();
    de_boor(knots, &ones, degree, t)[0]
}

fn closest_on_triangle(p: P, [a, b, c]: [P; 3]) -> P {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let dot = |x: P, y: P| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return [a[0] + v * ab[0], a[1] + v * ab[1], a[2] + v * ab[2]];
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return [a[0] + w * ac[0], a[1] + w * ac[1], a[2] + w * ac[2]];
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let bc = sub(c, b);
        return [b[0] + w * bc[0], b[1] + w * bc[1], b[2] + w * bc[2]];
    }
    let denom = 1.0 / (va + vb + vc);
    let (v, w) = (vb * denom, vc * denom);
    [
        a[0] + ab[0] * v + ac[0] * w,
        a[1] + ab[1] * v + ac[1] * w,
        a[2] + ab[2] * v + ac[2] * w,
    ]
}

/// The point of the surfaces nearest to `p` within `reach`, and its distance.
pub fn nearest_on_surfaces(surfaces: &[Surface], p: P, reach: f64) -> Option<(P, f64)> {
    nearest_surface(surfaces, p, reach).map(|(q, d, _)| (q, d))
}

/// The same with the number of the surface.
pub fn nearest_surface(surfaces: &[Surface], p: P, reach: f64) -> Option<(P, f64, usize)> {
    let mut best: Option<(P, f64, usize)> = None;
    for (k, s) in surfaces.iter().enumerate() {
        if (0..3).any(|k| p[k] < s.lo[k] - reach || p[k] > s.hi[k] + reach) {
            continue;
        }
        for &t in &s.tris {
            let within = best.map_or(reach, |(_, d, _)| d);
            if away(p, &t) > within {
                continue;
            }
            let q = closest_on_triangle(p, t);
            let d = dist(p, q);
            if d <= reach && best.is_none_or(|(_, bd, _)| d < bd) {
                best = Some((q, d, k));
            }
        }
    }
    best
}

/// Several surfaces as one.
pub fn joined(surfaces: &[&Surface]) -> Surface {
    Surface::new(
        String::new(),
        surfaces
            .iter()
            .flat_map(|s| s.tris.iter().copied())
            .collect(),
    )
}

/// How far `p` is from the box of a triangle along the axis where it is
/// farthest: never more than its distance from the triangle.
fn away(p: P, t: &[P; 3]) -> f64 {
    (0..3)
        .map(|k| {
            let lo = t[0][k].min(t[1][k]).min(t[2][k]);
            let hi = t[0][k].max(t[1][k]).max(t[2][k]);
            (lo - p[k]).max(p[k] - hi)
        })
        .fold(0.0, f64::max)
}

/// The part of the surfaces within `reach` of `p`, for many searches there.
pub fn near(surfaces: &[Surface], p: P, reach: f64) -> Surface {
    let mut tris = Vec::new();
    for s in surfaces {
        if (0..3).any(|k| p[k] < s.lo[k] - reach || p[k] > s.hi[k] + reach) {
            continue;
        }
        tris.extend(
            s.tris
                .iter()
                .filter(|t| away(p, t) <= reach && dist(p, closest_on_triangle(p, **t)) <= reach),
        );
    }
    Surface::new(String::new(), tris)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_a_bspline_and_a_polyline_and_cuts_a_piece() {
        let tin = "define_curve family A tetra_size 1e+010 name C1\n\
            bspline\n4,4,0\n0,0,0,0,1\n1,1,1\n0,0,0\n1,2,0\n3,2,0\n4,0,0\n\
            define_curve family A tetra_size 1e+010 name C2\n\
            unstruct_curve n_points 3 n_edges 2\n0 0 0\n1 0 0\n2 0 0\n0 1\n1 2\n";
        let curves = read_curves(tin);
        let c1 = &curves["C1"];
        assert_eq!(c1[0], [0.0, 0.0, 0.0]);
        let end = c1[c1.len() - 1];
        assert!((end[0] - 4.0).abs() < 1e-9 && end[1].abs() < 1e-9);
        // the middle of the Bezier curve is (2, 1.5)
        let mid = c1[c1.len() / 2];
        assert!((mid[0] - 2.0).abs() < 1e-9 && (mid[1] - 1.5).abs() < 1e-9);
        assert_eq!(curves["C2"].len(), 3);
        // a piece of the curve between two of its points bends away from the chord
        let p = piece(c1, c1[10], c1[c1.len() - 10], 5).expect("bent");
        assert_eq!(p.len(), 5);
        // a straight polyline gives no curve
        assert!(piece(&curves["C2"], [0.2, 0.0, 0.0], [1.7, 0.0, 0.0], 5).is_none());
        // a point far from the curve gives none
        assert!(piece(c1, [0.0, 5.0, 0.0], [4.0, 5.0, 0.0], 5).is_none());
    }

    /// Invariant: an `unstruct_curve` follows its edges, not the order of its
    /// points. Breaking change: reading the points as listed. The test above
    /// lists them in order.
    #[test]
    fn an_unstructured_curve_is_chained_by_its_edges() {
        let tin = "define_curve family A tetra_size 1 name C\n\
            unstruct_curve n_points 4 n_edges 3\n0 0 0\n2 0 0\n1 0 0\n3 0 0\n\
            0 2\n2 1\n1 3\n";
        let x: Vec<f64> = read_curves(tin)["C"].iter().map(|p| p[0]).collect();
        assert_eq!(x, [0.0, 1.0, 2.0, 3.0]);
    }

    /// Invariant: a piece that runs back and forth between an edge's ends is
    /// not a curve for that edge. Breaking change: dropping the length or the
    /// advance check, which folds the blocks. No other test has such a curve.
    #[test]
    fn a_piece_that_runs_back_and_forth_is_refused() {
        let back = [
            [0.0, 0.0, 0.0],
            [0.6, 0.1, 0.0],
            [0.4, 0.2, 0.0],
            [1.0, 0.0, 0.0],
        ];
        assert!(piece(&back, back[0], back[3], 7).is_none());
        let long = [
            [0.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [1.0, 2.0, 0.0],
            [1.0, 0.0, 0.0],
        ];
        assert!(piece(&long, long[0], long[3], 7).is_none());
    }

    /// Invariant: split vertices can be put on a curve at a fraction of its
    /// arc length and on a `.tin` surface. Breaking change: a fraction of the
    /// chord, or a surface record that is not read.
    #[test]
    fn a_vertex_goes_onto_a_curve_and_a_surface() {
        let bent = [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 1.0, 0.0]];
        let x = along(&bent, bent[0], bent[2], 0.75).unwrap();
        assert_eq!(x, [3.0, 0.0, 0.0]);
        let tin = "define_surface height 1 name S family A\n\
            bspline\n2,2,2,2,0\n0,0,1,1\n0,0,1,1\n0,0,0\n1,0,0\n0,1,0\n1,1,0\n";
        let surfaces = read_surfaces(tin);
        let (foot, d) = nearest_on_surfaces(&surfaces, [0.25, 0.5, 0.1], 0.2).unwrap();
        assert!(distance(foot, [0.25, 0.5, 0.0]) < 1e-9 && (d - 0.1).abs() < 1e-9);
        assert!(nearest_on_surfaces(&surfaces, [0.25, 0.5, 0.3], 0.2).is_none());
    }
}
