//! Curves of an ICEM CFD `.tin` geometry file, for the edges of an imported
//! blocking: the `bspline` and `unstruct_curve` records under `define_curve`
//! (layout read from the maintainer's files, see `research/icem-blk-format.md`),
//! sampled as polylines, and the piece of one between two block vertices.

use std::collections::HashMap;

type P = [f64; 3];

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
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
            if pts.len() == n && n >= 2 {
                out.insert((*name).to_string(), pts);
            }
            i = j + 1 + n;
        }
    }
    out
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
    let pt = |t: f64| -> P {
        let s = from + wrap * t * len;
        at(poly, &cum, s.rem_euclid(total))
    };
    let mid: Vec<P> = (1..=count)
        .map(|k| pt(k as f64 / (count + 1) as f64))
        .collect();
    // nearly straight: the points lie within 1e-3 of the chord
    let ab = sub(z, a);
    let l2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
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
}
