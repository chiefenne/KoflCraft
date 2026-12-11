//! Self-intersections: pairs of triangles that cross each other.
//!
//! Candidate pairs come from the bounding-volume tree (boxes that
//! overlap); each pair is tested as in Möller, "A fast triangle-triangle
//! intersection test" (Journal of Graphics Tools 2, 1997): the signed
//! distances of one triangle's corners to the other's plane, then the
//! overlap of the two intervals on the line where the planes meet.
//! Coplanar pairs are tested in the plane (crossing edges or a corner
//! strictly inside). Neighbours that share an edge never count; ones that
//! share a point count only when an edge away from that point crosses.
//! Crossing pairs that share a triangle are one place.

use crate::bvh::Bvh;
use crate::heal::{Control, HealError, HealItem, HealKind, ItemMaker, Repair, Topology};
use crate::surface::{Point, cross, dot, norm, scale, sub};
use std::collections::HashMap;

/// The segment where two triangles cross, if they do.
pub(crate) fn crossing(a: [Point; 3], b: [Point; 3]) -> Option<(Point, Point)> {
    let scale_a = edge_max(a);
    let scale_b = edge_max(b);
    let eps = 1e-10 * scale_a.max(scale_b);
    let na = cross(sub(a[1], a[0]), sub(a[2], a[0]));
    let nb = cross(sub(b[1], b[0]), sub(b[2], b[0]));
    let la = norm(na);
    let lb = norm(nb);
    if la == 0.0 || lb == 0.0 {
        return None;
    }
    let na = na.map(|c| c / la);
    let nb = nb.map(|c| c / lb);
    let db = b.map(|p| dot(sub(p, a[0]), na));
    let db = db.map(|d| if d.abs() < eps { 0.0 } else { d });
    if (db[0] > 0.0 && db[1] > 0.0 && db[2] > 0.0) || (db[0] < 0.0 && db[1] < 0.0 && db[2] < 0.0) {
        return None;
    }
    let da = a.map(|p| dot(sub(p, b[0]), nb));
    let da = da.map(|d| if d.abs() < eps { 0.0 } else { d });
    if (da[0] > 0.0 && da[1] > 0.0 && da[2] > 0.0) || (da[0] < 0.0 && da[1] < 0.0 && da[2] < 0.0) {
        return None;
    }
    if db == [0.0; 3] || da == [0.0; 3] {
        return coplanar(a, b, na).then_some((a[0], a[0]));
    }
    // an edge of each lying in the other's plane: they touch along it
    // (two bodies on one edge), they do not cross
    let zeros = |d: [f64; 3]| d.iter().filter(|&&x| x == 0.0).count();
    if zeros(da) == 2 && zeros(db) == 2 {
        return None;
    }
    let sa = segment_on_plane(a, da)?;
    let sb = segment_on_plane(b, db)?;
    // both segments lie on the line where the planes meet
    let dir = cross(na, nb);
    let l = norm(dir);
    if l < 1e-12 {
        return None;
    }
    let t = |p: Point| dot(p, dir);
    let (mut a0, mut a1) = sa;
    if t(a0) > t(a1) {
        std::mem::swap(&mut a0, &mut a1);
    }
    let (mut b0, mut b1) = sb;
    if t(b0) > t(b1) {
        std::mem::swap(&mut b0, &mut b1);
    }
    let lo = if t(a0) > t(b0) { a0 } else { b0 };
    let hi = if t(a1) < t(b1) { a1 } else { b1 };
    if (t(hi) - t(lo)) / l <= eps {
        return None;
    }
    Some((lo, hi))
}

fn edge_max(a: [Point; 3]) -> f64 {
    norm(sub(a[1], a[0]))
        .max(norm(sub(a[2], a[1])))
        .max(norm(sub(a[0], a[2])))
}

/// The part of a triangle on the plane its corner distances `d` are
/// measured to.
fn segment_on_plane(a: [Point; 3], d: [f64; 3]) -> Option<(Point, Point)> {
    let mut pts: Vec<Point> = Vec::with_capacity(3);
    for i in 0..3 {
        let j = (i + 1) % 3;
        if d[i] == 0.0 {
            pts.push(a[i]);
        }
        if (d[i] > 0.0 && d[j] < 0.0) || (d[i] < 0.0 && d[j] > 0.0) {
            let s = d[i] / (d[i] - d[j]);
            pts.push([
                a[i][0] + s * (a[j][0] - a[i][0]),
                a[i][1] + s * (a[j][1] - a[i][1]),
                a[i][2] + s * (a[j][2] - a[i][2]),
            ]);
        }
    }
    match pts.len() {
        0 => None,
        1 => Some((pts[0], pts[0])),
        _ => Some((pts[0], pts[1])),
    }
}

/// Two triangles in one plane overlap with area.
fn coplanar(a: [Point; 3], b: [Point; 3], n: Point) -> bool {
    let k = (0..3)
        .max_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs()))
        .unwrap_or(2);
    let (u, v) = ((k + 1) % 3, (k + 2) % 3);
    let p = |q: Point| [q[u], q[v]];
    let a2 = a.map(p);
    let b2 = b.map(p);
    let orient = |o: [f64; 2], x: [f64; 2], y: [f64; 2]| {
        (x[0] - o[0]) * (y[1] - o[1]) - (x[1] - o[1]) * (y[0] - o[0])
    };
    let size = edge_max(a).max(edge_max(b));
    let eps = 1e-10 * size * size;
    for i in 0..3 {
        for j in 0..3 {
            let (p0, p1) = (a2[i], a2[(i + 1) % 3]);
            let (q0, q1) = (b2[j], b2[(j + 1) % 3]);
            let d1 = orient(p0, p1, q0);
            let d2 = orient(p0, p1, q1);
            let d3 = orient(q0, q1, p0);
            let d4 = orient(q0, q1, p1);
            if ((d1 > eps && d2 < -eps) || (d1 < -eps && d2 > eps))
                && ((d3 > eps && d4 < -eps) || (d3 < -eps && d4 > eps))
            {
                return true;
            }
        }
    }
    let inside = |t: [[f64; 2]; 3], q: [f64; 2]| {
        let s = orient(t[0], t[1], t[2]).signum();
        (0..3).all(|i| orient(t[i], t[(i + 1) % 3], q) * s > eps)
    };
    a2.iter().any(|&q| inside(b2, q)) || b2.iter().any(|&q| inside(a2, q))
}

/// Pairs of triangles that share exactly one welded point: an edge of one
/// away from that point crosses the other.
fn crossing_at_point(
    a: [Point; 3],
    wa: [u32; 3],
    b: [Point; 3],
    wb: [u32; 3],
) -> Option<(Point, Point)> {
    // in one plane they cross only when they overlap with area
    let na = cross(sub(a[1], a[0]), sub(a[2], a[0]));
    let nb = cross(sub(b[1], b[0]), sub(b[2], b[0]));
    let (la, lb) = (norm(na), norm(nb));
    if la == 0.0 || lb == 0.0 {
        return None;
    }
    let eps = 1e-10 * edge_max(a).max(edge_max(b));
    let flat_b = b.iter().all(|&p| (dot(sub(p, a[0]), na) / la).abs() <= eps);
    let flat_a = a.iter().all(|&p| (dot(sub(p, b[0]), nb) / lb).abs() <= eps);
    if flat_a && flat_b {
        return coplanar(a, b, scale(na, 1.0 / la)).then_some((a[0], a[0]));
    }
    let shared = wa.iter().position(|v| wb.contains(v))?;
    let sb = wb.iter().position(|&v| v == wa[shared])?;
    // the edge of `a` opposite the shared point against `b`, and back
    let hit = |t: [Point; 3], p: Point, q: Point| -> Option<Point> {
        let dir = sub(q, p);
        let len = norm(dir);
        if len == 0.0 {
            return None;
        }
        let d = crate::bvh::ray_triangle(p, dir, t[0], t[1], t[2])?;
        (d < 1.0 - 1e-9 && d > 1e-9)
            .then(|| [p[0] + d * dir[0], p[1] + d * dir[1], p[2] + d * dir[2]])
    };
    let ea = (a[(shared + 1) % 3], a[(shared + 2) % 3]);
    let eb = (b[(sb + 1) % 3], b[(sb + 2) % 3]);
    if let Some(x) = hit(b, ea.0, ea.1) {
        return Some((a[shared], x));
    }
    hit(a, eb.0, eb.1).map(|x| (a[shared], x))
}

/// Two triangles that cross, and the segment where they do (a point
/// segment for a coplanar overlap).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Crossing {
    pub a: u32,
    pub b: u32,
    pub p: Point,
    pub q: Point,
    pub coplanar: bool,
}

/// Every crossing pair of live triangles (`a < b`), sorted.
pub(crate) fn crossing_pairs(
    points: &[Point],
    triangles: &[[u32; 3]],
    topo: &Topology,
    control: Control<'_>,
    progress: (f64, f64),
) -> Result<Vec<Crossing>, HealError> {
    let live: Vec<u32> = (0..triangles.len() as u32)
        .filter(|&t| topo.live[t as usize].is_some())
        .collect();
    let sub_tris: Vec<[u32; 3]> = live.iter().map(|&t| triangles[t as usize]).collect();
    let boxes: Vec<(Point, Point)> = sub_tris
        .iter()
        .map(|t| {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &v in t {
                let p = points[v as usize];
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
            (lo, hi)
        })
        .collect();
    let bvh = Bvh::build(points, &sub_tris);
    let mut out: Vec<Crossing> = Vec::new();
    let chunk = 1 << 15;
    let n = live.len();
    let mut start = 0;
    while start < n {
        let end = (start + chunk).min(n);
        bvh.overlapping_pairs(&boxes, start..end, |i, j| {
            let (ti, tj) = (live[i as usize], live[j as usize]);
            let (Some(wa), Some(wb)) = (topo.live[ti as usize], topo.live[tj as usize]) else {
                return;
            };
            let common = wa.iter().filter(|v| wb.contains(v)).count();
            if common >= 2 {
                return;
            }
            let a = triangles[ti as usize].map(|v| points[v as usize]);
            let b = triangles[tj as usize].map(|v| points[v as usize]);
            let seg = if common == 1 {
                crossing_at_point(a, wa, b, wb)
            } else {
                crossing(a, b)
            };
            if let Some((p, q)) = seg {
                let (x, y) = (ti.min(tj), ti.max(tj));
                out.push(Crossing {
                    a: x,
                    b: y,
                    p,
                    q,
                    coplanar: p == q,
                });
            }
        });
        control.step(progress.0 + (progress.1 - progress.0) * end as f64 / n.max(1) as f64)?;
        start = end;
    }
    out.sort_unstable_by_key(|c| (c.a, c.b));
    Ok(out)
}

/// Groups crossing pairs into places: pairs that share a triangle, and
/// crossing triangles that share a welded point, are one place. Each
/// place lists its pairs (indices into `pairs`), in order.
pub(crate) fn places(pairs: &[Crossing], topo: &Topology) -> Vec<Vec<usize>> {
    let mut parent: HashMap<u32, u32> = HashMap::new();
    fn find(parent: &mut HashMap<u32, u32>, mut a: u32) -> u32 {
        while let Some(&p) = parent.get(&a) {
            if p == a {
                break;
            }
            let up = parent.get(&p).copied().unwrap_or(p);
            parent.insert(a, up);
            a = up;
        }
        a
    }
    let join = |parent: &mut HashMap<u32, u32>, a: u32, b: u32| {
        parent.entry(a).or_insert(a);
        parent.entry(b).or_insert(b);
        let (ra, rb) = (find(parent, a), find(parent, b));
        if ra != rb {
            parent.insert(ra.max(rb), ra.min(rb));
        }
    };
    for c in pairs {
        join(&mut parent, c.a, c.b);
    }
    let mut corner: Vec<(u32, u32)> = parent
        .keys()
        .flat_map(|&t| {
            topo.live[t as usize]
                .into_iter()
                .flatten()
                .map(move |v| (v, t))
        })
        .collect();
    corner.sort_unstable();
    for w in corner.windows(2) {
        if w[0].0 == w[1].0 {
            join(&mut parent, w[0].1, w[1].1);
        }
    }
    let mut by_root: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, c) in pairs.iter().enumerate() {
        by_root.entry(find(&mut parent, c.a)).or_default().push(i);
    }
    let mut out: Vec<Vec<usize>> = by_root.into_values().collect();
    out.sort_unstable_by_key(|p| p[0]);
    out
}

pub(crate) fn intersection_items(
    points: &[Point],
    triangles: &[[u32; 3]],
    topo: &Topology,
    make: &ItemMaker<'_>,
    control: Control<'_>,
) -> Result<Vec<HealItem>, HealError> {
    let pairs = crossing_pairs(points, triangles, topo, control, (0.9, 1.0))?;
    Ok(places(&pairs, topo)
        .into_iter()
        .map(|place| {
            let mut tris = Vec::new();
            let mut length = 0.0;
            for &i in &place {
                tris.push(pairs[i].a);
                tris.push(pairs[i].b);
                length += norm(sub(pairs[i].q, pairs[i].p));
            }
            make.item(
                HealKind::SelfIntersection,
                length,
                tris,
                Vec::new(),
                Vec::new(),
                Repair::RepairIntersections,
                true,
                vec![place.len() as f64, length],
            )
        })
        .collect())
}
