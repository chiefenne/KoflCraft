//! Self-intersections: pairs of triangles that cross each other.
//!
//! Candidate pairs come from the box tree of `mesh-query` (boxes that
//! overlap); each pair is tested as in Möller, "A fast triangle-triangle
//! intersection test" (Journal of Graphics Tools 2, 1997): the signed
//! distances of one triangle's corners to the other's plane, then the
//! overlap of the two intervals on the line where the planes meet.
//! Coplanar pairs are tested in the plane (crossing edges or a corner
//! strictly inside). Neighbours that share an edge never count; ones that
//! share a point count only when an edge away from that point crosses.
//! Crossing pairs that share a triangle are one place.

use crate::heal::{Control, HealError, HealItem, HealKind, ItemMaker, Repair, Topology};
use crate::surface::{Point, add, cross, dot, norm, scale, sub};
use mesh_query::meet::heights;
use mesh_query::parallel::map;
use mesh_query::{Aabb, BoxTree, End, segment_triangle};
use std::collections::HashMap;

/// The segment where two triangles cross, if they do.
pub(crate) fn crossing(a: [Point; 3], b: [Point; 3]) -> Option<(Point, Point)> {
    let scale_a = edge_max(a);
    let scale_b = edge_max(b);
    let eps = 1e-10 * scale_a.max(scale_b);
    // the sides are right for needles too, whose normals are not
    let snap = |d: [f64; 3]| d.map(|d| if d.abs() < eps { 0.0 } else { d });
    let one_side = |d: [f64; 3]| d.iter().all(|&d| d > 0.0) || d.iter().all(|&d| d < 0.0);
    let db = snap(heights(&a, &b)?);
    if one_side(db) {
        return None;
    }
    let da = snap(heights(&b, &a)?);
    if one_side(da) {
        return None;
    }
    let unit = |t: [Point; 3]| {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        scale(n, 1.0 / norm(n))
    };
    let (na, nb) = (unit(a), unit(b));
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
    let eps = 1e-10 * edge_max(a).max(edge_max(b));
    let (ha, hb) = (heights(&b, &a)?, heights(&a, &b)?);
    let flat = |d: [f64; 3]| d.iter().all(|d| d.abs() <= eps);
    if flat(ha) && flat(hb) {
        let n = cross(sub(a[1], a[0]), sub(a[2], a[0]));
        return coplanar(a, b, scale(n, 1.0 / norm(n))).then_some((a[0], a[0]));
    }
    let sa = wa.iter().position(|v| wb.contains(v))?;
    let sb = wb.iter().position(|&v| v == wa[sa])?;
    // the edge opposite the shared point against the other triangle; an end
    // in its plane touches it and does not cross
    let hit = |of: [Point; 3], h: [f64; 3], shared: usize, other: [Point; 3]| {
        let (i, j) = ((shared + 1) % 3, (shared + 2) % 3);
        if h[i].abs() <= eps || h[j].abs() <= eps {
            return None;
        }
        let t = segment_triangle(of[i], of[j], &other, End::Open)?.t;
        Some(add(of[i], scale(sub(of[j], of[i]), t)))
    };
    let x = hit(a, ha, sa, b).or_else(|| hit(b, hb, sb, a))?;
    Some((a[sa], x))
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
    let boxes = live
        .iter()
        .map(|&t| Aabb::of(triangles[t as usize].map(|v| points[v as usize])))
        .collect();
    let tree = BoxTree::build(boxes, 0);
    // the crossings of live triangle `i` with those after it
    let of = |i: usize| {
        let mut found: Vec<Crossing> = Vec::new();
        let ti = live[i];
        let Some(wa) = topo.live[ti as usize] else {
            return found;
        };
        let a = triangles[ti as usize].map(|v| points[v as usize]);
        tree.for_each_overlap(&tree.boxes[i], |j| {
            if j <= i {
                return;
            }
            let tj = live[j];
            let Some(wb) = topo.live[tj as usize] else {
                return;
            };
            let common = wa.iter().filter(|v| wb.contains(v)).count();
            if common >= 2 {
                return;
            }
            let b = triangles[tj as usize].map(|v| points[v as usize]);
            let seg = if common == 1 {
                crossing_at_point(a, wa, b, wb)
            } else {
                crossing(a, b)
            };
            if let Some((p, q)) = seg {
                found.push(Crossing {
                    a: ti,
                    b: tj,
                    p,
                    q,
                    coplanar: p == q,
                });
            }
        });
        found
    };
    let mut out: Vec<Crossing> = Vec::new();
    let chunk = 1 << 17;
    let n = live.len();
    let mut start = 0;
    while start < n {
        let end = (start + chunk).min(n);
        let found = map(end - start, 512, 0, |i| of(start + i));
        out.extend(found.into_iter().flatten());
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
