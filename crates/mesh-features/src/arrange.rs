//! Repairing self-intersections (HEAL-03, the maintainer's card of
//! 2026-12-11: cut first, fill where the cut fails).
//!
//! **Cut.** Every crossing triangle is split along the segments where it
//! crosses others: the segment ends become points shared by all triangles
//! they lie on (also neighbours across an edge they lie on), and each
//! triangle is triangulated again in its plane with the segments as
//! constrained edges (points inserted one by one, Lawson's flips, the
//! segments recovered by flips as in Sloan, "A fast algorithm for
//! generating constrained Delaunay triangulations", Computers and
//! Structures 1993). Then every triangle of the pieces involved is kept
//! when the winding number is 0 just outside it and at least 1 just
//! inside: the outer boundary of the solid, as in Zhou, Grinspun, Zorin
//! and Jacobson, "Mesh arrangements for solid geometry" (SIGGRAPH 2016),
//! with the winding number counted by signed ray crossings.
//!
//! **Fill.** A place whose cut fails (a piece is open, triangles overlap
//! in one plane, three surfaces meet in a point, a triangulation or the
//! check after it fails) loses its crossing triangles and its holes are
//! filled smoothly instead; the report says so for each place.

use crate::bvh::Bvh;
use crate::heal::{Fill, HealOptions, bounds_of, check, topology};
use crate::intersect::{Crossing, crossing_pairs, places};
use crate::repair::{RepairError, Repaired, fill_hole, weld};
use crate::surface::{NONE, Point, add, cross, dot, norm, scale, sub};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// How a place of crossing triangles was repaired.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IntersectionFix {
    /// Cut along the crossing; the parts inside the solid were dropped.
    Cut,
    /// The crossing triangles were removed and the holes filled.
    Filled,
    /// Neither worked: the place is left as it was.
    Left,
}

/// One place of [`repair_intersections`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlaceRepair {
    /// The crossing triangles of the place, numbered as in the input.
    pub triangles: Vec<u32>,
    pub fix: IntersectionFix,
    /// Why the cut was not used (empty when it was).
    pub reason: String,
}

/// Repairs every place of crossing triangles: an exact cut where it
/// works, removal and a smooth fill where it does not. The input is
/// welded first with the tolerance of `options`.
pub fn repair_intersections(
    points: &[Point],
    triangles: &[[u32; 3]],
    options: &HealOptions<'_>,
) -> Result<(Repaired, Vec<PlaceRepair>), RepairError> {
    let all = bounds_of(points, triangles.iter().flatten().copied());
    let diagonal = if triangles.is_empty() {
        0.0
    } else {
        norm(sub(all[1], all[0]))
    };
    let tol = options.weld_tol.unwrap_or(1e-6 * diagonal);
    let welded = weld(points, triangles, tol);
    let (wp, wt) = (&welded.points, &welded.triangles);
    let identity: Vec<u32> = (0..wp.len() as u32).collect();
    let (topo, _) = topology(wt, &identity);
    let pairs =
        crossing_pairs(wp, wt, &topo, options.control, (0.0, 0.3)).map_err(RepairError::Check)?;
    if pairs.is_empty() {
        return Ok((welded, Vec::new()));
    }
    let place_list = places(&pairs, &topo);
    let eps = 1e-9 * diagonal;

    // pieces (shared points) and which are closed
    let piece = pieces(wp.len(), wt, &topo.live);
    let mut open_piece: BTreeSet<u32> = BTreeSet::new();
    {
        let mut i = 0;
        let uses = &topo.uses;
        while i < uses.len() {
            let mut j = i + 1;
            while j < uses.len() && uses[j].0 == uses[i].0 && uses[j].1 == uses[i].1 {
                j += 1;
            }
            if j - i != 2 {
                for u in &uses[i..j] {
                    open_piece.insert(piece[u.2 as usize]);
                }
            }
            i = j;
        }
    }
    let mut failed: BTreeMap<usize, String> = BTreeMap::new();
    for (k, place) in place_list.iter().enumerate() {
        if place.iter().any(|&i| pairs[i].coplanar) {
            failed.insert(k, "triangles overlap in one plane".into());
        } else if place.iter().any(|&i| {
            open_piece.contains(&piece[pairs[i].a as usize])
                || open_piece.contains(&piece[pairs[i].b as usize])
        }) {
            failed.insert(
                k,
                "a crossing piece is not closed, so inside and outside are unknown".into(),
            );
        }
    }

    // cut the places that may be cut; a place that fails is taken out and
    // the rest cut again
    let mut result = None;
    for _round in 0..4 {
        let chosen: Vec<usize> = (0..place_list.len())
            .filter(|k| !failed.contains_key(k))
            .collect();
        if chosen.is_empty() {
            break;
        }
        let cutting = cut(
            wp,
            wt,
            &topo,
            &pairs,
            &place_list,
            &chosen,
            &piece,
            eps,
            diagonal,
            options.control,
        )
        .map_err(RepairError::Check)?;
        match cutting {
            Err(bad) => {
                for (k, why) in bad {
                    failed.insert(k, why);
                }
            }
            Ok(cutting) => {
                // the check after the cut: no crossing, hole or
                // non-manifold edge may stay at a cut place
                let report = check(
                    &cutting.points,
                    &cutting.triangles,
                    &HealOptions {
                        weld_tol: Some(eps),
                        patches: None,
                        cad_faces: None,
                        ..*options
                    },
                )
                .map_err(RepairError::Check)?;
                if std::env::var_os("KOFL_TRACE").is_some() {
                    for i in report.items() {
                        eprintln!(
                            "after cut: {:?} size {:e} tris {:?} at {:?}",
                            i.kind, i.size, i.triangles, i.at
                        );
                    }
                }
                let mut bad: BTreeMap<usize, String> = BTreeMap::new();
                let place_of = place_of_triangles(&pairs, &place_list);
                for item in report
                    .self_intersections
                    .iter()
                    .chain(&report.holes)
                    .chain(&report.open_borders)
                    .chain(&report.non_manifold)
                {
                    for &t in &item.triangles {
                        let from = cutting.triangle_from[t as usize];
                        if from == NONE {
                            continue;
                        }
                        // the place of the triangle, or of a place whose
                        // piece it belongs to
                        if let Some(&k) = place_of.get(&from) {
                            if chosen.contains(&k) {
                                bad.insert(k, format!("the cut left {:?}", item.kind));
                            }
                        } else {
                            for &k in &chosen {
                                let p0 = piece[pairs[place_list[k][0]].a as usize];
                                if piece[from as usize] == p0 {
                                    bad.insert(k, format!("the cut left {:?}", item.kind));
                                }
                            }
                        }
                    }
                }
                if bad.is_empty() {
                    result = Some(cutting);
                    break;
                }
                failed.extend(bad);
            }
        }
    }
    let mut current = result.unwrap_or_else(|| Repaired {
        points: wp.clone(),
        triangles: wt.clone(),
        point_from: identity.clone(),
        triangle_from: (0..wt.len() as u32).collect(),
    });

    // fill: the crossing triangles of failed places go, their holes are
    // filled smoothly (flat when the smooth fill is refused)
    let mut outcome: BTreeMap<usize, (IntersectionFix, String)> = BTreeMap::new();
    if !failed.is_empty() {
        let mut gone: BTreeSet<u32> = BTreeSet::new();
        for &k in failed.keys() {
            for &i in &place_list[k] {
                gone.insert(pairs[i].a);
                gone.insert(pairs[i].b);
            }
        }
        let keep: Vec<usize> = (0..current.triangles.len())
            .filter(|&t| {
                let f = current.triangle_from[t];
                f == NONE || !gone.contains(&f)
            })
            .collect();
        let mut next = Repaired {
            points: current.points.clone(),
            triangles: keep.iter().map(|&t| current.triangles[t]).collect(),
            point_from: current.point_from.clone(),
            triangle_from: keep.iter().map(|&t| current.triangle_from[t]).collect(),
        };
        let holes = check(
            &next.points,
            &next.triangles,
            &HealOptions {
                weld_tol: Some(eps),
                self_intersections: false,
                patches: None,
                cad_faces: None,
                ..*options
            },
        )
        .map_err(RepairError::Check)?
        .holes;
        let mut fill_ok = true;
        for hole in holes {
            let smooth = fill_hole(&next.points, &next.triangles, &hole.points, Fill::Smooth);
            let filled = match smooth {
                Ok(r) => Ok(r),
                Err(_) => fill_hole(&next.points, &next.triangles, &hole.points, Fill::Flat),
            };
            match filled {
                Ok(r) => {
                    let mut point_from = next.point_from.clone();
                    point_from.extend(r.point_from[next.points.len()..].iter().copied());
                    let mut triangle_from = next.triangle_from.clone();
                    triangle_from.extend(r.triangle_from[next.triangles.len()..].iter().copied());
                    next = Repaired {
                        points: r.points,
                        triangles: r.triangles,
                        point_from,
                        triangle_from,
                    };
                }
                Err(_) => fill_ok = false,
            }
        }
        for (k, why) in &failed {
            let fix = if fill_ok {
                IntersectionFix::Filled
            } else {
                IntersectionFix::Left
            };
            outcome.insert(k.to_owned(), (fix, why.clone()));
        }
        current = next;
    }
    let report: Vec<PlaceRepair> = place_list
        .iter()
        .enumerate()
        .map(|(k, place)| {
            let mut tris: Vec<u32> = place
                .iter()
                .flat_map(|&i| [pairs[i].a, pairs[i].b])
                .map(|t| welded.triangle_from[t as usize])
                .collect();
            tris.sort_unstable();
            tris.dedup();
            let (fix, reason) = outcome
                .get(&k)
                .cloned()
                .unwrap_or((IntersectionFix::Cut, String::new()));
            PlaceRepair {
                triangles: tris,
                fix,
                reason,
            }
        })
        .collect();
    // maps back to the input
    let out = Repaired {
        point_from: current
            .point_from
            .iter()
            .map(|&p| {
                if p == NONE {
                    NONE
                } else {
                    welded.point_from[p as usize]
                }
            })
            .collect(),
        triangle_from: current
            .triangle_from
            .iter()
            .map(|&t| {
                if t == NONE {
                    NONE
                } else {
                    welded.triangle_from[t as usize]
                }
            })
            .collect(),
        points: current.points,
        triangles: current.triangles,
    };
    Ok((out, report))
}

fn place_of_triangles(pairs: &[Crossing], place_list: &[Vec<usize>]) -> HashMap<u32, usize> {
    let mut m = HashMap::new();
    for (k, place) in place_list.iter().enumerate() {
        for &i in place {
            m.insert(pairs[i].a, k);
            m.insert(pairs[i].b, k);
        }
    }
    m
}

/// The piece of every triangle (triangles joined by shared points).
fn pieces(n: usize, triangles: &[[u32; 3]], live: &[Option<[u32; 3]>]) -> Vec<u32> {
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn find(p: &mut [u32], mut a: u32) -> u32 {
        while p[a as usize] != a {
            p[a as usize] = p[p[a as usize] as usize];
            a = p[a as usize];
        }
        a
    }
    for (t, tri) in triangles.iter().enumerate() {
        if live[t].is_none() {
            continue;
        }
        for k in 1..3 {
            let (a, b) = (find(&mut parent, tri[0]), find(&mut parent, tri[k]));
            if a != b {
                parent[a.max(b) as usize] = a.min(b);
            }
        }
    }
    triangles.iter().map(|t| find(&mut parent, t[0])).collect()
}

fn seg_distance(p: Point, a: Point, b: Point) -> (f64, f64) {
    let ab = sub(b, a);
    let l2 = dot(ab, ab);
    if l2 == 0.0 {
        return (norm(sub(p, a)), 0.0);
    }
    let s = (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0);
    (norm(sub(p, add(a, scale(ab, s)))), s)
}

/// The cut of the chosen places: the soup with the crossing triangles
/// split and the parts inside the solid dropped; or the places that
/// failed, with the reason.
#[allow(clippy::too_many_arguments)]
fn cut(
    wp: &[Point],
    wt: &[[u32; 3]],
    topo: &crate::heal::Topology,
    pairs: &[Crossing],
    place_list: &[Vec<usize>],
    chosen: &[usize],
    piece: &[u32],
    eps: f64,
    diagonal: f64,
    control: crate::heal::Control<'_>,
) -> Result<Result<Repaired, Vec<(usize, String)>>, crate::heal::HealError> {
    // edges to their triangles
    let mut by_edge: HashMap<[u32; 2], Vec<u32>> = HashMap::new();
    for u in &topo.uses {
        by_edge.entry([u.0, u.1]).or_default().push(u.2);
    }
    let mut new_points: Vec<Point> = Vec::new();
    let cell = (eps * 16.0).max(1e-300);
    let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    let base = wp.len() as u32;
    // per triangle: inserted points and constrained segments, and the
    // places that asked for them
    let mut inserted: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
    let mut segments: BTreeMap<u32, Vec<[u32; 2]>> = BTreeMap::new();
    let mut asked_by: BTreeMap<u32, BTreeSet<usize>> = BTreeMap::new();
    let mut point_id = |x: Point, near: &[u32], new_points: &mut Vec<Point>| -> u32 {
        for &t in near {
            for v in wt[t as usize] {
                if norm(sub(wp[v as usize], x)) <= eps {
                    return v;
                }
            }
        }
        let key = x.map(|c| (c / cell).floor() as i64);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(list) = grid.get(&[key[0] + dx, key[1] + dy, key[2] + dz]) {
                        for &id in list {
                            if norm(sub(new_points[(id - base) as usize], x)) <= eps {
                                return id;
                            }
                        }
                    }
                }
            }
        }
        let id = base + new_points.len() as u32;
        new_points.push(x);
        grid.entry(key).or_default().push(id);
        id
    };
    for &k in chosen {
        for &i in &place_list[k] {
            let c = pairs[i];
            let near = [c.a, c.b];
            let x = point_id(c.p, &near, &mut new_points);
            let y = point_id(c.q, &near, &mut new_points);
            for t in near {
                let set = inserted.entry(t).or_default();
                set.insert(x);
                set.insert(y);
                if x != y {
                    segments.entry(t).or_default().push([x, y]);
                }
                asked_by.entry(t).or_default().insert(k);
            }
            // a point on an edge of either triangle is also a point of
            // the neighbour across that edge
            for id in [x, y] {
                if id < base {
                    continue;
                }
                let q = new_points[(id - base) as usize];
                for t in near {
                    let tri = wt[t as usize];
                    for e in 0..3 {
                        let (u, v) = (tri[e], tri[(e + 1) % 3]);
                        let (d, s) = seg_distance(q, wp[u as usize], wp[v as usize]);
                        if d <= eps
                            && s > 0.0
                            && s < 1.0
                            && let Some(list) = by_edge.get(&[u.min(v), u.max(v)])
                        {
                            for &other in list {
                                inserted.entry(other).or_default().insert(id);
                                asked_by.entry(other).or_default().insert(k);
                            }
                        }
                    }
                }
            }
        }
    }
    let all_points: Vec<Point> = wp
        .iter()
        .copied()
        .chain(new_points.iter().copied())
        .collect();
    // triangulate each touched triangle again
    let mut pieces_of: BTreeMap<u32, Vec<[u32; 3]>> = BTreeMap::new();
    let mut bad: Vec<(usize, String)> = Vec::new();
    for (&t, set) in &inserted {
        let tri = wt[t as usize];
        let extra: Vec<u32> = set.iter().copied().filter(|v| !tri.contains(v)).collect();
        let segs = segments.get(&t).cloned().unwrap_or_default();
        if extra.is_empty() && segs.is_empty() {
            continue;
        }
        match retriangulate(&all_points, tri, &extra, &segs) {
            Some(parts) => {
                pieces_of.insert(t, parts);
            }
            None => {
                for &k in &asked_by[&t] {
                    bad.push((k, "a crossing triangle could not be cut (three surfaces meet, or the crossing is too small)".into()));
                }
            }
        }
    }
    if !bad.is_empty() {
        bad.sort();
        bad.dedup_by_key(|b| b.0);
        return Ok(Err(bad));
    }
    // the soup after the cut, before the classification
    let mut tris: Vec<[u32; 3]> = Vec::with_capacity(wt.len() + 4 * pieces_of.len());
    let mut from: Vec<u32> = Vec::with_capacity(tris.capacity());
    for (t, tri) in wt.iter().enumerate() {
        if topo.live[t].is_none() {
            continue;
        }
        match pieces_of.get(&(t as u32)) {
            Some(parts) => {
                for &p in parts {
                    tris.push(p);
                    from.push(t as u32);
                }
            }
            None => {
                tris.push(*tri);
                from.push(t as u32);
            }
        }
    }
    // keep the outer boundary of the pieces that cross
    let mut involved: BTreeSet<u32> = BTreeSet::new();
    for &k in chosen {
        for &i in &place_list[k] {
            involved.insert(piece[pairs[i].a as usize]);
            involved.insert(piece[pairs[i].b as usize]);
        }
    }
    let bvh = Bvh::build(&all_points, &tris);
    let dir = {
        // a skewed ray direction, not Euler's constant
        #[allow(clippy::approx_constant)]
        let d = [0.5772, 0.5774, 0.5776];
        scale(d, 1.0 / norm(d))
    };
    let delta = 1e-7 * diagonal;
    // the ray may cross the triangle itself: it is counted like any other
    let winding = |o: Point| -> i32 {
        bvh.hits(&all_points, &tris, o, dir, |_| false)
            .iter()
            .map(|&(_, s)| {
                let [a, b, c] = tris[s as usize].map(|v| all_points[v as usize]);
                if dot(cross(sub(b, a), sub(c, a)), dir) > 0.0 {
                    1
                } else {
                    -1
                }
            })
            .sum()
    };
    let mut keep_t = Vec::with_capacity(tris.len());
    let mut keep_f = Vec::with_capacity(tris.len());
    for (s, tri) in tris.iter().enumerate() {
        if s % 65536 == 0 {
            control.step(0.4 + 0.4 * s as f64 / tris.len().max(1) as f64)?;
        }
        if !involved.contains(&piece[from[s] as usize]) {
            keep_t.push(*tri);
            keep_f.push(from[s]);
            continue;
        }
        let [a, b, c] = tri.map(|v| all_points[v as usize]);
        let n = cross(sub(b, a), sub(c, a));
        let l = norm(n);
        if l == 0.0 {
            continue;
        }
        let n = scale(n, 1.0 / l);
        let centre = scale(add(add(a, b), c), 1.0 / 3.0);
        // a step off the face shorter than the triangle is thin, so the
        // probe stays clear of the surface it crosses
        let perimeter = norm(sub(b, a)) + norm(sub(c, b)) + norm(sub(a, c));
        let delta = delta.min(0.01 * l / perimeter.max(1e-300));
        let out = winding(add(centre, scale(n, delta)));
        let inside = winding(sub(centre, scale(n, delta)));
        if std::env::var_os("KOFL_TRACE").is_some() {
            eprintln!("tri {s} from {} out {out} in {inside}", from[s]);
        }
        if out == 0 && inside >= 1 {
            keep_t.push(*tri);
            keep_f.push(from[s]);
        }
    }
    let r = Repaired {
        points: all_points,
        triangles: keep_t,
        point_from: (0..wp.len() as u32)
            .chain(std::iter::repeat_n(NONE, new_points.len()))
            .collect(),
        triangle_from: keep_f,
    };
    Ok(Ok(r))
}

/// Triangulates one triangle again with extra points and constrained
/// segments, in its plane; the parts are wound like the triangle. None
/// when it cannot be done cleanly.
fn retriangulate(
    points: &[Point],
    tri: [u32; 3],
    extra: &[u32],
    segments: &[[u32; 2]],
) -> Option<Vec<[u32; 3]>> {
    let [a, b, c] = tri.map(|v| points[v as usize]);
    let n = cross(sub(b, a), sub(c, a));
    let l = norm(n);
    if l == 0.0 {
        return None;
    }
    let n = scale(n, 1.0 / l);
    let u = scale(sub(b, a), 1.0 / norm(sub(b, a)));
    let v = cross(n, u);
    let ids: Vec<u32> = tri.iter().copied().chain(extra.iter().copied()).collect();
    let local: HashMap<u32, usize> = ids.iter().enumerate().map(|(i, &g)| (g, i)).collect();
    let p2: Vec<[f64; 2]> = ids
        .iter()
        .map(|&g| {
            let d = sub(points[g as usize], a);
            [dot(d, u), dot(d, v)]
        })
        .collect();
    let size = norm(sub(b, a)).max(norm(sub(c, a)));
    let eps_area = 1e-12 * size * size;
    let mut cons: Vec<[usize; 2]> = segments
        .iter()
        .filter_map(|s| Some([*local.get(&s[0])?, *local.get(&s[1])?]))
        .filter(|s| s[0] != s[1])
        .collect();
    // split constraints at points that lie on them
    let mut i = 0;
    while i < cons.len() {
        let [s0, s1] = cons[i];
        let mut split = None;
        for k in 0..p2.len() {
            if k == s0 || k == s1 {
                continue;
            }
            let o = orient(p2[s0], p2[s1], p2[k]);
            let len2 = dist2(p2[s0], p2[s1]);
            let t = ((p2[k][0] - p2[s0][0]) * (p2[s1][0] - p2[s0][0])
                + (p2[k][1] - p2[s0][1]) * (p2[s1][1] - p2[s0][1]))
                / len2.max(1e-300);
            if o.abs() <= 1e-9 * len2.sqrt() * size && t > 1e-9 && t < 1.0 - 1e-9 {
                split = Some(k);
                break;
            }
        }
        if let Some(k) = split {
            cons[i] = [s0, k];
            cons.push([k, s1]);
        } else {
            i += 1;
        }
        if cons.len() > 10 * p2.len() + 10 {
            return None;
        }
    }
    let mut tris: Vec<[usize; 3]> = vec![[0, 1, 2]];
    for k in 3..p2.len() {
        insert_point(&p2, &mut tris, k, eps_area)?;
    }
    let incircle_flip = |tris: Vec<[usize; 3]>, fixed: &[[u32; 2]]| -> Vec<[usize; 3]> {
        let t32: Vec<[u32; 3]> = tris.iter().map(|t| t.map(|x| x as u32)).collect();
        let out = crate::repair::lawson_pub(t32, fixed, |a, b, c, d| {
            let (pa, pb, pc, pd) = (
                p2[a as usize],
                p2[b as usize],
                p2[c as usize],
                p2[d as usize],
            );
            let o = orient(pa, pb, pc);
            let m = |p: [f64; 2]| {
                let (x, y) = (p[0] - pd[0], p[1] - pd[1]);
                (x, y, x * x + y * y)
            };
            let (ax, ay, aa) = m(pa);
            let (bx, by, bb) = m(pb);
            let (cx, cy, cc) = m(pc);
            let inc =
                ax * (by * cc - bb * cy) - ay * (bx * cc - bb * cx) + aa * (bx * cy - by * cx);
            inc * o.signum() > 1e-12 * inc.abs().max(1e-300)
                && orient(pc, pa, pd) * o > 0.0
                && orient(pd, pb, pc) * o > 0.0
        });
        out.iter().map(|t| t.map(|x| x as usize)).collect()
    };
    tris = incircle_flip(tris, &[]);
    // recover the constraints by flips
    for &[s0, s1] in &cons {
        let mut guard = 0;
        loop {
            if has_edge(&tris, s0, s1) {
                break;
            }
            guard += 1;
            if guard > 20 * tris.len() + 20 {
                return None;
            }
            // an edge crossing the segment whose quad is convex
            let mut flipped = false;
            'search: for t0 in 0..tris.len() {
                for e in 0..3 {
                    let (x, y) = (tris[t0][e], tris[t0][(e + 1) % 3]);
                    if x == s0 || x == s1 || y == s0 || y == s1 {
                        continue;
                    }
                    let crosses = orient(p2[s0], p2[s1], p2[x]) * orient(p2[s0], p2[s1], p2[y])
                        < 0.0
                        && orient(p2[x], p2[y], p2[s0]) * orient(p2[x], p2[y], p2[s1]) < 0.0;
                    if !crosses {
                        continue;
                    }
                    let Some(t1) = (0..tris.len()).find(|&s| {
                        s != t0 && (0..3).any(|f| tris[s][f] == y && tris[s][(f + 1) % 3] == x)
                    }) else {
                        continue;
                    };
                    let z = tris[t0][(e + 2) % 3];
                    let w = (0..3)
                        .map(|f| tris[t1][f])
                        .find(|&q| q != x && q != y)
                        .unwrap_or(x);
                    // convex quad x, w, y, z: the new diagonal z-w
                    if orient(p2[z], p2[x], p2[w]) > eps_area
                        && orient(p2[w], p2[y], p2[z]) > eps_area
                    {
                        tris[t0] = [z, x, w];
                        tris[t1] = [w, y, z];
                        flipped = true;
                        break 'search;
                    }
                }
            }
            if !flipped {
                return None;
            }
        }
    }
    let fixed: Vec<[u32; 2]> = {
        let mut f: Vec<[u32; 2]> = cons
            .iter()
            .map(|s| [s[0].min(s[1]) as u32, s[0].max(s[1]) as u32])
            .collect();
        f.sort_unstable();
        f.dedup();
        f
    };
    tris = incircle_flip(tris, &fixed);
    if tris
        .iter()
        .any(|t| orient(p2[t[0]], p2[t[1]], p2[t[2]]) <= eps_area)
    {
        return None;
    }
    // the parts tile the triangle: their areas add up to its area
    let whole = orient(p2[0], p2[1], p2[2]);
    let sum: f64 = tris
        .iter()
        .map(|t| orient(p2[t[0]], p2[t[1]], p2[t[2]]))
        .sum();
    if (sum - whole).abs() > 1e-9 * whole {
        if std::env::var_os("KOFL_TRACE").is_some() {
            eprintln!(
                "retriangulate: parts {sum} of {whole} ({} points)",
                p2.len()
            );
        }
        return None;
    }
    Some(tris.iter().map(|t| t.map(|x| ids[x])).collect())
}

fn orient(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
}

fn has_edge(tris: &[[usize; 3]], a: usize, b: usize) -> bool {
    tris.iter().any(|t| {
        (0..3).any(|k| (t[k] == a && t[(k + 1) % 3] == b) || (t[k] == b && t[(k + 1) % 3] == a))
    })
}

/// Inserts point `k` into the triangulation: inside a triangle (split in
/// three) or on an edge (both sides split in two).
fn insert_point(p2: &[[f64; 2]], tris: &mut Vec<[usize; 3]>, k: usize, eps: f64) -> Option<()> {
    let q = p2[k];
    for t in 0..tris.len() {
        let [a, b, c] = tris[t];
        let o = [
            orient(p2[b], p2[c], q),
            orient(p2[c], p2[a], q),
            orient(p2[a], p2[b], q),
        ];
        if o.iter().any(|&x| x < -eps) {
            continue;
        }
        let zero: Vec<usize> = (0..3).filter(|&i| o[i].abs() <= eps).collect();
        match zero.len() {
            0 => {
                tris[t] = [a, b, k];
                tris.push([b, c, k]);
                tris.push([c, a, k]);
                return Some(());
            }
            1 => {
                // on the edge opposite corner zero[0]
                let corner = [a, b, c];
                let i = zero[0];
                let (x, y, z) = (corner[(i + 1) % 3], corner[(i + 2) % 3], corner[i]);
                tris[t] = [z, x, k];
                tris.push([k, y, z]);
                if let Some(s) = (0..tris.len()).find(|&s| {
                    s != t && (0..3).any(|f| tris[s][f] == y && tris[s][(f + 1) % 3] == x)
                }) {
                    let w = (0..3)
                        .map(|f| tris[s][f])
                        .find(|&r| r != x && r != y)
                        .unwrap_or(x);
                    tris[s] = [w, y, k];
                    tris.push([k, x, w]);
                }
                return Some(());
            }
            _ => return None, // on a corner: the point is a duplicate
        }
    }
    None
}
