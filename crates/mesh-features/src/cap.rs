//! Capping a dead-end thin gap (FE-06, card "Cap the dead-end gaps" of
//! 2026-12-11): a gap that ends blind, such as the clearance groove at the
//! top of a valve stem guide, is closed at its mouth by a new wall, so the
//! mesh needs no cells of a fraction of its width there.
//!
//! The gap is found again from its stored place and width:
//!
//! 1. the **walls** of the gap: the triangles whose inward ray meets a
//!    facing triangle within `ratio` times the width, joined where they
//!    touch or face each other, the group nearest to the gap's place;
//! 2. the **ends and floor**: triangles near the walls whose corners all
//!    lie between them (on the fluid side of the nearest wall);
//! 3. the gap is **dead-end** when walls, ends and floor form one piece of
//!    surface whose border (one or two loops) is its mouth: every border
//!    point lies within `mouth` widths of the border across the gap. A
//!    gap open at two ends (a channel) has two walls that do not join, or
//!    two borders a channel length apart, and is not capped;
//! 4. the piece is removed and its border filled with the triangulation
//!    of least area (dynamic programming over the border polygon, as in
//!    Liepa's hole filling, 2003; two loops are first joined by a bridge
//!    between their nearest points).
//!
//! The new triangles keep the orientation of the removed piece, so the
//! surface stays closed with outward normals.

use crate::bvh::Bvh;
use crate::surface::{NONE, Point, Surface, add, cross, dot, norm, scale, sub};
use std::collections::{BTreeMap, HashMap};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CapOptions {
    /// The walls of a gap are where it is narrower than this many times
    /// its (thinnest) width.
    pub ratio: f64,
    /// A border point lies within this many times the walls' widest
    /// width of the border across the gap: the border is a mouth.
    pub mouth: f64,
    /// Two walls face each other when their normals are within this
    /// angle (degrees) of opposite.
    pub facing_deg: f64,
    /// The most border points a cap may have (the fill takes the cube of
    /// it in time).
    pub max_border: usize,
    /// The smallest angle (degrees) between a cap triangle and the wall it
    /// meets at the border: no knife edges.
    pub min_wedge_deg: f64,
    /// Where the cap may sit, as shares of the rim's border points that
    /// lie less deep than it, tried in order: the first that closes the
    /// gap is taken. 0.5 puts it halfway up a slanted rim, 0.9 just
    /// inside the deepest tenth.
    pub levels: [f64; 5],
}

impl Default for CapOptions {
    fn default() -> Self {
        Self {
            ratio: 2.0,
            mouth: 2.5,
            facing_deg: 30.0,
            max_border: 1500,
            min_wedge_deg: 25.0,
            levels: [0.5, 0.6, 0.7, 0.8, 0.9],
        }
    }
}

/// The cap of one dead-end gap.
#[derive(Clone, Debug, PartialEq)]
pub struct Cap {
    /// The triangles of the surface the cap removes or splits.
    pub removed: Vec<u32>,
    /// New points: the point `p` of `added` at or beyond the surface's
    /// point count is `points[p - count]`.
    pub points: Vec<Point>,
    /// The triangles that replace them: the parts of the split triangles
    /// that stay, then the cap.
    pub added: Vec<[u32; 3]>,
    /// For every added triangle the triangle it is a part of, or [`NONE`]
    /// for the cap.
    pub origin: Vec<u32>,
    pub removed_area: f64,
    pub added_area: f64,
    /// The widest width of the walls that were removed.
    pub width: f64,
    /// Points of the surface on the cap's border that lay within a
    /// twentieth of the width of its plane, put onto it: the cap is
    /// exactly flat and its rim has no tiny edges.
    pub moved: Vec<(u32, Point)>,
}

/// Why a gap is not capped.
#[derive(Clone, Debug, PartialEq)]
pub enum NotCapped {
    /// No walls were found at the place.
    NotFound,
    /// The walls do not join into one piece: the gap is open at its ends.
    Open,
    /// The piece has no border (it is the whole surface) or more than two.
    Border { loops: usize },
    /// A border point is farther than `mouth` widths from the border
    /// across: the gap is a channel.
    Channel { distance: f64 },
    /// The border has more points than `max_border`.
    TooLarge { points: usize },
    /// A triangle of the fill turns against the removed piece (its walls
    /// end at different depths, so the cap would fold).
    Fold,
}

/// The gaps of [`cap_gaps`], each capped or not, on the surface they
/// were capped on: the input with its triangles near the gaps split so
/// their edges are at most half a gap width long (longest-edge bisection:
/// no point moves, so the shape is the same). `parent` names the input
/// triangle of every triangle of it.
pub struct Capping {
    pub surface: Surface,
    pub parent: Vec<u32>,
    pub caps: Vec<Result<Cap, NotCapped>>,
}

/// Caps the gaps given by their place (the middle of the gap, as the
/// small feature list has it) and width, each on its own; `caps` keeps
/// their order.
pub fn cap_gaps(
    surface: &Surface,
    gaps: &[(Point, f64)],
    options: &CapOptions,
) -> Result<Capping, crate::Error> {
    if gaps.is_empty() {
        return Ok(Capping {
            surface: surface.clone(),
            parent: (0..surface.triangles.len() as u32).collect(),
            caps: Vec::new(),
        });
    }
    // a gap of no width (two facets that touch) is no gap to cap: it would
    // ask for endless refinement
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for q in &surface.points {
        for k in 0..3 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
    }
    let tiny = 1e-6 * norm(sub(hi, lo));
    let real = |width: f64| width > tiny;
    // the walls on the input give the zones to split: a mouth must not
    // hang on a long facet of the wall across
    let field = Field::new(surface, gaps, options);
    let zones: Vec<([f64; 3], [f64; 3], f64)> = gaps
        .iter()
        .filter(|g| real(g.1))
        .filter_map(|&(place, width)| {
            let walls = walls_of(surface, &field, place, options.ratio * width)?;
            let pad = 2.0 * options.ratio * width;
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &t in &walls {
                for p in surface.triangles[t] {
                    let q = surface.points[p as usize];
                    for k in 0..3 {
                        lo[k] = lo[k].min(q[k] - pad);
                        hi[k] = hi[k].max(q[k] + pad);
                    }
                }
            }
            Some((lo, hi, 0.5 * width))
        })
        .collect();
    let (fine, parent) = refine(surface, &zones)?;
    let field = Field::new(&fine, gaps, options);
    let caps = gaps
        .iter()
        .map(|&(place, width)| {
            if !real(width) {
                return Err(NotCapped::NotFound);
            }
            // as far up the gap as a cap still closes it: a slanted rim
            // leaves a funnel beside a cap at its deep end
            let mut first = None;
            for &level in &options.levels {
                match cap_one(&fine, &field, place, width, level, options) {
                    Ok(cap) => return Ok(cap),
                    Err(why) => {
                        first.get_or_insert(why);
                    }
                }
            }
            Err(first.unwrap_or(NotCapped::NotFound))
        })
        .collect();
    Ok(Capping {
        surface: fine,
        parent,
        caps,
    })
}

/// The width of the fluid in front of every triangle, where a facing
/// triangle is within reach.
struct Field {
    thickness: Vec<f64>,
    across: Vec<u32>,
    outward: f64,
}

impl Field {
    fn new(surface: &Surface, gaps: &[(Point, f64)], options: &CapOptions) -> Self {
        let bvh = Bvh::new(surface);
        let reach = gaps
            .iter()
            .map(|g| options.mouth * g.1)
            .fold(0.0f64, f64::max);
        let outward = if surface.signed_volume() < 0.0 {
            -1.0
        } else {
            1.0
        };
        let cos_facing = -options.facing_deg.to_radians().cos();
        let n = surface.triangles.len();
        let mut thickness = vec![f64::INFINITY; n];
        let mut across = vec![NONE; n];
        for t in 0..n {
            if surface.areas[t] <= 0.0 {
                continue;
            }
            let direction = scale(surface.normals[t], -outward);
            if let Some((d, hit)) =
                bvh.nearest(surface, surface.centroid(t), direction, reach, t as u32)
                && dot(surface.normals[t], surface.normals[hit as usize]) <= cos_facing
            {
                thickness[t] = d;
                across[t] = hit;
            }
        }
        Self {
            thickness,
            across,
            outward,
        }
    }
}

/// The group of triangles narrower than `limit` nearest to the place,
/// joined where they touch or face each other.
fn walls_of(surface: &Surface, field: &Field, place: Point, limit: f64) -> Option<Vec<usize>> {
    let n = surface.triangles.len();
    let thin = |t: usize| field.thickness[t] <= limit;
    let seed = (0..n).filter(|&t| thin(t)).min_by(|&a, &b| {
        let da = norm(sub(surface.centroid(a), place));
        let db = norm(sub(surface.centroid(b), place));
        da.total_cmp(&db)
    })?;
    let mut by_point: HashMap<u32, Vec<u32>> = HashMap::new();
    for t in (0..n).filter(|&t| thin(t)) {
        for p in surface.triangles[t] {
            by_point.entry(p).or_default().push(t as u32);
        }
    }
    let mut walls = vec![false; n];
    walls[seed] = true;
    let mut stack = vec![seed as u32];
    while let Some(t) = stack.pop() {
        let mut next: Vec<u32> = surface.triangles[t as usize]
            .iter()
            .flat_map(|p| by_point.get(p).into_iter().flatten().copied())
            .collect();
        let a = field.across[t as usize];
        if a != NONE && thin(a as usize) {
            next.push(a);
        }
        for u in next {
            if !walls[u as usize] {
                walls[u as usize] = true;
                stack.push(u);
            }
        }
    }
    Some((0..n).filter(|&t| walls[t]).collect())
}

/// Splits the edges longer than a zone's target that touch the zone (box
/// `lo`..`hi`), at their middle, in both triangles, until none is left.
fn refine(
    surface: &Surface,
    zones: &[([f64; 3], [f64; 3], f64)],
) -> Result<(Surface, Vec<u32>), crate::Error> {
    let mut points = surface.points.clone();
    let mut triangles = surface.triangles.clone();
    let mut parent: Vec<u32> = (0..triangles.len() as u32).collect();
    let target = |p: Point, q: Point| {
        zones
            .iter()
            .filter(|(lo, hi, _)| {
                (0..3).all(|k| p[k].max(q[k]) >= lo[k] && p[k].min(q[k]) <= hi[k])
            })
            .map(|z| z.2)
            .fold(f64::INFINITY, f64::min)
    };
    // Rivara's longest-edge bisection: an edge is split only where it is
    // the longest of both its triangles, so no triangle gets thinner than
    // its first halves; an edge that is not waits for the neighbour's
    // longest edge, which is split first (the longest-edge propagation
    // path), also just outside a zone
    let mut wanted: std::collections::HashSet<(u32, u32)> = std::collections::HashSet::new();
    for _round in 0..60 {
        let current = Surface::new(points.clone(), triangles.clone())?;
        let key = |e: usize| {
            let edge = &current.edges[e];
            (edge.length, edge.points)
        };
        let longest: Vec<usize> = current
            .triangle_edges
            .iter()
            .map(|t| {
                t.iter()
                    .map(|&e| e as usize)
                    .max_by(|&x, &y| {
                        let (kx, ky) = (key(x), key(y));
                        kx.0.total_cmp(&ky.0).then(kx.1.cmp(&ky.1))
                    })
                    .unwrap_or(0)
            })
            .collect();
        let mut work: Vec<usize> = Vec::new();
        for (i, e) in current.edges.iter().enumerate() {
            let [a, b] = e.points.map(|p| points[p as usize]);
            if e.length > target(a, b) || wanted.contains(&(e.points[0], e.points[1])) {
                work.push(i);
            }
        }
        if work.is_empty() {
            return Ok((current, parent));
        }
        let mut chosen = vec![false; current.edges.len()];
        while let Some(e) = work.pop() {
            if chosen[e] {
                continue;
            }
            chosen[e] = true;
            for t in current.edges[e].triangles {
                if t != NONE && longest[t as usize] != e {
                    work.push(longest[t as usize]);
                }
            }
        }
        wanted = (0..current.edges.len())
            .filter(|&e| chosen[e])
            .map(|e| (current.edges[e].points[0], current.edges[e].points[1]))
            .collect();
        let mut touched = vec![false; triangles.len()];
        let mut replace: Vec<(usize, [u32; 3], [u32; 3])> = Vec::new();
        let mut split_any = false;
        for e in (0..current.edges.len()).filter(|&e| chosen[e]) {
            let edge = current.edges[e];
            let ready = edge
                .triangles
                .iter()
                .all(|&t| t == NONE || (longest[t as usize] == e && !touched[t as usize]));
            if !ready {
                continue;
            }
            split_any = true;
            wanted.remove(&(edge.points[0], edge.points[1]));
            let [a, b] = edge.points;
            let m = points.len() as u32;
            points.push(scale(add(points[a as usize], points[b as usize]), 0.5));
            for t in edge.triangles.into_iter().filter(|&t| t != NONE) {
                touched[t as usize] = true;
                let tri = triangles[t as usize];
                // the corner after which the edge runs, in the triangle's order
                let Some(i) = (0..3).find(|&i| {
                    let (u, v) = (tri[i], tri[(i + 1) % 3]);
                    (u == a && v == b) || (u == b && v == a)
                }) else {
                    continue;
                };
                let (u, v, w) = (tri[i], tri[(i + 1) % 3], tri[(i + 2) % 3]);
                replace.push((t as usize, [u, m, w], [m, v, w]));
            }
        }
        if !split_any {
            return Ok((current, parent));
        }
        for (t, first, second) in replace {
            triangles[t] = first;
            triangles.push(second);
            parent.push(parent[t]);
        }
    }
    Ok((Surface::new(points, triangles)?, parent))
}

fn cap_one(
    surface: &Surface,
    field: &Field,
    place: Point,
    width: f64,
    level: f64,
    options: &CapOptions,
) -> Result<Cap, NotCapped> {
    let limit = options.ratio * width;
    let n = surface.triangles.len();
    let (thickness, outward) = (&field.thickness, field.outward);
    let wall_list = walls_of(surface, field, place, limit).ok_or(NotCapped::NotFound)?;
    let mut walls = vec![false; n];
    for &t in &wall_list {
        walls[t] = true;
    }
    let widest = wall_list
        .iter()
        .map(|&t| thickness[t])
        .fold(0.0f64, f64::max);
    // 2. ends and floor: triangles next to the walls whose corners all
    // lie between them
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &t in &wall_list {
        for p in surface.triangles[t] {
            let q = surface.points[p as usize];
            for k in 0..3 {
                lo[k] = lo[k].min(q[k] - limit);
                hi[k] = hi[k].max(q[k] + limit);
            }
        }
    }
    let inside_box = |q: Point| (0..3).all(|k| q[k] >= lo[k] && q[k] <= hi[k]);
    let between = |q: Point| {
        let mut best = (f64::INFINITY, 0.0);
        for &w in &wall_list {
            let [a, b, c] = surface.triangles[w].map(|v| surface.points[v as usize]);
            let foot = closest_on_triangle(q, a, b, c);
            let d = norm(sub(q, foot));
            if d < best.0 {
                best = (d, dot(sub(q, foot), surface.normals[w]) * outward);
            }
        }
        best.0 <= limit && best.1 <= 1e-9 * limit.max(1.0)
    };
    let mut piece = walls.clone();
    for t in 0..n {
        if piece[t] || surface.areas[t] <= 0.0 {
            continue;
        }
        let corners = surface.triangles[t].map(|v| surface.points[v as usize]);
        if corners.iter().all(|&q| inside_box(q)) && corners.iter().all(|&q| between(q)) {
            piece[t] = true;
        }
    }
    // 3. one piece of surface, its border one or two loops at the mouth
    // the piece is what joins the walls along edges; triangles between
    // the walls that do not join them are left
    let mut seen = vec![false; n];
    let first = wall_list[0];
    let mut stack = vec![first];
    seen[first] = true;
    while let Some(t) = stack.pop() {
        for &e in &surface.triangle_edges[t] {
            for u in surface.edges[e as usize].triangles {
                if u != NONE && piece[u as usize] && !seen[u as usize] {
                    seen[u as usize] = true;
                    stack.push(u as usize);
                }
            }
        }
    }
    if wall_list.iter().any(|&t| !seen[t]) {
        return Err(NotCapped::Open);
    }
    let mut piece = seen;
    // small holes of the piece (a facet that missed the tests) join it
    let size = piece.iter().filter(|&&p| p).count();
    let mut outside = vec![false; n];
    for t in 0..n {
        if !piece[t] {
            continue;
        }
        for &e in &surface.triangle_edges[t] {
            for start in surface.edges[e as usize].triangles {
                if start == NONE || piece[start as usize] || outside[start as usize] {
                    continue;
                }
                let mut hole = vec![start as usize];
                let mut mark = vec![start as usize];
                let mut open = false;
                let mut seen_here = std::collections::HashSet::from([start as usize]);
                while let Some(u) = mark.pop() {
                    for &f in &surface.triangle_edges[u] {
                        for v in surface.edges[f as usize].triangles {
                            if v == NONE {
                                open = true;
                                continue;
                            }
                            let v = v as usize;
                            if piece[v] || outside[v] || !seen_here.insert(v) {
                                open |= outside[v];
                                continue;
                            }
                            hole.push(v);
                            mark.push(v);
                        }
                    }
                    if hole.len() > size / 4 {
                        open = true;
                        break;
                    }
                }
                for &u in &hole {
                    if open {
                        outside[u] = true;
                    } else {
                        piece[u] = true;
                    }
                }
            }
        }
    }
    // the gap runs along `deep`: its walls cancel out, the floor is left
    let mut deep = [0.0; 3];
    for t in (0..n).filter(|&t| piece[t]) {
        deep = add(deep, scale(surface.normals[t], surface.areas[t] * outward));
    }
    let length = norm(deep);
    if length <= 0.0 {
        return Err(NotCapped::Border { loops: 0 });
    }
    let deep = groove_axis(surface, &wall_list, scale(deep, 1.0 / length));
    // the floor, where there is one, says it best: the mouth is parallel
    // to it
    let mut floor = [0.0; 3];
    for t in (0..n).filter(|&t| piece[t]) {
        let normal = scale(surface.normals[t], outward);
        if dot(normal, deep) > 0.9 {
            floor = add(floor, scale(normal, surface.areas[t]));
        }
    }
    let deep = if norm(floor) > 0.0 {
        scale(floor, 1.0 / norm(floor))
    } else {
        deep
    };
    let members: Vec<usize> = (0..n).filter(|&t| piece[t]).collect();
    let own: Vec<[u32; 3]> = members.iter().map(|&t| surface.triangles[t]).collect();
    let border = border_loops(&own);
    if border.is_empty() || border.len() > 2 {
        return Err(NotCapped::Border {
            loops: border.len(),
        });
    }
    // the mouth is a plane across the gap that fits the rim of the outer
    // wall (a bore that ends on a slant: the plane leans with it), at the
    // given share of the border's depths: the cap is flat, and everything
    // deeper that is joined to the floor goes
    let middle = {
        let all = border.iter().flatten().count().max(1) as f64;
        scale(
            border
                .iter()
                .flatten()
                .fold([0.0; 3], |a, &p| add(a, surface.points[p as usize])),
            1.0 / all,
        )
    };
    let reach_of = |l: &Vec<u32>| {
        l.iter()
            .map(|&p| {
                let d = sub(surface.points[p as usize], middle);
                norm(sub(d, scale(deep, dot(d, deep))))
            })
            .sum::<f64>()
            / l.len().max(1) as f64
    };
    let rim: Vec<Point> = border
        .iter()
        .max_by(|a, b| reach_of(a).total_cmp(&reach_of(b)))
        .into_iter()
        .flatten()
        .map(|&p| surface.points[p as usize])
        .collect();
    let deep = match fitted_normal(&rim, deep) {
        Some(tilted) if dot(tilted, deep) > 0.9 => tilted,
        _ => deep,
    };
    let mut ends: Vec<f64> = border
        .iter()
        .flatten()
        .map(|&p| dot(surface.points[p as usize], deep))
        .collect();
    ends.sort_by(f64::total_cmp);
    // (the rest of the border lies deeper: on a slanted rim the cap
    // crosses the wall, and a wall facet that missed the ray test does not
    // push the cap into the gap)
    let at_level = ((level * ends.len() as f64) as usize).min(ends.len() - 1);
    let cut = ends[at_level];
    let base = surface.points.len() as u32;
    let mut extra: Vec<Point> = Vec::new();
    let position = |p: u32, extra: &[Point]| {
        if p < base {
            surface.points[p as usize]
        } else {
            extra[(p - base) as usize]
        }
    };
    // a point closer to the plane than a twentieth of the width is put on
    // it (see `Cap::moved`): no sliver beside it, and no rim edge much
    // shorter than that, which the wall layers could not follow
    let snap = 0.05 * width;
    let level = |p: u32, extra: &[Point]| {
        let d = dot(position(p, extra), deep) - cut;
        if d.abs() < snap { 0.0 } else { d }
    };
    let mut on_edge: HashMap<(u32, u32), u32> = HashMap::new();
    let mut removed: Vec<u32> = Vec::new();
    let mut gone: Vec<[u32; 3]> = Vec::new();
    let mut added: Vec<[u32; 3]> = Vec::new();
    let mut origin: Vec<u32> = Vec::new();
    // what lies deeper than the plane, joined to the deepest wall, within
    // reach of the walls
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &t in &members {
        for p in surface.triangles[t] {
            let q = surface.points[p as usize];
            for k in 0..3 {
                lo[k] = lo[k].min(q[k] - limit);
                hi[k] = hi[k].max(q[k] + limit);
            }
        }
    }
    let deepest = wall_list
        .iter()
        .copied()
        .max_by(|&a, &b| dot(surface.centroid(a), deep).total_cmp(&dot(surface.centroid(b), deep)))
        .unwrap_or(wall_list[0]);
    let mut entered = vec![false; n];
    entered[deepest] = true;
    let mut stack = vec![deepest];
    let mut region = Vec::new();
    while let Some(t) = stack.pop() {
        region.push(t);
        let c = surface.centroid(t);
        if (0..3).any(|k| c[k] < lo[k] || c[k] > hi[k]) {
            return Err(NotCapped::Open);
        }
        for &e in &surface.triangle_edges[t] {
            for u in surface.edges[e as usize].triangles {
                if u == NONE || entered[u as usize] {
                    continue;
                }
                let deeper = surface.triangles[u as usize]
                    .iter()
                    .any(|&p| level(p, &extra) > 0.0);
                if deeper {
                    entered[u as usize] = true;
                    stack.push(u as usize);
                }
            }
        }
    }
    let piece = entered;
    for &t in &region {
        let tri = surface.triangles[t];
        let d = tri.map(|p| level(p, &extra));
        if d.iter().all(|&x| x >= 0.0) {
            removed.push(t as u32);
            gone.push(tri);
            continue;
        }
        if d.iter().all(|&x| x <= 0.0) {
            continue;
        }
        // split at the plane: the deep part goes, the rest stays
        let (mut below, mut above) = (Vec::new(), Vec::new());
        for i in 0..3 {
            let (p, q) = (tri[i], tri[(i + 1) % 3]);
            let (dp, dq) = (d[i], d[(i + 1) % 3]);
            if dp >= 0.0 {
                below.push(p);
            }
            if dp <= 0.0 {
                above.push(p);
            }
            if (dp > 0.0 && dq < 0.0) || (dp < 0.0 && dq > 0.0) {
                let key = (p.min(q), p.max(q));
                let m = match on_edge.get(&key) {
                    Some(&m) => m,
                    None => {
                        let f = dp / (dp - dq);
                        let (a, b) = (position(p, &extra), position(q, &extra));
                        extra.push(add(a, scale(sub(b, a), f)));
                        let m = base + extra.len() as u32 - 1;
                        on_edge.insert(key, m);
                        m
                    }
                };
                below.push(m);
                above.push(m);
            }
        }
        removed.push(t as u32);
        gone.extend(fan(&below, |p| position(p, &extra)));
        for f in fan(&above, |p| position(p, &extra)) {
            added.push(f);
            origin.push(t as u32);
        }
    }
    // the triangles beside the piece that share a split edge take its point
    let mut beside: Vec<u32> = Vec::new();
    for &(p, q) in on_edge.keys() {
        if let Some(e) = surface.edge_between(p, q) {
            for u in surface.edges[e].triangles {
                if u != NONE && !piece[u as usize] && !beside.contains(&u) {
                    beside.push(u);
                }
            }
        }
    }
    for &u in &beside {
        let tri = surface.triangles[u as usize];
        let mut polygon = Vec::with_capacity(6);
        for i in 0..3 {
            let (p, q) = (tri[i], tri[(i + 1) % 3]);
            polygon.push(p);
            if let Some(&m) = on_edge.get(&(p.min(q), p.max(q))) {
                polygon.push(m);
            }
        }
        removed.push(u);
        for f in fan(&polygon, |p| position(p, &extra)) {
            added.push(f);
            origin.push(u);
        }
    }
    if gone.is_empty() {
        return Err(NotCapped::NotFound);
    }
    let loops = border_loops(&gone);
    if loops.is_empty() || loops.len() > 2 {
        return Err(NotCapped::Border { loops: loops.len() });
    }
    let at = |p: u32| position(p, &extra);
    let reach = options.mouth * widest;
    let mut worst = 0.0f64;
    if loops.len() == 2 {
        for (a, b) in [(&loops[0], &loops[1]), (&loops[1], &loops[0])] {
            for &p in a {
                let d = b
                    .iter()
                    .map(|&q| norm(sub(at(p), at(q))))
                    .fold(f64::INFINITY, f64::min);
                worst = worst.max(d);
            }
        }
    } else {
        // one loop: the rim of a slot; across is a point of the loop
        // farther along it than the reach
        let ring = &loops[0];
        let mut along = vec![0.0; ring.len() + 1];
        for i in 0..ring.len() {
            along[i + 1] = along[i] + norm(sub(at(ring[(i + 1) % ring.len()]), at(ring[i])));
        }
        let total = along[ring.len()];
        for i in 0..ring.len() {
            let d = (0..ring.len())
                .filter(|&j| {
                    let s = (along[i] - along[j]).abs();
                    s.min(total - s) > reach
                })
                .map(|j| norm(sub(at(ring[i]), at(ring[j]))))
                .fold(f64::INFINITY, f64::min);
            worst = worst.max(d);
        }
    }
    if worst > reach {
        return Err(NotCapped::Channel { distance: worst });
    }
    // fill the mouth
    let polygon: Vec<u32> = if loops.len() == 2 {
        let (a, b) = (&loops[0], &loops[1]);
        let mut pair = (0, 0, f64::INFINITY);
        for (i, &p) in a.iter().enumerate() {
            for (j, &q) in b.iter().enumerate() {
                let d = norm(sub(at(p), at(q)));
                if d < pair.2 {
                    pair = (i, j, d);
                }
            }
        }
        let mut out = Vec::with_capacity(a.len() + b.len() + 2);
        out.extend((0..=a.len()).map(|k| a[(pair.0 + k) % a.len()]));
        out.extend((0..=b.len()).map(|k| b[(pair.1 + k) % b.len()]));
        out
    } else {
        loops[0].clone()
    };
    if polygon.len() > options.max_border {
        return Err(NotCapped::TooLarge {
            points: polygon.len(),
        });
    }
    // the edges the rest of the surface already has
    let mut taken: std::collections::HashSet<(u32, u32)> = std::collections::HashSet::new();
    let mut gone_set = vec![false; n];
    for &t in &removed {
        gone_set[t as usize] = true;
    }
    for e in &surface.edges {
        if e.triangles
            .iter()
            .any(|&t| t != NONE && !gone_set[t as usize])
        {
            taken.insert((e.points[0], e.points[1]));
        }
    }
    for t in &added {
        for i in 0..3 {
            let (p, q) = (t[i], t[(i + 1) % 3]);
            taken.insert((p.min(q), p.max(q)));
        }
    }
    // every triangle of the cap faces out through the floor, as the
    // removed piece does as a whole
    let mut facing = [0.0; 3];
    for t in &gone {
        let [a, b, c] = t.map(at);
        facing = add(facing, cross(sub(b, a), sub(c, a)));
    }
    // the wall beside each border edge: a cap triangle must not fold back
    // onto it (a knife edge of the surface)
    let mut border_edges: std::collections::HashSet<(u32, u32)> = std::collections::HashSet::new();
    for l in &loops {
        for i in 0..l.len() {
            let (p, q) = (l[i], l[(i + 1) % l.len()]);
            border_edges.insert((p.min(q), p.max(q)));
        }
    }
    let mut beside_normal: HashMap<(u32, u32), Point> = HashMap::new();
    let kept = (0..n)
        .filter(|&t| !gone_set[t])
        .map(|t| surface.triangles[t])
        .chain(added.iter().copied());
    for tri in kept {
        for i in 0..3 {
            let (p, q) = (tri[i], tri[(i + 1) % 3]);
            let key = (p.min(q), p.max(q));
            if border_edges.contains(&key) {
                let [a, b, c] = tri.map(at);
                let normal = cross(sub(b, a), sub(c, a));
                let length = norm(normal);
                if length > 0.0 {
                    beside_normal.insert(key, scale(normal, 1.0 / length));
                }
            }
        }
    }
    let knife = -options.min_wedge_deg.to_radians().cos();
    let cap = fill(
        &polygon,
        at,
        |p, q| taken.contains(&(p.min(q), p.max(q))),
        |corners, n| {
            if dot(n, facing) <= 0.0 {
                return false;
            }
            let unit = scale(n, 1.0 / norm(n));
            (0..3).all(|i| {
                let (p, q) = (corners[i], corners[(i + 1) % 3]);
                beside_normal
                    .get(&(p.min(q), p.max(q)))
                    .is_none_or(|&w| dot(unit, w) > knife)
            })
        },
    )
    .ok_or(NotCapped::Fold)?;
    let area = |t: &[u32; 3]| {
        let [a, b, c] = t.map(at);
        0.5 * norm(cross(sub(b, a), sub(c, a)))
    };
    let removed_area = gone.iter().map(area).sum();
    let added_area = cap.iter().map(area).sum();
    origin.extend(std::iter::repeat_n(NONE, cap.len()));
    added.extend(cap);
    let moved = polygon
        .iter()
        .copied()
        .filter(|&p| p < base)
        .collect::<std::collections::BTreeSet<u32>>()
        .into_iter()
        .filter_map(|p| {
            let q = surface.points[p as usize];
            let d = dot(q, deep) - cut;
            (d != 0.0 && d.abs() <= snap).then(|| (p, sub(q, scale(deep, d))))
        })
        .collect();
    Ok(Cap {
        moved,
        removed,
        points: extra,
        added,
        origin,
        removed_area,
        added_area,
        width: widest,
    })
}

/// The direction the gap runs in: the walls' normals lie across it, so
/// it is the axis of least spread of their area-weighted normals (an
/// eigenvector of their second moment, Jacobi's method); of two such
/// axes (the walls of a slot are two planes) the one nearest `net`, the
/// floor's direction, signed like it.
fn groove_axis(surface: &Surface, walls: &[usize], net: Point) -> Point {
    let mut m = [[0.0f64; 3]; 3];
    for &t in walls {
        let (n, a) = (surface.normals[t], surface.areas[t]);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += a * n[i] * n[j];
            }
        }
    }
    let (values, axes) = eigen_sym(m);
    let largest = values.iter().copied().fold(0.0f64, f64::max);
    let column = |k: usize| axes[k];
    let mut best: Option<(f64, Point)> = None;
    for (k, &value) in values.iter().enumerate() {
        if value > 0.25 * largest {
            continue;
        }
        let axis = column(k);
        let along = dot(axis, net);
        if best.is_none_or(|b| along.abs() > b.0) {
            best = Some((
                along.abs(),
                if along < 0.0 { scale(axis, -1.0) } else { axis },
            ));
        }
    }
    match best {
        Some((along, axis)) if along > 0.5 => axis,
        _ => net,
    }
}

/// Eigenvalues and unit eigenvectors of a symmetric 3 x 3 matrix
/// (Jacobi's method).
fn eigen_sym(mut m: [[f64; 3]; 3]) -> ([f64; 3], [Point; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _sweep in 0..50 {
        let off = m[0][1].abs() + m[0][2].abs() + m[1][2].abs();
        if off < 1e-15 * (m[0][0] + m[1][1] + m[2][2]).abs().max(1e-300) {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if m[p][q].abs() < 1e-300 {
                continue;
            }
            let theta = 0.5 * (2.0 * m[p][q]).atan2(m[q][q] - m[p][p]);
            let (c, s) = (theta.cos(), theta.sin());
            for row in &mut m {
                let (mkp, mkq) = (row[p], row[q]);
                row[p] = c * mkp - s * mkq;
                row[q] = s * mkp + c * mkq;
            }
            for k in 0..3 {
                let (mpk, mqk) = (m[p][k], m[q][k]);
                m[p][k] = c * mpk - s * mqk;
                m[q][k] = s * mpk + c * mqk;
            }
            for row in &mut v {
                let (vp, vq) = (row[p], row[q]);
                row[p] = c * vp - s * vq;
                row[q] = s * vp + c * vq;
            }
        }
    }
    let values = [m[0][0], m[1][1], m[2][2]];
    // the eigenvectors are the columns of v
    let column = |k: usize| [v[0][k], v[1][k], v[2][k]];
    (values, [column(0), column(1), column(2)])
}

/// The normal of the plane that fits the points best (least squares),
/// signed along `like`.
fn fitted_normal(points: &[Point], like: Point) -> Option<Point> {
    if points.len() < 3 {
        return None;
    }
    let c = scale(
        points.iter().fold([0.0; 3], |a, &q| add(a, q)),
        1.0 / points.len() as f64,
    );
    let mut m = [[0.0f64; 3]; 3];
    for &q in points {
        let d = sub(q, c);
        for (i, row) in m.iter_mut().enumerate() {
            for (j, value) in row.iter_mut().enumerate() {
                *value += d[i] * d[j];
            }
        }
    }
    let (values, axes) = eigen_sym(m);
    let k = (0..3).min_by(|&a, &b| values[a].total_cmp(&values[b]))?;
    let normal = axes[k];
    Some(if dot(normal, like) < 0.0 {
        scale(normal, -1.0)
    } else {
        normal
    })
}

/// Triangles of a convex polygon (points may lie on its sides): a fan
/// from the corner that gives the fewest turned or flat triangles (a fan
/// from a point on a side turns a sliver over where rounding puts the
/// point just outside).
fn fan(polygon: &[u32], at: impl Fn(u32) -> Point) -> Vec<[u32; 3]> {
    let k = polygon.len();
    if k < 3 {
        return Vec::new();
    }
    let first = at(polygon[0]);
    let mut normal = [0.0; 3];
    for i in 1..k - 1 {
        normal = add(
            normal,
            cross(sub(at(polygon[i]), first), sub(at(polygon[i + 1]), first)),
        );
    }
    let length = norm(normal);
    if length <= 0.0 {
        return Vec::new();
    }
    let normal = scale(normal, 1.0 / length);
    let signed = |a: u32, b: u32, c: u32| dot(cross(sub(at(b), at(a)), sub(at(c), at(a))), normal);
    let scale_of = (0..k)
        .map(|i| norm(sub(at(polygon[(i + 1) % k]), at(polygon[i]))))
        .fold(0.0f64, f64::max);
    let flat = 1e-9 * scale_of * scale_of;
    let mut best = (usize::MAX, usize::MAX, 0);
    for c in 0..k {
        let (mut turned, mut flats) = (0, 0);
        for j in 1..k - 1 {
            let a = signed(polygon[c], polygon[(c + j) % k], polygon[(c + j + 1) % k]);
            if a < -flat {
                turned += 1;
            } else if a <= flat {
                flats += 1;
            }
        }
        if (turned, flats) < (best.0, best.1) {
            best = (turned, flats, c);
        }
    }
    let c = best.2;
    (1..k - 1)
        .map(|j| [polygon[c], polygon[(c + j) % k], polygon[(c + j + 1) % k]])
        .filter(|t| signed(t[0], t[1], t[2]).abs() > flat)
        .collect()
}

/// The border of a set of triangles as closed loops of points, each in
/// the order the triangles run along it.
fn border_loops(triangles: &[[u32; 3]]) -> Vec<Vec<u32>> {
    let mut directed: std::collections::HashSet<(u32, u32)> = std::collections::HashSet::new();
    for t in triangles {
        for i in 0..3 {
            directed.insert((t[i], t[(i + 1) % 3]));
        }
    }
    let mut next: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for &(a, b) in &directed {
        if !directed.contains(&(b, a)) {
            next.entry(a).or_default().push(b);
        }
    }
    let limit = directed.len();
    let mut loops = Vec::new();
    while let Some((&start, _)) = next.iter().find(|(_, v)| !v.is_empty()) {
        let mut ring = vec![start];
        let mut at = start;
        loop {
            let Some(to) = next.get_mut(&at).and_then(|v| v.pop()) else {
                // a border that does not close: not a loop
                return vec![Vec::new(); 3];
            };
            if to == start {
                break;
            }
            ring.push(to);
            at = to;
            if ring.len() > limit {
                return vec![Vec::new(); 3];
            }
        }
        loops.push(ring);
    }
    loops
}

/// The triangulation of least area of a closed polygon, with the
/// polygon's orientation (Liepa 2003, area weight only); diagonals the
/// surface already has (`taken`) are not used, nor triangles with a
/// point twice or whose normal does not pass `facing`.
fn fill(
    polygon: &[u32],
    at: impl Fn(u32) -> Point,
    taken: impl Fn(u32, u32) -> bool,
    facing: impl Fn([u32; 3], Point) -> bool,
) -> Option<Vec<[u32; 3]>> {
    let m = polygon.len();
    if m < 3 {
        return None;
    }
    let allowed = |i: usize, j: usize| {
        j == i + 1
            || (i == 0 && j == m - 1)
            || (polygon[i] != polygon[j] && !taken(polygon[i], polygon[j]))
    };
    let mut cost = vec![f64::INFINITY; m * m];
    let mut split = vec![usize::MAX; m * m];
    for i in 0..m - 1 {
        cost[i * m + i + 1] = 0.0;
    }
    for gap in 2..m {
        for i in 0..m - gap {
            let j = i + gap;
            if !allowed(i, j) {
                continue;
            }
            let (pi, pj) = (at(polygon[i]), at(polygon[j]));
            for k in i + 1..j {
                let (a, b) = (cost[i * m + k], cost[k * m + j]);
                if !(a.is_finite() && b.is_finite()) {
                    continue;
                }
                let (p, q, r) = (polygon[i], polygon[k], polygon[j]);
                if p == q || q == r || p == r {
                    continue;
                }
                let normal = cross(sub(at(q), pi), sub(pj, pi));
                // no flat triangle: its height above its longest side is
                // at least a ten-thousandth of that side
                let longest = norm(sub(at(q), pi))
                    .max(norm(sub(pj, pi)))
                    .max(norm(sub(pj, at(q))));
                if norm(normal) <= 1e-4 * longest * longest || !facing([p, q, r], normal) {
                    continue;
                }
                let c = a + b + 0.5 * norm(normal);
                if c < cost[i * m + j] {
                    cost[i * m + j] = c;
                    split[i * m + j] = k;
                }
            }
        }
    }
    if !cost[m - 1].is_finite() {
        return None;
    }
    let mut out = Vec::with_capacity(m - 2);
    let mut stack = vec![(0usize, m - 1)];
    while let Some((i, j)) = stack.pop() {
        if j <= i + 1 {
            continue;
        }
        let k = split[i * m + j];
        if k == usize::MAX {
            return None;
        }
        out.push([polygon[i], polygon[k], polygon[j]]);
        stack.push((i, k));
        stack.push((k, j));
    }
    Some(out)
}

/// The surface with the caps applied: the removed triangles left out, the
/// new ones added, unused points dropped. `origin` gives for every
/// triangle the one of the input it comes from (its part, where it was
/// split), or [`NONE`] for a cap triangle, with `cap_of` the number of
/// its gap. Caps that would change the same triangle are applied first
/// come, first served.
pub struct Capped {
    pub points: Vec<Point>,
    pub triangles: Vec<[u32; 3]>,
    pub origin: Vec<u32>,
    pub cap_of: Vec<u32>,
}

pub fn apply_caps(capping: &Capping) -> Capped {
    let surface = &capping.surface;
    let base = surface.points.len() as u32;
    let mut removed = vec![false; surface.triangles.len()];
    let mut all_points = surface.points.clone();
    let mut extra: Vec<([u32; 3], u32, u32)> = Vec::new();
    for (k, c) in capping.caps.iter().enumerate() {
        let Ok(c) = c else { continue };
        if c.removed.iter().any(|&t| removed[t as usize]) {
            continue;
        }
        for &t in &c.removed {
            removed[t as usize] = true;
        }
        for &(p, q) in &c.moved {
            all_points[p as usize] = q;
        }
        let offset = all_points.len() as u32;
        all_points.extend(&c.points);
        let map = |p: u32| if p < base { p } else { offset + (p - base) };
        for (tri, &o) in c.added.iter().zip(&c.origin) {
            let from = if o == NONE {
                NONE
            } else {
                capping.parent[o as usize]
            };
            extra.push((tri.map(map), from, if o == NONE { k as u32 } else { NONE }));
        }
    }
    let mut kept: Vec<([u32; 3], u32, u32)> = surface
        .triangles
        .iter()
        .enumerate()
        .filter(|(t, _)| !removed[*t])
        .map(|(t, &tri)| (tri, capping.parent[t], NONE))
        .collect();
    kept.extend(extra);
    let mut renumber = vec![NONE; all_points.len()];
    let mut points = Vec::new();
    for (tri, _, _) in &kept {
        for &p in tri {
            if renumber[p as usize] == NONE {
                renumber[p as usize] = points.len() as u32;
                points.push(all_points[p as usize]);
            }
        }
    }
    Capped {
        points,
        triangles: kept
            .iter()
            .map(|(tri, _, _)| tri.map(|p| renumber[p as usize]))
            .collect(),
        origin: kept.iter().map(|k| k.1).collect(),
        cap_of: kept.iter().map(|k| k.2).collect(),
    }
}

/// The point of triangle a, b, c closest to q (Ericson, Real-Time
/// Collision Detection, 5.1.5).
fn closest_on_triangle(q: Point, a: Point, b: Point, c: Point) -> Point {
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(q, a));
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(q, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return add(a, scale(ab, d1 / (d1 - d3)));
    }
    let cp = sub(q, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return add(a, scale(ac, d2 / (d2 - d6)));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        return add(b, scale(sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
    }
    let denom = 1.0 / (va + vb + vc);
    add(a, add(scale(ab, vb * denom), scale(ac, vc * denom)))
}
