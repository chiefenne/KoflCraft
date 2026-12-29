//! Finding the section of a 2D part (PL-01 to PL-06).
//!
//! A part is 2D when it is one section pushed straight through a
//! thickness: two flat parallel faces, and between them only walls that
//! run along the push. A STEP file says this exactly; in triangles the two
//! flat faces are the facets that lie in the lowest and the highest plane
//! across the push, and every other facet stands on edge when looked at
//! along it. A flat part without thickness is its own section (PL-02).
//!
//! The section is the outline of the lower flat face, written in the
//! coordinates of its plane ([`Plane`]): for a part that lies in x-y these
//! are x and y themselves.

use std::collections::BTreeMap;

use mesh_algorithms::mesh2d::{Curve, P2, recognise};
use mesh_core::geometry::{Vec3, symmetric_eigen};
use mesh_geometry::cad::CadSurface;
use mesh_geometry::step::StepBrep;
use mesh_geometry::step_exact::to_core;

use super::{Plane, RecognisedReport};

/// The section found in a part.
#[derive(Clone, Debug)]
pub struct Found {
    pub plane: Plane,
    /// None for a flat part.
    pub thickness: Option<f64>,
    /// The outer loop first, counter-clockwise; then the holes, clockwise,
    /// from left to right.
    pub loops: Vec<Vec<Curve>>,
    /// For an outline read from facets: what it was recognised as.
    pub recognised: Option<RecognisedReport>,
    /// The other directions along which the part is one section too, with
    /// the thickness there (a box has three): the thinnest was taken.
    pub also: Vec<([f64; 3], f64)>,
}

/// Why a part is not one section.
#[derive(Clone, Debug, PartialEq)]
pub struct NotFlat(pub String);

impl std::fmt::Display for NotFlat {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

fn arr(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn vec(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// A direction with its largest component positive: a normal and its
/// opposite are one direction of pushing.
fn direction(n: Vec3) -> Option<Vec3> {
    let l = n.length();
    if !(l > 0.0 && l.is_finite()) {
        return None;
    }
    let n = n / l;
    let a = arr(n);
    let k = (0..3).max_by(|&i, &j| a[i].abs().total_cmp(&a[j].abs()))?;
    Some(if a[k] < 0.0 { n * -1.0 } else { n })
}

fn add_direction(list: &mut Vec<Vec3>, n: Vec3) {
    if let Some(n) = direction(n)
        && !list.iter().any(|m| m.cross(n).length() < 1e-9)
    {
        list.push(n);
    }
}

/// The plane of the section across the direction `n`, at height `h` from
/// the origin.
fn plane_at(n: Vec3, h: f64) -> Plane {
    Plane::with_normal(arr(n * h), arr(n))
}

// ---------------------------------------------------------------- STEP

/// The section of a STEP part, in the metres the file is read in.
pub fn in_step(brep: &StepBrep) -> Result<Found, NotFlat> {
    if let Some(first) = brep.skipped.first() {
        return Err(NotFlat(format!(
            "the STEP file has faces that could not be read ({first})"
        )));
    }
    let [body] = brep.bodies.as_slice() else {
        return Err(NotFlat(format!(
            "the file has {} bodies, and the 2D mesher takes a part of one body",
            brep.bodies.len()
        )));
    };
    if body.faces.is_empty() {
        return Err(NotFlat("the part has no faces".to_owned()));
    }
    // the size of the part, from the ends of its edges
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &f in &body.faces {
        for &e in &brep.faces[f].edges {
            for p in brep.edges[e].ends {
                for (k, x) in arr(to_core(p)).into_iter().enumerate() {
                    lo[k] = lo[k].min(x);
                    hi[k] = hi[k].max(x);
                }
            }
        }
    }
    let diagonal = (vec(hi) - vec(lo)).length();
    if !(diagonal > 0.0 && diagonal.is_finite()) {
        return Err(NotFlat("the part has no size".to_owned()));
    }
    let tolerance = 1e-7 * diagonal;
    let outward = |f: usize| match &brep.faces[f].surface {
        CadSurface::Plane { frame } => {
            let z = to_core(frame.z);
            Some((
                if brep.faces[f].same_sense {
                    z
                } else {
                    z * -1.0
                },
                to_core(frame.origin),
            ))
        }
        _ => None,
    };
    let mut candidates = Vec::new();
    for &f in &body.faces {
        if let Some((n, _)) = outward(f) {
            add_direction(&mut candidates, n);
        }
    }
    if candidates.is_empty() {
        return Err(NotFlat("the part has no flat face".to_owned()));
    }
    // a flat part: every face in one plane
    if !body.solid {
        let n = candidates[0];
        let mut heights = Vec::new();
        for &f in &body.faces {
            match outward(f) {
                Some((m, origin)) if m.cross(n).length() < 1e-9 => heights.push(origin.dot(n)),
                _ => {
                    return Err(NotFlat(
                        "the part is a surface that is not flat: a 2D part is a solid of one thickness or one flat face"
                            .to_owned(),
                    ));
                }
            }
        }
        let h = heights[0];
        if heights.iter().any(|x| (x - h).abs() > tolerance) {
            return Err(NotFlat(
                "the flat faces of the part lie in several planes".to_owned(),
            ));
        }
        let plane = plane_at(n, h);
        let loops = step_loops(brep, &body.faces, &plane, diagonal)?;
        return Ok(Found {
            plane,
            thickness: None,
            loops: canonical(loops, diagonal)?,
            recognised: None,
            also: Vec::new(),
        });
    }
    // a solid: the directions along which it is one section
    let mut found: Vec<(Vec3, f64, f64, Vec<usize>)> = Vec::new();
    let mut why = String::new();
    for &n in &candidates {
        match step_axis(brep, &body.faces, n, tolerance) {
            Ok((bottom, top, faces)) => found.push((n, bottom, top, faces)),
            Err(reason) if why.is_empty() => why = reason,
            Err(_) => {}
        }
    }
    found.sort_by(|a, b| (a.2 - a.1).total_cmp(&(b.2 - b.1)));
    let Some((n, bottom, top, faces)) = found.first().cloned() else {
        return Err(NotFlat(format!(
            "the part is not one section pushed straight through: {why}"
        )));
    };
    let plane = plane_at(n, bottom);
    let loops = step_loops(brep, &faces, &plane, diagonal)?;
    Ok(Found {
        plane,
        thickness: Some(top - bottom),
        loops: canonical(loops, diagonal)?,
        recognised: None,
        also: found[1..].iter().map(|f| (arr(f.0), f.2 - f.1)).collect(),
    })
}

/// Whether the faces are one section pushed along `n`: the heights of the
/// two flat faces and the faces of the lower one.
fn step_axis(
    brep: &StepBrep,
    faces: &[usize],
    n: Vec3,
    tolerance: f64,
) -> Result<(f64, f64, Vec<usize>), String> {
    let mut caps: Vec<(usize, f64, f64)> = Vec::new();
    for &f in faces {
        let face = &brep.faces[f];
        let across = |m: Vec3| m.dot(n).abs() < 1e-7;
        let side = match &face.surface {
            CadSurface::Plane { frame } => {
                let sense = if face.same_sense { 1.0 } else { -1.0 };
                let z = to_core(frame.z);
                let c = z.dot(n) * sense;
                if z.cross(n).length() < 1e-9 {
                    caps.push((f, to_core(frame.origin).dot(n), c));
                    continue;
                }
                across(z)
            }
            CadSurface::Cylinder { frame, .. } => to_core(frame.z).cross(n).length() < 1e-9,
            CadSurface::Nurbs(surface) => {
                // a wall along the push has its normal across it everywhere
                let ((u0, u1), (v0, v1)) = surface.domain();
                let mut ok = true;
                for i in 0..=8 {
                    for j in 0..=8 {
                        let u = u0 + (u1 - u0) * (i as f64 + 0.5) / 9.5;
                        let v = v0 + (v1 - v0) * (j as f64 + 0.5) / 9.5;
                        match face.surface.at(u, v) {
                            Some((_, m)) => ok &= across(to_core(m)),
                            None => ok = false,
                        }
                    }
                }
                ok
            }
            _ => false,
        };
        if !side {
            return Err(format!(
                "a {} face neither lies across the direction ({:.3}, {:.3}, {:.3}) nor runs along it",
                face.surface.kind(),
                n.x,
                n.y,
                n.z
            ));
        }
    }
    let top = caps.iter().map(|c| c.1).fold(f64::NEG_INFINITY, f64::max);
    let bottom = caps.iter().map(|c| c.1).fold(f64::INFINITY, f64::min);
    if top - bottom <= tolerance {
        return Err("it has no thickness".to_owned());
    }
    let mut lower = Vec::new();
    for &(f, h, c) in &caps {
        if c < 0.0 && (h - bottom).abs() <= tolerance {
            lower.push(f);
        } else if !(c > 0.0 && (h - top).abs() <= tolerance) {
            return Err(format!(
                "a flat face lies between the two ends, {:.6} above the lower one (a step in the thickness)",
                h - bottom
            ));
        }
    }
    if lower.is_empty() {
        return Err("it has no lower flat face".to_owned());
    }
    Ok((bottom, top, lower))
}

/// The outline of flat faces of a STEP part as loops of curves in the
/// plane: the edges that only one of the faces has.
fn step_loops(
    brep: &StepBrep,
    faces: &[usize],
    plane: &Plane,
    diagonal: f64,
) -> Result<Vec<Vec<Curve>>, NotFlat> {
    let mut used: BTreeMap<usize, usize> = BTreeMap::new();
    for &f in faces {
        for lp in &brep.faces[f].loops {
            for &(e, _) in lp {
                *used.entry(e).or_insert(0) += 1;
            }
        }
    }
    let curve = |e: usize, forward: bool| {
        step_edge(brep, e, forward, plane, diagonal)
            .ok_or_else(|| NotFlat("an edge of the flat face has no length".to_owned()))
    };
    let mut loops = Vec::new();
    if faces.len() == 1 {
        for lp in &brep.faces[faces[0]].loops {
            // a seam run there and back bounds nothing
            let edges: Vec<(usize, bool)> =
                lp.iter().copied().filter(|(e, _)| used[e] == 1).collect();
            if edges.is_empty() {
                continue;
            }
            loops.push(
                edges
                    .into_iter()
                    .map(|(e, f)| curve(e, f))
                    .collect::<Result<_, _>>()?,
            );
        }
        return Ok(loops);
    }
    // several faces in the plane: their common edges fall away, and the
    // rest is chained end to start
    let mut open: Vec<Curve> = Vec::new();
    for &f in faces {
        for lp in &brep.faces[f].loops {
            for &(e, forward) in lp {
                if used[&e] == 1 {
                    open.push(curve(e, forward)?);
                }
            }
        }
    }
    let near = 1e-6 * diagonal;
    while let Some(first) = open.pop() {
        let start = first.start();
        let mut chain = vec![first];
        loop {
            let end = chain[chain.len() - 1].end();
            if d2(end, start) <= near && (chain.len() > 1 || chain[0].length() > near) {
                break;
            }
            let Some(next) = open.iter().position(|c| d2(c.start(), end) <= near) else {
                return Err(NotFlat(
                    "the outline of the flat faces does not close".to_owned(),
                ));
            };
            chain.push(open.swap_remove(next));
        }
        loops.push(chain);
    }
    Ok(loops)
}

fn d2(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// One edge of a STEP face in the plane: a line, an arc, or its points so
/// close together that the chords are the curve.
fn step_edge(
    brep: &StepBrep,
    e: usize,
    forward: bool,
    plane: &Plane,
    diagonal: f64,
) -> Option<Curve> {
    let c = &brep.edges[e].curve;
    let (a, b) = c.domain();
    let at = |s: f64| {
        let u = if forward {
            a + (b - a) * s
        } else {
            b - (b - a) * s
        };
        plane.local(arr(to_core(c.point(u)))).0
    };
    let mut n = 64;
    let mut samples: Vec<P2> = (0..=n).map(|i| at(i as f64 / n as f64)).collect();
    match recognise::edge(&samples, 1e-9 * diagonal) {
        Some(Curve::Smooth { .. }) | None => {}
        found => return found,
    }
    let fine = 2e-7 * diagonal;
    while n < 16384 {
        let worst = (0..n)
            .map(|i| {
                let m = at((i as f64 + 0.5) / n as f64);
                mesh_algorithms::mesh2d::curve::segment_distance(m, samples[i], samples[i + 1])
            })
            .fold(0.0, f64::max);
        if worst <= fine {
            break;
        }
        n *= 2;
        samples = (0..=n).map(|i| at(i as f64 / n as f64)).collect();
    }
    Curve::smooth(samples)
}

// ----------------------------------------------------------- triangles

/// The section of a part of triangles (an STL or a surface file), in the
/// numbers of its points. The points are welded: a corner two facets share
/// is one point.
pub fn in_triangles(points: &[[f64; 3]], triangles: &[[usize; 3]]) -> Result<Found, NotFlat> {
    if triangles.is_empty() {
        return Err(NotFlat("the part has no facets".to_owned()));
    }
    let p = |i: usize| vec(points[i]);
    let (mut lo, mut hi, mut most) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3], 0.0f64);
    for t in triangles {
        for &v in t {
            for k in 0..3 {
                lo[k] = lo[k].min(points[v][k]);
                hi[k] = hi[k].max(points[v][k]);
                most = most.max(points[v][k].abs());
            }
        }
    }
    let diagonal = (vec(hi) - vec(lo)).length();
    if !(diagonal > 0.0 && diagonal.is_finite()) {
        return Err(NotFlat("the part has no size".to_owned()));
    }
    // the numbers of an STL are single precision: seven digits of the
    // largest coordinate
    let noise = 5e-7 * most.max(diagonal);
    // the directions to try: the main axes of the facet normals (the push
    // is one of them, as every wall's normal lies across it) and the
    // normals that most of the area has
    let mut m = [[0.0; 3]; 3];
    // both maps below are walked, so they are ordered ones: the order of a
    // hash map would change the last digits of the section between two runs
    let mut by_normal: BTreeMap<[i64; 3], (f64, Vec3)> = BTreeMap::new();
    for t in triangles {
        let n = (p(t[1]) - p(t[0])).cross(p(t[2]) - p(t[0]));
        let area = 0.5 * n.length();
        let Some(d) = direction(n) else { continue };
        let a = arr(d);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += area * a[i] * a[j];
            }
        }
        let key = a.map(|x| (x * 1e4).round() as i64);
        let slot = by_normal
            .entry(key)
            .or_insert((0.0, Vec3::new(0.0, 0.0, 0.0)));
        slot.0 += area;
        slot.1 = slot.1 + d * area;
    }
    let mut candidates = Vec::new();
    for v in symmetric_eigen(m).1 {
        add_direction(&mut candidates, v);
    }
    let mut groups: Vec<(f64, Vec3)> = by_normal.into_values().collect();
    groups.sort_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then(arr(a.1)[0].total_cmp(&arr(b.1)[0]))
    });
    for (_, n) in groups.into_iter().take(12) {
        add_direction(&mut candidates, n);
    }
    let mut found: Vec<(Vec3, f64, f64)> = Vec::new();
    let mut why = String::new();
    for &n in &candidates {
        match triangle_axis(points, triangles, n, noise) {
            Ok((bottom, top)) => found.push((n, bottom, top)),
            Err(reason) if why.is_empty() => why = reason,
            Err(_) => {}
        }
    }
    found.sort_by(|a, b| (a.2 - a.1).total_cmp(&(b.2 - b.1)));
    let Some(&(n, bottom, top)) = found.first() else {
        return Err(NotFlat(format!(
            "the part is not one section pushed straight through: {why}"
        )));
    };
    let flat = top - bottom <= noise;
    let plane = plane_at(n, bottom);
    // the outline of the lower flat face: the edges that one of its
    // facets has alone
    let mut edges: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for t in triangles {
        if flat || t.iter().all(|&v| (p(v).dot(n) - bottom).abs() <= noise) {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
    }
    let mut next: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&(a, b), &count) in &edges {
        if count == 1 {
            next.entry(a).or_default().push(b);
            next.entry(b).or_default().push(a);
        }
    }
    let local = |v: usize| plane.local(points[v]).0;
    if let Some((&v, _)) = next.iter().find(|(_, to)| to.len() != 2) {
        let at = local(v);
        return Err(NotFlat(format!(
            "the outline of the flat face touches itself or is open at x {:.6}, y {:.6} of its plane",
            at[0], at[1]
        )));
    }
    let mut polygons: Vec<Vec<P2>> = Vec::new();
    let mut seen: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
    for &start in next.keys() {
        if seen.contains(&start) {
            continue;
        }
        let mut polygon = Vec::new();
        let (mut before, mut v) = (usize::MAX, start);
        loop {
            seen.insert(v);
            polygon.push(local(v));
            let to = &next[&v];
            let ahead = if to[0] != before { to[0] } else { to[1] };
            before = v;
            v = ahead;
            if v == start {
                break;
            }
        }
        polygons.push(polygon);
    }
    if polygons.is_empty() {
        return Err(NotFlat(
            "the flat face of the part has no outline".to_owned(),
        ));
    }
    let mut report = RecognisedReport {
        lines: 0,
        arcs: 0,
        smooth: 0,
        corner_error: 0.0,
        facet_error: 0.0,
    };
    let mut loops = Vec::new();
    for polygon in &polygons {
        let Some(r) = recognise::closed_polygon(polygon, noise, CORNER) else {
            return Err(NotFlat(
                "a loop of the outline has fewer than three corners".to_owned(),
            ));
        };
        report.lines += r.lines;
        report.arcs += r.arcs;
        report.smooth += r.smooth;
        report.corner_error = report.corner_error.max(r.corner_error);
        report.facet_error = report.facet_error.max(r.facet_error);
        loops.push(r.curves);
    }
    Ok(Found {
        plane,
        thickness: (!flat).then_some(top - bottom),
        loops: canonical(loops, diagonal)?,
        recognised: Some(report),
        also: found[1..].iter().map(|f| (arr(f.0), f.2 - f.1)).collect(),
    })
}

/// A corner of an outline of facets that turns by more than this (radians,
/// 34°) is a corner of the part; a gentler one is a bend of a curve.
const CORNER: f64 = 0.6;

/// Whether the triangles are one section pushed along `n`: the heights of
/// the two flat faces (equal for a flat part).
fn triangle_axis(
    points: &[[f64; 3]],
    triangles: &[[usize; 3]],
    n: Vec3,
    noise: f64,
) -> Result<(f64, f64), String> {
    let h = |v: usize| vec(points[v]).dot(n);
    let (mut bottom, mut top) = (f64::INFINITY, f64::NEG_INFINITY);
    for t in triangles {
        for &v in t {
            bottom = bottom.min(h(v));
            top = top.max(h(v));
        }
    }
    if top - bottom <= noise {
        return Ok((bottom, top));
    }
    let plane = plane_at(n, bottom);
    for t in triangles {
        let hs = t.map(h);
        let level = hs.iter().all(|x| (x - hs[0]).abs() <= noise);
        if level {
            if (hs[0] - bottom).abs() > noise && (hs[0] - top).abs() > noise {
                return Err(format!(
                    "a flat facet lies between the two ends, {:.6} above the lower one, across the direction ({:.3}, {:.3}, {:.3})",
                    hs[0] - bottom,
                    n.x,
                    n.y,
                    n.z
                ));
            }
            continue;
        }
        // a wall stands on edge: its corners in a row when seen along n
        let q = t.map(|v| plane.local(points[v]).0);
        let far = (0..3)
            .max_by(|&i, &j| d2(q[i], q[(i + 1) % 3]).total_cmp(&d2(q[j], q[(j + 1) % 3])))
            .unwrap_or(0);
        let (a, b, c) = (q[far], q[(far + 1) % 3], q[(far + 2) % 3]);
        let off = mesh_algorithms::mesh2d::curve::segment_distance(c, a, b);
        if off > 4.0 * noise {
            return Err(format!(
                "a facet neither lies across the direction ({:.3}, {:.3}, {:.3}) nor runs along it (it leans by {:.6})",
                n.x, n.y, n.z, off
            ));
        }
    }
    Ok((bottom, top))
}

// ------------------------------------------------------------ the order

/// The loops in their order: the outer loop first and counter-clockwise,
/// the holes clockwise from left to right, each loop from its lowest left
/// corner.
fn canonical(loops: Vec<Vec<Curve>>, diagonal: f64) -> Result<Vec<Vec<Curve>>, NotFlat> {
    let mut measured: Vec<(f64, P2, Vec<Curve>)> = loops
        .into_iter()
        .map(|l| {
            let mut area = 0.0;
            let (mut lo, mut first) = ([f64::INFINITY; 2], true);
            let mut last = [0.0; 2];
            let mut corners = Vec::new();
            for c in &l {
                for t in c.sample(1e-5 * diagonal, 0.0) {
                    let q = c.point(t);
                    if !first {
                        area += 0.5 * (last[0] * q[1] - q[0] * last[1]);
                    }
                    first = false;
                    last = q;
                    lo = [lo[0].min(q[0]), lo[1].min(q[1])];
                    corners.push(q);
                }
            }
            if let Some(&q) = corners.first() {
                area += 0.5 * (last[0] * q[1] - q[0] * last[1]);
            }
            (area, lo, l)
        })
        .collect();
    if measured
        .iter()
        .any(|m| m.0.abs() <= 1e-14 * diagonal * diagonal)
    {
        return Err(NotFlat("a loop of the outline has no area".to_owned()));
    }
    // the outer loop is the largest
    measured.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
    let (outer, holes) = measured.split_at_mut(1);
    holes.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]).then(a.1[1].total_cmp(&b.1[1])));
    let _ = outer;
    Ok(measured
        .into_iter()
        .enumerate()
        .map(|(i, (area, _, mut l))| {
            if (area > 0.0) != (i == 0) {
                l.reverse();
                for c in &mut l {
                    *c = c.reversed();
                }
            }
            // from the corner that is lowest, then leftmost
            let key = |c: &Curve| {
                let s = c.start();
                (s[1], s[0])
            };
            let first = (0..l.len())
                .min_by(|&a, &b| {
                    let (ka, kb) = (key(&l[a]), key(&l[b]));
                    ka.0.total_cmp(&kb.0).then(ka.1.total_cmp(&kb.1))
                })
                .unwrap_or(0);
            l.rotate_left(first);
            l
        })
        .collect())
}
