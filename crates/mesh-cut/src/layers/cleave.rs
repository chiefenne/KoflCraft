//! Cut cells that wrap round a convex edge of the outer surface are cut in
//! two along the edge.
//!
//! Such a cell has two (or more) tops at an angle and its centroid lies
//! beside at least one of them, not above it: the line from the layer cell
//! below to the cell would leave through the wrong side of the face, and
//! the discretisation refuses that. A plane through the edge, along the
//! bisector of the two tops, leaves one top to each half, with the centroid
//! above it.

use crate::builder::MeshBuilder;
use crate::geometry::{add, cross, dot, norm, polygon_area_centroid, scale, sub};
use crate::mesh::Mesh;
use std::collections::{HashMap, HashSet};

type P3 = [f64; 3];

/// A plane through a cell.
#[derive(Debug, Clone, Copy)]
pub(super) struct Plane {
    pub point: P3,
    pub normal: P3,
}

/// A cell cut in two by a plane. The rings are turned out of the cell;
/// nodes from `mesh.points.len()` on are the new points.
#[derive(Debug, Clone)]
pub(super) struct Halves {
    pub cell: usize,
    /// Edge (lower node first) and position.
    pub new: Vec<((u32, u32), P3)>,
    /// (face of the mesh, ring) of the two halves.
    pub part: [Vec<(u32, Vec<u32>)>; 2],
    /// The face between them, out of the first half.
    pub section: Vec<u32>,
    /// Smallest cosine between the tops of a half and the line to them from
    /// its centroid.
    pub quality: f64,
}

/// Cuts cell `c` with `plane`; `None` when that does not give two simple
/// polyhedra. `top` tells the faces of the outer surface. Those of a half
/// count as one for its quality, or each on its own (`apart`).
pub(super) fn halves(
    mesh: &Mesh,
    c: usize,
    plane: &Plane,
    top: &dyn Fn(usize) -> bool,
    apart: bool,
) -> Option<Halves> {
    let np = mesh.points.len() as u32;
    let mut size = 0.0f64;
    for (f, _) in mesh.cell_face_iter(c) {
        for &i in mesh.face(f) {
            size = size.max(norm(sub(mesh.points[i as usize], plane.point)));
        }
    }
    let tol = 1e-6 * size;
    let side = |i: u32| {
        let d = dot(sub(mesh.points[i as usize], plane.point), plane.normal);
        if d.abs() <= tol { 0.0 } else { d }
    };
    let mut new: Vec<((u32, u32), P3)> = Vec::new();
    let mut part: [Vec<(u32, Vec<u32>)>; 2] = [Vec::new(), Vec::new()];
    for (f, nb) in mesh.cell_face_iter(c) {
        let mut r = mesh.face(f).to_vec();
        if nb {
            r.reverse();
        }
        let d: Vec<f64> = r.iter().map(|&i| side(i)).collect();
        let (up, down) = (d.iter().any(|&v| v > 0.0), d.iter().any(|&v| v < 0.0));
        match (up, down) {
            (true, false) => part[0].push((f as u32, r)),
            (false, true) => part[1].push((f as u32, r)),
            (false, false) => return None,
            (true, true) => {
                let k = r.len();
                let (mut a, mut b): (Vec<u32>, Vec<u32>) = (Vec::new(), Vec::new());
                let mut crossings = 0;
                for i in 0..k {
                    let j = (i + 1) % k;
                    if d[i] >= 0.0 {
                        a.push(r[i]);
                    }
                    if d[i] <= 0.0 {
                        b.push(r[i]);
                    }
                    if d[i] == 0.0 {
                        // through a node: the sides before and after differ
                        let h = (i + k - 1) % k;
                        if d[h] == 0.0 || d[j] == 0.0 {
                            return None;
                        }
                        if (d[h] > 0.0) != (d[j] > 0.0) {
                            crossings += 1;
                        } else {
                            return None;
                        }
                    }
                    if d[i] * d[j] < 0.0 {
                        crossings += 1;
                        let key = (r[i].min(r[j]), r[i].max(r[j]));
                        let n = new.iter().position(|e| e.0 == key).unwrap_or_else(|| {
                            let (p, q) = (mesh.points[key.0 as usize], mesh.points[key.1 as usize]);
                            let (dp, dq) = (side(key.0), side(key.1));
                            new.push((key, add(p, scale(sub(q, p), dp / (dp - dq)))));
                            new.len() - 1
                        }) as u32;
                        a.push(np + n);
                        b.push(np + n);
                    }
                }
                if crossings != 2 || a.len() < 3 || b.len() < 3 {
                    return None;
                }
                part[0].push((f as u32, a));
                part[1].push((f as u32, b));
            }
        }
    }
    if part[0].is_empty() || part[1].is_empty() {
        return None;
    }
    // the open edges of the first half close with the section
    let mut open: HashSet<(u32, u32)> = HashSet::new();
    for (_, r) in &part[0] {
        for i in 0..r.len() {
            let (u, v) = (r[i], r[(i + 1) % r.len()]);
            if !open.remove(&(v, u)) && !open.insert((u, v)) {
                return None;
            }
        }
    }
    let next: HashMap<u32, u32> = open.iter().map(|&(u, v)| (v, u)).collect();
    if next.len() != open.len() || next.len() < 3 {
        return None;
    }
    let start = *next.keys().min()?;
    let mut section = vec![start];
    let mut at = next[&start];
    while at != start {
        if section.len() > next.len() {
            return None;
        }
        section.push(at);
        at = *next.get(&at)?;
    }
    if section.len() != next.len() {
        return None;
    }
    let x = |i: u32| {
        if i < np {
            mesh.points[i as usize]
        } else {
            new[(i - np) as usize].1
        }
    };
    let geo = |r: &[u32]| {
        let pts: Vec<P3> = r.iter().map(|&i| x(i)).collect();
        let id: Vec<u32> = (0..r.len() as u32).collect();
        polygon_area_centroid(&pts, &id)
    };
    let mut quality = 1.0f64;
    let mut all = 0.0;
    let mut volume = [0.0; 2];
    for (h, p) in part.iter().enumerate() {
        let (sa, sc) = geo(&section);
        let sa = if h == 0 { sa } else { scale(sa, -1.0) };
        let mut faces: Vec<(P3, P3, bool)> = p
            .iter()
            .map(|(f, r)| {
                let (a, c) = geo(r);
                (a, c, top(*f as usize))
            })
            .collect();
        faces.push((sa, sc, false));
        let o = faces[0].1;
        let (mut v, mut m) = (0.0, [0.0; 3]);
        for (a, c, _) in &faces {
            let w = dot(sub(*c, o), *a) / 3.0;
            v += w;
            m = add(m, scale(add(scale(sub(*c, o), 0.75), o), w));
        }
        if v.is_nan() || v <= 0.0 {
            return None;
        }
        volume[h] = v;
        all += v;
        let m = scale(m, 1.0 / v);
        let (mut s, mut t, mut w) = ([0.0; 3], [0.0; 3], 0.0);
        let cos = |d: P3, s: P3| dot(d, s) / (norm(d) * norm(s)).max(f64::MIN_POSITIVE);
        for (a, c, is_top) in &faces {
            let d = sub(*c, m);
            if *is_top && apart {
                quality = quality.min(cos(d, *a));
            } else if *is_top {
                s = add(s, *a);
                t = add(t, scale(*c, norm(*a)));
                w += norm(*a);
            } else if dot(d, *a) <= 0.0 {
                return None;
            }
        }
        if w > 0.0 {
            quality = quality.min(cos(sub(scale(t, 1.0 / w), m), s));
        }
    }
    if volume[0].min(volume[1]) < 1e-3 * all {
        return None;
    }
    Some(Halves {
        cell: c,
        new,
        part,
        section,
        quality,
    })
}

/// A mesh with cells cut in two.
pub(super) struct Cleft {
    pub mesh: Mesh,
    /// The cell each new cell (they follow the others) was cut from.
    pub from: Vec<u32>,
    /// The new point on every edge that was cut (lower point first).
    pub inserted: HashMap<(u32, u32), u32>,
}

/// The mesh with the cells of `cut` in two halves: the first keeps the
/// number of the cell, the second is added at the end. Cells next to one
/// that is cut wait for the next pass. Also the cell of `mesh` every added
/// cell comes from.
pub(super) fn cleave(mesh: &Mesh, cut: Vec<Halves>) -> Result<Cleft, String> {
    let mut busy: HashSet<usize> = HashSet::new();
    let mut points = mesh.points.clone();
    let mut inserted: HashMap<(u32, u32), u32> = HashMap::new();
    let mut taken: Vec<(Halves, Vec<u32>)> = Vec::new();
    for h in cut {
        let near: Vec<usize> = mesh
            .cell_face_iter(h.cell)
            .filter(|&(f, _)| f < mesh.n_interior_faces())
            .map(|(f, nb)| if nb { mesh.owner[f] } else { mesh.neighbour[f] } as usize)
            .chain([h.cell])
            .collect();
        if near.iter().any(|c| busy.contains(c))
            || h.new.iter().any(|e| inserted.contains_key(&e.0))
        {
            continue;
        }
        busy.extend(near);
        let id: Vec<u32> = h
            .new
            .iter()
            .map(|(e, x)| {
                points.push(*x);
                let i = (points.len() - 1) as u32;
                inserted.insert(*e, i);
                i
            })
            .collect();
        taken.push((h, id));
    }
    let np = mesh.points.len() as u32;
    let nc = mesh.n_cells;
    let from: Vec<u32> = taken.iter().map(|t| t.0.cell as u32).collect();
    let mut b = MeshBuilder::new(points, nc + taken.len());
    b.allow_shared_pairs();
    let mut zone = mesh.cell_zone.clone();
    zone.extend(from.iter().map(|&c| mesh.cell_zone[c as usize]));
    b.set_zones(mesh.zones.clone(), zone);
    for bd in &mesh.boundaries {
        b.declare_boundary(&bd.name);
    }
    // the parts of the faces of the cut cells
    let mut parts: HashMap<u32, Vec<(Vec<u32>, usize, u32)>> = HashMap::new();
    for (k, (h, id)) in taken.iter().enumerate() {
        for (half, faces) in h.part.iter().enumerate() {
            let cell = if half == 0 { h.cell } else { nc + k } as u32;
            for (f, r) in faces {
                let r = r
                    .iter()
                    .map(|&i| if i < np { i } else { id[(i - np) as usize] })
                    .collect();
                parts.entry(*f).or_default().push((r, h.cell, cell));
            }
        }
    }
    let mut marked = vec![false; mesh.points.len()];
    for e in inserted.keys() {
        marked[e.0 as usize] = true;
        marked[e.1 as usize] = true;
    }
    let ni = mesh.n_interior_faces();
    let mut ring: Vec<u32> = Vec::new();
    for f in 0..mesh.n_faces() {
        let name = if f < ni {
            None
        } else {
            let k = mesh.boundary_of(f).ok_or("a face without a boundary")?;
            Some(mesh.boundaries[k].name.as_str())
        };
        if let Some(p) = parts.get(&(f as u32)) {
            for (r, old, cell) in p {
                // (turned out of the cell that is cut)
                match name {
                    Some(n) => b.add_boundary(r, *cell, n),
                    None => {
                        let (o, q) = (mesh.owner[f], mesh.neighbour[f]);
                        let other = if o as usize == *old { q } else { o };
                        b.add_interior(r, *cell, other);
                    }
                }
            }
            continue;
        }
        ring.clear();
        let r = mesh.face(f);
        for i in 0..r.len() {
            let (u, v) = (r[i], r[(i + 1) % r.len()]);
            ring.push(u);
            if marked[u as usize]
                && marked[v as usize]
                && let Some(&x) = inserted.get(&(u.min(v), u.max(v)))
            {
                ring.push(x);
            }
        }
        match name {
            Some(n) => b.add_boundary(&ring, mesh.owner[f], n),
            None => b.add_interior(&ring, mesh.owner[f], mesh.neighbour[f]),
        }
    }
    for (k, (h, id)) in taken.iter().enumerate() {
        let r: Vec<u32> = h
            .section
            .iter()
            .map(|&i| if i < np { i } else { id[(i - np) as usize] })
            .collect();
        b.add_interior(&r, h.cell as u32, (nc + k) as u32);
    }
    Ok(Cleft {
        mesh: b.finish()?,
        from,
        inserted,
    })
}

/// The plane through the points `u` and `v` of the edge between two tops
/// with the area vectors `s` and `t` (into the body), along their bisector.
pub(super) fn bisector(u: P3, v: P3, s: P3, t: P3) -> Option<Plane> {
    let unit = |v: P3| {
        let l = norm(v);
        (l > 0.0).then(|| scale(v, 1.0 / l))
    };
    let w = unit(add(unit(s)?, unit(t)?))?;
    let n = unit(cross(sub(v, u), w))?;
    Some(Plane {
        point: scale(add(u, v), 0.5),
        normal: n,
    })
}
