//! The solid cells under the columns, for bodies kept as a region of their
//! own.
//!
//! The background is cut both ways at the outer surface, so the solid cells
//! of the cut reach out to the tops of the columns. They follow the columns
//! down to the wall:
//!
//! 1. every point of the outer surface goes to its foot, and the points
//!    inside follow by a smooth displacement ([`sink`]);
//! 2. the solid cells take the wall faces of the first layer, one face per
//!    piece of a top, turned round ([`mend`]). Round a sharp edge or a
//!    corner of the body many feet lie on one line or point: the pieces
//!    there have no area and are left out, their edges close on the line;
//! 3. a solid cell that wraps round an inner edge of the body (between a fin
//!    and its base) has its centroid beside its wall faces, not below them:
//!    it is cut in two along the edge ([`unwrap`]);
//! 4. solid cells that got small or that the discretisation would refuse
//!    are merged with a solid neighbour, as the small cells of a plain cut
//!    ([`crate::cut::cut_both`]). A cell that no merge puts right is taken
//!    apart into pyramids ([`star`]).

use super::carve::{refused, star, unwrap};
use super::columns::{Fault, unit, within};
use super::inner::Stack;
use crate::Mesh;
use crate::cut::{Face, Parents, merge_all};
use crate::geometry::{add, dot, norm, polygon_area_centroid, scale, sub};
use rayon::prelude::*;
use std::collections::HashMap;

type P3 = [f64; 3];

/// Solid cells below this part of their background cell are merged. (They
/// are pressed together towards the wall, so less than for a plain cut.)
const SMALL: f64 = 0.1;

/// Solid cells side by side to their common face, the cosine between the line
/// of their centroids and its normal below this (78°), are joined with a
/// neighbour.
const FLAT: f64 = 0.2;

/// Passes over the solid cells to cut them in two, and to take those apart
/// that no merge puts right.
const PASSES: usize = 4;

/// More refused cells than this are not taken apart: that puts single cells
/// right, where many lie side by side it only makes more of them.
const FEW: usize = 20;

/// A wall piece whose area is below this part of the square of its longest
/// edge is a line.
const LINE: f64 = 1e-9;

/// The solid cells below the outer surface.
#[derive(Clone, Copy)]
pub(super) struct Below<'a> {
    /// The boundary of the cut mesh with their side of the outer surface,
    /// the one before the walls.
    pub boundary: usize,
    /// Number of fluid cells of the cut: the solid cells follow them.
    pub n_fluid: usize,
    /// Volume of the background cell of every cell of the cut.
    pub volume: &'a [f64],
    /// Per body: kept as a solid. Such a body has no wall boundary.
    pub kept: &'a [bool],
    /// The layers inside, if there are any.
    pub inner: Option<Stack<'a>>,
}

/// The solid cells below the tops of a mesh.
pub(super) struct Under<'a> {
    pub boundary: usize,
    /// Per body: kept as a solid.
    pub kept: Vec<bool>,
    /// Per cell: solid.
    pub solid: Vec<bool>,
    /// The solid cell below every top.
    pub cell: Vec<Option<u32>>,
    /// Volume of the background cell of every cell.
    volume: Vec<f64>,
    pub inner: Option<Stack<'a>>,
}

/// The solid side of the outer surface: which of its faces every point lies
/// in, to find the solid cell below a top when the tops were cut in pieces.
pub(super) struct Side<'a> {
    below: &'a Below<'a>,
    /// The solid cell of every face.
    cell: Vec<u32>,
    /// The faces with a point.
    at: HashMap<u32, Vec<u32>>,
}

impl<'a> Side<'a> {
    pub fn new(mesh: &Mesh, below: &'a Below<'a>) -> Self {
        let mut at: HashMap<u32, Vec<u32>> = HashMap::new();
        let mut cell = Vec::new();
        for f in mesh.boundaries[below.boundary].range() {
            for &n in mesh.face(f) {
                at.entry(n).or_default().push(cell.len() as u32);
            }
            cell.push(mesh.owner[f]);
        }
        Self { below, cell, at }
    }

    /// Takes the points put into the edges when cells were cut in two: they
    /// lie in the faces both ends lie in.
    pub fn insert(&mut self, points: &HashMap<(u32, u32), u32>) {
        for (&(a, b), &x) in points {
            let (Some(p), Some(q)) = (self.at.get(&a), self.at.get(&b)) else {
                continue;
            };
            let v: Vec<u32> = p.iter().filter(|f| q.contains(f)).copied().collect();
            if !v.is_empty() {
                self.at.insert(x, v);
            }
        }
    }

    /// Finds the solid cell below every top: that of the face with all its
    /// corners.
    pub fn under(&self, mesh: &Mesh, tops: &[(usize, usize)], origin: &[u32]) -> Under<'a> {
        let within = |f: u32, n: &u32| self.at.get(n).is_some_and(|v| v.contains(&f));
        let cell = tops
            .iter()
            .map(|&(f, _)| {
                let r = mesh.face(f);
                self.at
                    .get(&r[0])?
                    .iter()
                    .find(|&&g| r.iter().all(|n| within(g, n)))
                    .map(|&g| self.cell[g as usize])
            })
            .collect();
        Under {
            boundary: self.below.boundary,
            kept: self.below.kept.to_vec(),
            solid: origin
                .iter()
                .map(|&c| c as usize >= self.below.n_fluid)
                .collect(),
            cell,
            volume: origin
                .iter()
                .map(|&c| self.below.volume[c as usize])
                .collect(),
            inner: self.below.inner,
        }
    }
}

/// The solid cells after [`mend`].
pub(super) struct Mended {
    /// Their faces among themselves and on the boundaries of the mesh, with
    /// the new cells counted from 0.
    pub faces: Vec<Face>,
    /// The new cell behind every wall piece, `None` where the piece is a
    /// line or a point.
    pub behind: Vec<Option<u32>>,
    /// The cells of the cut in every new cell, the largest part first.
    pub members: Vec<Vec<u32>>,
    /// Cells that found no neighbour to merge into.
    pub failed: usize,
    /// Cells with a face that the discretisation refuses.
    pub refused: usize,
}

/// Puts the solid cells together: `faces` are their own (cells numbered as
/// in `mesh`), `wall` the wall pieces with their solid cell, turned into the
/// solid. Cells round an inner edge are cut in two (that adds points), small
/// cells and cells the discretisation refuses are merged, and those that no
/// merge puts right taken apart if they are [`FEW`].
pub(super) fn mend(
    mesh: &Mesh,
    under: &Under<'_>,
    points: &mut Vec<P3>,
    faces: Vec<Face>,
    wall: Vec<(Vec<u32>, u32)>,
) -> Result<Mended, Fault> {
    // (a cell of the cut between two tops back to back has no face left)
    let mut local = vec![u32::MAX; mesh.n_cells];
    let mut cells: Vec<u32> = Vec::new();
    let mut number = |c: u32| {
        let n = &mut local[c as usize];
        if *n == u32::MAX {
            *n = cells.len() as u32;
            cells.push(c);
        }
        *n
    };
    let mut all: Vec<Face> = Vec::with_capacity(faces.len() + wall.len());
    for f in faces {
        let a = number(f.a);
        let b = if f.b < 0 {
            f.b
        } else {
            i64::from(number(f.b as u32))
        };
        all.push(Face { ring: f.ring, a, b });
    }
    let mut behind: Vec<Option<u32>> = vec![None; wall.len()];
    let mut taken: Vec<u32> = Vec::new();
    for (i, (ring, c)) in wall.into_iter().enumerate() {
        if is_line(points, &ring) {
            continue;
        }
        taken.push(i as u32);
        let b = -(under.boundary as i64) - 1;
        let mut ring = ring;
        ring.reverse();
        all.push(Face {
            ring,
            a: number(c),
            b,
        });
    }
    let names: Vec<String> = mesh.boundaries.iter().map(|b| b.name.clone()).collect();
    let from = Parents {
        zone: &mesh.cell_zone,
        zones: &mesh.zones,
        volume: &under.volume,
        flat: FLAT,
    };
    for _ in 0..PASSES {
        if !unwrap(&from, points, &mut all, &mut cells, &names, under.boundary)? {
            break;
        }
    }
    // small cells are merged, and those that no merge puts right are taken
    // apart first
    let mut whole = vec![true; cells.len()];
    let mut best = None;
    for pass in 0.. {
        let mut count = [0; 3];
        let (f, parent, covers, _, to) = merge_all(
            &from,
            points,
            all.clone(),
            cells.clone(),
            whole.clone(),
            &names,
            SMALL,
            &mut count,
        )?;
        let wrong = refused(&from, points, &f, &parent, &names)?;
        let n = wrong.iter().filter(|w| **w).count();
        if best.as_ref().is_none_or(|b: &(usize, _)| n < b.0) {
            best = Some((n, (f, parent, covers, count[1])));
        }
        if n == 0 || n > FEW || pass == PASSES {
            break;
        }
        let chosen: Vec<bool> = refused(&from, points, &all, &cells, &names)?
            .iter()
            .zip(&to)
            .zip(&whole)
            .map(|((&bad, &g), &whole)| bad && whole && wrong[g as usize])
            .collect();
        if !star(
            &from, points, &mut all, &mut cells, &mut whole, &names, &chosen,
        )? {
            break;
        }
    }
    let (refused, (all, parent, covers, failed)) = best.ok_or("the solid cells were not merged")?;
    // (the boundary faces keep their order)
    let mut faces = Vec::with_capacity(all.len());
    let mut taken = taken.into_iter();
    for f in all {
        if f.boundary() == Some(under.boundary) {
            let i = taken.next().ok_or("a wall piece too many")?;
            behind[i as usize] = Some(f.a);
        } else {
            faces.push(f);
        }
    }
    let members = parent
        .iter()
        .zip(covers)
        .map(|(&p, v)| {
            let mut m = vec![p];
            m.extend(v.into_iter().filter(|&c| c != p));
            m
        })
        .collect();
    Ok(Mended {
        faces,
        behind,
        members,
        failed,
        refused,
    })
}

/// Whether the ring has no area.
fn is_line(points: &[P3], ring: &[u32]) -> bool {
    if ring.len() < 3 {
        return true;
    }
    let x = |i: usize| points[ring[i % ring.len()] as usize];
    let longest = (0..ring.len())
        .map(|i| norm(sub(x(i + 1), x(i))))
        .fold(0.0, f64::max);
    norm(polygon_area_centroid(points, ring).0) <= LINE * longest * longest
}

/// Moves the points of the solid cells: those on the outer surface go to
/// their feet (`moved`, point and way), and the others follow by a smooth displacement (a
/// Laplace equation on the edges of the mesh, whose short ones are the
/// stiffer), so that the solid part of the background fills the body
/// again and the layers have their room. Points on the boundaries of
/// the mesh stay on them.
pub(super) fn sink(m: &Mesh, under: &Under<'_>, moved: &[(u32, P3)], points: &mut [P3]) {
    let n = m.points.len();
    let mut d = vec![[0.0f64; 3]; n];
    // 0: not of the solid, 1: free, 2: on the outer surface
    let mut kind = vec![0u8; n];
    let mut planes: HashMap<u32, Vec<P3>> = HashMap::new();
    let mut edges: Vec<(u32, u32)> = Vec::new();
    for f in 0..m.n_faces() {
        if !under.solid[m.owner[f] as usize] {
            continue;
        }
        let r = m.face(f);
        for i in 0..r.len() {
            kind[r[i] as usize] = 1;
            edges.push(edge(r[i], r[(i + 1) % r.len()]));
        }
        if f >= m.n_interior_faces() && m.boundary_of(f) != Some(under.boundary) {
            let (s, _) = polygon_area_centroid(&m.points, r);
            let Some(s) = unit(s) else { continue };
            for &p in r {
                let v = planes.entry(p).or_default();
                // (orthonormal, a plane once)
                let t = within(s, v);
                if norm(t) > 1e-3
                    && let Some(t) = unit(t)
                {
                    v.push(t);
                }
            }
        }
    }
    for &(i, by) in moved {
        kind[i as usize] = 2;
        d[i as usize] = by;
    }
    edges.sort_unstable();
    edges.dedup();
    // the free points and their neighbours
    let free: Vec<u32> = (0..n as u32).filter(|&i| kind[i as usize] == 1).collect();
    let mut row = vec![u32::MAX; n];
    for (k, &i) in free.iter().enumerate() {
        row[i as usize] = k as u32;
    }
    let mut to: Vec<Vec<(u32, f64)>> = vec![Vec::new(); free.len()];
    let mut b = vec![[0.0f64; 3]; free.len()];
    let mut diag = vec![0.0f64; free.len()];
    for &(p, q) in &edges {
        let l = norm(sub(m.points[p as usize], m.points[q as usize]));
        let w = 1.0 / (l * l).max(f64::MIN_POSITIVE);
        for (p, q) in [(p, q), (q, p)] {
            let i = row[p as usize];
            if i == u32::MAX {
                continue;
            }
            let i = i as usize;
            diag[i] += w;
            match row[q as usize] {
                u32::MAX => b[i] = add(b[i], scale(d[q as usize], w)),
                j => to[i].push((j, w)),
            }
        }
    }
    let bound: Vec<&[P3]> = free
        .iter()
        .map(|i| planes.get(i).map_or(&[][..], |v| v.as_slice()))
        .collect();
    let x = smooth(&to, &diag, &b, &bound);
    for (k, &i) in free.iter().enumerate() {
        points[i as usize] = add(points[i as usize], x[k]);
    }
}

fn edge(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// Solves the Laplace equation of [`sink`] by conjugate gradients
/// within the planes `bound` of every point. The sums run in the order of
/// the points, so the result does not depend on the number of threads.
fn smooth(to: &[Vec<(u32, f64)>], diag: &[f64], b: &[P3], bound: &[&[P3]]) -> Vec<P3> {
    let n = b.len();
    let sum = |a: &[P3], c: &[P3]| a.iter().zip(c).map(|(&a, &c)| dot(a, c)).sum::<f64>();
    let mut x = vec![[0.0f64; 3]; n];
    let mut r: Vec<P3> = b.iter().zip(bound).map(|(&b, p)| within(b, p)).collect();
    let over = |r: &[P3]| -> Vec<P3> {
        r.iter()
            .zip(diag)
            .map(|(&r, &d)| scale(r, 1.0 / d.max(f64::MIN_POSITIVE)))
            .collect()
    };
    let mut z = over(&r);
    let mut p = z.clone();
    let mut rz = sum(&r, &z);
    let end = 1e-10 * rz;
    for _ in 0..2000 {
        if rz.is_nan() || rz <= end {
            break;
        }
        let q: Vec<P3> = (0..n)
            .into_par_iter()
            .map(|i| {
                let s = to[i].iter().fold(scale(p[i], diag[i]), |s, &(j, w)| {
                    sub(s, scale(p[j as usize], w))
                });
                within(s, bound[i])
            })
            .collect();
        let pq = sum(&p, &q);
        if pq.is_nan() || pq <= 0.0 {
            break;
        }
        let a = rz / pq;
        for i in 0..n {
            x[i] = add(x[i], scale(p[i], a));
            r[i] = sub(r[i], scale(q[i], a));
        }
        z = over(&r);
        let new = sum(&r, &z);
        let beta = new / rz;
        rz = new;
        for i in 0..n {
            p[i] = add(z[i], scale(p[i], beta));
        }
    }
    x
}
