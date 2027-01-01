//! Solid cells that the way to the wall turned inside out are unfolded.
//!
//! The points of the outer surface go to their feet, and a smooth
//! displacement takes the points inside along ([`super::solid::sink`]). That
//! presses the cells together without turning them round as long as the wall
//! is about flat. At an inner edge (between a fin and its base) the way to
//! the wall is longer than the cells there are wide, and some of them fold.
//!
//! Such cells and a few rings of cells about them are then moved as in
//! Garanzha, Kaporin, Kudryavtseva, Protais, Ray and Sokolov (*Foldover-free
//! maps in 50 lines of code*, ACM Trans. Graph. 40(4), 2021): the points take
//! the places of the least energy of the map from the cells as they were,
//! an energy that grows without bound as a cell loses its volume. The energy
//! and its minimiser are those of the crate `block-smoother`. A polyhedron
//! is taken as the tetrahedra between a point inside it, the middles of its
//! faces and their edges; the point inside is an unknown of its own, so a
//! cell that wraps round the edge (cut in two afterwards) is in order as
//! long as all its faces can be seen from one place.

use super::columns::{unit, within};
use crate::geometry::{add, cross, dot, norm, scale, sub};
use block_smoother::energy::corner3;
use block_smoother::lbfgs::{Limits, Objective, minimise};
use rayon::prelude::*;
use std::collections::HashMap;

type P3 = [f64; 3];

/// A tetrahedron is folded when its volume over that it had, both against
/// the mean of the cells about it, is below this.
const FOLDED: f64 = 0.02;

/// Rings of cells that move with the folded ones.
const RINGS: usize = 3;

/// A tetrahedron flatter than this (six times its volume over the product of
/// its three edges from the point inside; 0.67 for the part of a cube) is no
/// measure for a good shape: the part of a cube takes its place.
const THIN: f64 = 0.1;

/// The steps are few: where a cell cannot be put in order (its corners are
/// all on the wall) more do not help, and the others are in order by then.
const LIMITS: Limits = Limits {
    max_iterations: 200,
    inner_iterations: 10,
    tolerance: 1e-3,
    unfold: None,
};

/// A face of the solid cells: the places its corners had, the points they
/// are now, the cells (`b` below 0: none), turned out of `a`.
pub(super) struct Turned {
    pub was: Vec<P3>,
    pub now: Vec<u32>,
    pub a: u32,
    pub b: i64,
}

/// A part of a cell: the edge `i`, `i + 1` of a face with the middle of the
/// face and the point inside the cell.
struct Part {
    face: u32,
    edge: u32,
    cell: u32,
    /// The inverse of the edges it had, from the point inside to the ends of
    /// the edge and to the middle of the face: `inverse[i][j]`.
    inverse: [P3; 3],
}

/// The unknowns: the points that may move and the points inside the cells.
struct Problem<'a> {
    faces: &'a [Turned],
    parts: Vec<Part>,
    /// All places now: the points, then one inside every cell.
    x: Vec<P3>,
    /// The unknown of a place.
    row: Vec<u32>,
    /// The places of the unknowns, and the planes they stay in.
    free: Vec<u32>,
    planes: Vec<Vec<P3>>,
    n_points: usize,
}

impl Problem<'_> {
    fn at(&self, i: usize, u: &[f64]) -> P3 {
        match self.row[i] {
            u32::MAX => self.x[i],
            k => {
                let k = 3 * k as usize;
                add(self.x[i], [u[k], u[k + 1], u[k + 2]])
            }
        }
    }

    /// The columns of the map of a part.
    fn map(&self, p: &Part, u: &[f64]) -> [P3; 3] {
        let r = &self.faces[p.face as usize].now;
        let n = r.len();
        let mid = scale(
            r.iter()
                .fold([0.0; 3], |s, &i| add(s, self.at(i as usize, u))),
            1.0 / n as f64,
        );
        let i = p.edge as usize;
        let (a, b) = (r[i] as usize, r[(i + 1) % n] as usize);
        let c = self.at(self.n_points + p.cell as usize, u);
        let e = [sub(self.at(a, u), c), sub(self.at(b, u), c), sub(mid, c)];
        std::array::from_fn(|j| (0..3).fold([0.0; 3], |s, i| add(s, scale(e[i], p.inverse[i][j]))))
    }

    fn det(&self, p: &Part, u: &[f64]) -> f64 {
        let j = self.map(p, u);
        dot(j[0], cross(j[1], j[2]))
    }
}

impl Objective for Problem<'_> {
    fn evaluate(&self, u: &[f64], eps: f64) -> (f64, Vec<f64>, f64) {
        let part: Vec<(f64, [P3; 3], f64)> = self
            .parts
            .par_iter()
            .map(|p| {
                let (e, g, d) = corner3(self.map(p, u), [1.0; 3], 1.0, eps);
                let by = std::array::from_fn(|i| {
                    (0..3).fold([0.0; 3], |s, k| add(s, scale(g[k], p.inverse[i][k])))
                });
                (e, by, d)
            })
            .collect();
        let mut grad = vec![0.0; 3 * self.free.len()];
        let mut put = |i: usize, g: P3| {
            if self.row[i] != u32::MAX {
                let k = 3 * self.row[i] as usize;
                for (a, b) in grad[k..k + 3].iter_mut().zip(g) {
                    *a += b;
                }
            }
        };
        let (mut energy, mut least) = (0.0, f64::INFINITY);
        for (p, (e, by, d)) in self.parts.iter().zip(&part) {
            energy += e;
            least = least.min(*d);
            let r = &self.faces[p.face as usize].now;
            let n = r.len();
            let i = p.edge as usize;
            put(r[i] as usize, by[0]);
            put(r[(i + 1) % n] as usize, by[1]);
            let share = scale(by[2], 1.0 / n as f64);
            for &v in r {
                put(v as usize, share);
            }
            put(
                self.n_points + p.cell as usize,
                scale(add(add(by[0], by[1]), by[2]), -1.0),
            );
        }
        for (k, planes) in self.planes.iter().enumerate() {
            if !planes.is_empty() {
                let g = within([grad[3 * k], grad[3 * k + 1], grad[3 * k + 2]], planes);
                grad[3 * k..3 * k + 3].copy_from_slice(&g);
            }
        }
        (energy, grad, least)
    }

    fn rebase(&mut self, u: &[f64]) -> Vec<f64> {
        for (k, &i) in self.free.iter().enumerate() {
            let i = i as usize;
            self.x[i] = add(self.x[i], [u[3 * k], u[3 * k + 1], u[3 * k + 2]]);
        }
        vec![0.0; u.len()]
    }
}

/// The inverse of the matrix with the columns `e`: `out[i][j]`.
fn inverse(e: [P3; 3]) -> Option<[P3; 3]> {
    let c = [cross(e[1], e[2]), cross(e[2], e[0]), cross(e[0], e[1])];
    let d = dot(e[0], c[0]);
    (d != 0.0 && d.is_finite()).then(|| c.map(|v| scale(v, 1.0 / d)))
}

/// Moves the points of `faces` about folded cells until none is folded, or
/// as few as it gets. `fixed` tells the points that stay where they are; the
/// others on the boundary of the mesh stay in it. Returns the number of
/// folded parts before and after.
pub(super) fn unfold(
    faces: &[Turned],
    n_cells: usize,
    fixed: &(dyn Fn(u32) -> bool + Sync),
    points: &mut [P3],
) -> (usize, usize) {
    let mean = |v: &mut dyn Iterator<Item = P3>| {
        let (s, n) = v.fold(([0.0; 3], 0usize), |(s, n), x| (add(s, x), n + 1));
        scale(s, 1.0 / (n.max(1)) as f64)
    };
    // the point inside every cell, then and now
    let mut was = vec![([0.0f64; 3], 0.0f64); n_cells];
    let mut now = vec![[0.0f64; 3]; n_cells];
    let sides = |f: &Turned| {
        [
            Some((f.a, true)),
            u32::try_from(f.b).ok().map(|b| (b, false)),
        ]
        .into_iter()
        .flatten()
    };
    for f in faces {
        for (c, _) in sides(f) {
            let c = c as usize;
            for (x, &i) in f.was.iter().zip(&f.now) {
                was[c].0 = add(was[c].0, *x);
                was[c].1 += 1.0;
                now[c] = add(now[c], points[i as usize]);
            }
        }
    }
    for (w, n) in was.iter_mut().zip(&mut now) {
        let k = 1.0 / w.1.max(1.0);
        w.0 = scale(w.0, k);
        *n = scale(*n, k);
    }
    // the parts with their volumes
    struct Piece {
        face: u32,
        edge: u32,
        cell: u32,
        out: bool,
        was: [P3; 3],
        volume: f64,
        now: f64,
    }
    let pieces: Vec<Piece> = faces
        .par_iter()
        .enumerate()
        .flat_map_iter(|(k, f)| {
            let n = f.now.len();
            let x = |i: usize| points[f.now[i] as usize];
            let mid = mean(&mut (0..n).map(x));
            let mid0 = mean(&mut f.was.iter().copied());
            let mut v = Vec::with_capacity(2 * n);
            for i in 0..n {
                let j = (i + 1) % n;
                if f.now[i] == f.now[j] {
                    continue;
                }
                // (a part of a face that the wall pressed to a line)
                let (a, b) = (sub(x(i), mid), sub(x(j), mid));
                if norm(cross(a, b)) <= 1e-6 * norm(sub(a, b)) * norm(sub(f.was[i], f.was[j]))
                    && f.now.iter().all(|&p| fixed(p))
                {
                    continue;
                }
                for (c, out) in sides(f) {
                    let (p, q) = (was[c as usize].0, now[c as usize]);
                    let e0 = [sub(f.was[i], p), sub(f.was[j], p), sub(mid0, p)];
                    let e = [sub(x(i), q), sub(x(j), q), sub(mid, q)];
                    let sign = if out { 1.0 } else { -1.0 };
                    v.push(Piece {
                        face: k as u32,
                        edge: i as u32,
                        cell: c,
                        out,
                        was: e0,
                        volume: sign * dot(e0[0], cross(e0[1], e0[2])) / 6.0,
                        now: sign * dot(e[0], cross(e[1], e[2])) / 6.0,
                    });
                }
            }
            v
        })
        .collect();
    let mut volume = vec![(0.0f64, 0.0f64); n_cells];
    for p in &pieces {
        let v = &mut volume[p.cell as usize];
        v.0 += p.volume;
        v.1 += p.now;
    }
    // the width of a cell: that of a cube with its surface
    let mut width = vec![0.0f64; n_cells];
    for f in faces {
        let n = f.was.len();
        let mid = mean(&mut f.was.iter().copied());
        let s = (0..n).fold([0.0; 3], |s, i| {
            add(s, cross(sub(f.was[i], mid), sub(f.was[(i + 1) % n], mid)))
        });
        for (c, _) in sides(f) {
            width[c as usize] += 0.5 * norm(s) / 6.0;
        }
    }
    for w in &mut width {
        *w = w.sqrt();
    }
    // the edges of a part: as it was, or that of a cube as wide as the cell
    let edges = |p: &Piece| -> [P3; 3] {
        let l = p.was.iter().map(|&e| norm(e)).product::<f64>();
        if 6.0 * p.volume > THIN * l {
            return p.was;
        }
        let h = 0.5 * width[p.cell as usize];
        [[h, -h, h], [h, h, h], [0.0, 0.0, h]].map(|e| scale(e, if p.out { 1.0 } else { -1.0 }))
    };
    let size = |e: &[P3; 3]| dot(e[0], cross(e[1], e[2])).abs() / 6.0;
    let folded = |p: &Piece| p.now < FOLDED * size(&edges(p));
    let bad: Vec<u32> = pieces
        .iter()
        .filter(|p| folded(p))
        .map(|p| p.cell)
        .collect();
    if bad.is_empty() {
        return (0, 0);
    }
    // the cells about them
    let mut cells: HashMap<u32, Vec<u32>> = HashMap::new();
    for f in faces {
        for &i in &f.now {
            let v = cells.entry(i).or_default();
            for (c, _) in sides(f) {
                if !v.contains(&c) {
                    v.push(c);
                }
            }
        }
    }
    let mut of: Vec<Vec<u32>> = vec![Vec::new(); n_cells];
    for (&i, v) in &cells {
        for &c in v {
            of[c as usize].push(i);
        }
    }
    let mut taken = vec![false; n_cells];
    let mut ring = bad.clone();
    ring.sort_unstable();
    ring.dedup();
    for &c in &ring {
        taken[c as usize] = true;
    }
    for _ in 0..RINGS {
        let mut next = Vec::new();
        for i in ring.iter().flat_map(|&c| &of[c as usize]) {
            for &c in &cells[i] {
                if !std::mem::replace(&mut taken[c as usize], true) {
                    next.push(c);
                }
            }
        }
        ring = next;
    }
    // the planes of the points on the boundary of the mesh
    let mut planes: HashMap<u32, Vec<P3>> = HashMap::new();
    for f in faces.iter().filter(|f| f.b < 0 && taken[f.a as usize]) {
        if f.now.iter().all(|&i| fixed(i)) {
            continue;
        }
        let mid = mean(&mut f.was.iter().copied());
        let n = f.was.len();
        let s = (0..n).fold([0.0; 3], |s, i| {
            add(s, cross(sub(f.was[i], mid), sub(f.was[(i + 1) % n], mid)))
        });
        let Some(s) = unit(s) else { continue };
        for &i in &f.now {
            let v = planes.entry(i).or_default();
            let t = within(s, v);
            if norm(t) > 1e-3
                && let Some(t) = unit(t)
            {
                v.push(t);
            }
        }
    }
    let n_points = points.len();
    let mut x = points.to_vec();
    x.extend(&now);
    let mut free: Vec<u32> = cells
        .iter()
        .filter(|(i, v)| !fixed(**i) && v.iter().all(|&c| taken[c as usize]))
        .map(|(&i, _)| i)
        .collect();
    free.sort_unstable();
    let moving = free.len();
    free.extend(
        (0..n_cells)
            .filter(|&c| taken[c])
            .map(|c| (n_points + c) as u32),
    );
    let mut row = vec![u32::MAX; x.len()];
    for (k, &i) in free.iter().enumerate() {
        row[i as usize] = k as u32;
    }
    // the cells are pressed together as a whole: their size against the mean
    let (v0, v1) = (0..n_cells)
        .filter(|&c| taken[c])
        .fold((0.0, 0.0), |s, c| (s.0 + volume[c].0, s.1 + volume[c].1));
    let shrink = if v0 > 0.0 && v1 > 0.0 {
        (v1 / v0).cbrt()
    } else {
        1.0
    };
    let parts: Vec<Part> = pieces
        .iter()
        .filter(|p| taken[p.cell as usize])
        .filter_map(|p| {
            Some(Part {
                face: p.face,
                edge: p.edge,
                cell: p.cell,
                inverse: inverse(edges(p).map(|e| scale(e, shrink)))?,
            })
        })
        .collect();
    // (the first step of a point goes by the size of the cells about it)
    let width = |c: u32| shrink * width[c as usize];
    let h: Vec<f64> = free
        .iter()
        .map(|&i| {
            let i = i as usize;
            if i < n_points {
                cells[&(i as u32)]
                    .iter()
                    .map(|&c| width(c))
                    .fold(f64::INFINITY, f64::min)
            } else {
                width((i - n_points) as u32)
            }
        })
        .collect();
    let weight: Vec<f64> = h.iter().flat_map(|h| [h * h; 3]).collect();
    let mut problem = Problem {
        faces,
        parts,
        x,
        row,
        planes: free
            .iter()
            .map(|i| planes.get(i).cloned().unwrap_or_default())
            .collect(),
        free,
        n_points,
    };
    let count =
        |p: &Problem<'_>, u: &[f64]| p.parts.par_iter().filter(|t| p.det(t, u) < FOLDED).count();
    let dofs = weight.len();
    let before = count(&problem, &vec![0.0; dofs]);
    let least = h.iter().copied().fold(f64::INFINITY, f64::min);
    let end = minimise(&mut problem, dofs, &weight, least, &LIMITS, &mut |_| ());
    let after = count(&problem, &end.u);
    if after < before {
        problem.rebase(&end.u);
        for &i in &problem.free[..moving] {
            points[i as usize] = problem.x[i as usize];
        }
    }
    (before, after)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A block of cubes with some inner points pushed through the cells next
    /// to them is put in order again, and its outside does not move.
    #[test]
    fn folded_cubes_are_unfolded() {
        const N: usize = 6;
        let at = |i: usize, j: usize, k: usize| i + (N + 1) * (j + (N + 1) * k);
        let cell = |i: usize, j: usize, k: usize| i + N * (j + N * k);
        let mut cube = Vec::new();
        for k in 0..=N {
            for j in 0..=N {
                for i in 0..=N {
                    cube.push([i as f64, j as f64, k as f64]);
                }
            }
        }
        let mut faces = Vec::new();
        for axis in 0..3 {
            let turn =
                |v: [usize; 3]| -> [usize; 3] { std::array::from_fn(|d| v[(d + 3 - axis) % 3]) };
            for i in 0..=N {
                for j in 0..N {
                    for k in 0..N {
                        // (turned to the higher `i`)
                        let mut now: Vec<u32> = [[0, 0], [1, 0], [1, 1], [0, 1]]
                            .iter()
                            .map(|c| {
                                let p = turn([i, j + c[0], k + c[1]]);
                                at(p[0], p[1], p[2]) as u32
                            })
                            .collect();
                        let of = |i: usize| {
                            let p = turn([i, j, k]);
                            cell(p[0], p[1], p[2])
                        };
                        let (a, b) = match i {
                            0 => {
                                now.reverse();
                                (of(0), -1)
                            }
                            N => (of(N - 1), -1),
                            _ => (of(i - 1), of(i) as i64),
                        };
                        faces.push(Turned {
                            was: now.iter().map(|&p| cube[p as usize]).collect(),
                            now,
                            a: a as u32,
                            b,
                        });
                    }
                }
            }
        }
        let fixed = |p: u32| cube[p as usize].iter().any(|&x| x == 0.0 || x == N as f64);
        let mut points = cube.clone();
        assert_eq!(unfold(&faces, N * N * N, &fixed, &mut points), (0, 0));
        assert_eq!(points, cube);
        points[at(3, 3, 3)] = [4.6, 3.3, 2.9];
        points[at(2, 3, 3)] = [2.2, 1.7, 3.4];
        points[at(3, 2, 4)] = [3.1, 2.2, 2.6];
        let (before, after) = unfold(&faces, N * N * N, &fixed, &mut points);
        assert!(before > 10, "{before}");
        assert_eq!(after, 0);
        for (i, (x, y)) in points.iter().zip(&cube).enumerate() {
            assert!(!fixed(i as u32) || x == y, "{i}: {x:?}");
        }
    }
}
