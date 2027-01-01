//! Tangled cells: a cell whose shell passes through itself.
//!
//! A finite-volume solver takes a face as the fan of triangles from its
//! node average over its edges. The fan of a face that is bent and not
//! convex leaves the face, and in a thin layer cell it cuts through the
//! faces beside it. Such a face is taken apart here into convex flat pieces
//! with the same outline, for both of its cells: no point moves and no cell
//! changes its neighbours, and two cells may share several faces.

use crate::geometry::{Geometry, add, cross, dot, norm, scale, sub};
use crate::{Mesh, MeshBuilder};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashSet};

type P3 = [f64; 3];

/// Contact below this many times the machine epsilon times the largest
/// coordinate of a cell is no crossing: the rounding of computed points.
const ROUNDING: f64 = 128.0 * f64::EPSILON;
/// Passes over the tangled cells.
const PASSES: usize = 4;
/// Pieces are joined again when the face lies off one plane by less than
/// this part of the height of the thinner of its two cells.
const FLAT: f64 = 0.02;
/// Largest number of corners of a face that is taken apart.
const MOST: usize = 64;
/// A wall piece lies ahead of the centre of its cell by more than this part
/// of its distance.
const AHEAD: f64 = 1e-3;

/// The shell of a cell as triangles.
#[derive(Default)]
struct Shell {
    ids: Vec<[usize; 3]>,
    at: Vec<[P3; 3]>,
    /// The face a triangle belongs to (its place in the cell).
    face: Vec<usize>,
    boxes: Vec<[P3; 2]>,
    slack: f64,
}

impl Shell {
    fn push(&mut self, face: usize, ids: [usize; 3], at: [P3; 3]) {
        let low = std::array::from_fn(|k| at.iter().fold(f64::INFINITY, |a, p| a.min(p[k])));
        let high = std::array::from_fn(|k| at.iter().fold(f64::NEG_INFINITY, |a, p| a.max(p[k])));
        self.ids.push(ids);
        self.at.push(at);
        self.face.push(face);
        self.boxes.push([low, high]);
    }

    /// Adds the fan of a ring that is turned out of the cell (`back`: into
    /// it).
    fn fan(&mut self, points: &[P3], face: usize, ring: &[u32], back: bool) {
        let k = ring.len();
        let p = |i: usize| points[ring[i % k] as usize];
        for i in 0..k {
            for x in p(i) {
                self.slack = self.slack.max(ROUNDING * x.abs());
            }
        }
        let id = |i: usize| ring[i % k] as usize;
        let turn = |a: usize, b: usize| if back { (b, a) } else { (a, b) };
        if k == 3 {
            let (a, b) = turn(1, 2);
            self.push(face, [id(0), id(a), id(b)], [p(0), p(a), p(b)]);
            return;
        }
        let mid = middle((0..k).map(p));
        let centre = points.len() + self.ids.len();
        for i in 0..k {
            let (a, b) = turn(i, i + 1);
            self.push(face, [centre, id(a), id(b)], [mid, p(a), p(b)]);
        }
    }

    /// Whether every triangle is seen from the front from `centre`.
    fn star_shaped(&self, centre: P3) -> bool {
        self.at.iter().all(|t| {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            dot(n, sub(t[0], centre)) > self.slack * norm(n)
        })
    }

    fn cross(&self, i: usize, j: usize) -> bool {
        let (a, b) = (&self.ids[i], &self.ids[j]);
        let shared = a.iter().filter(|v| b.contains(v)).count();
        let ([la, ha], [lb, hb]) = (&self.boxes[i], &self.boxes[j]);
        if shared >= 2 || (0..3).any(|k| la[k] > hb[k] || lb[k] > ha[k]) {
            return false;
        }
        let (s, t) = (&self.at[i], &self.at[j]);
        // (a side that ends in a shared corner only touches)
        let side = |s: &[P3; 3], v: &[usize; 3], t: &[P3; 3], w: &[usize; 3]| {
            (0..3).any(|k| {
                let l = (k + 1) % 3;
                !w.contains(&v[k]) && !w.contains(&v[l]) && pierces(s[k], s[l], t, self.slack)
            })
        };
        side(s, a, t, b) || side(t, b, s, a)
    }

    /// The number of pairs of triangles that pass through each other, one of
    /// them at least in a face of `faces`.
    fn crossings_of(&self, faces: &[usize]) -> usize {
        let n = self.ids.len();
        let own: Vec<bool> = self.face.iter().map(|f| faces.contains(f)).collect();
        (0..n)
            .filter(|&i| own[i])
            .map(|i| {
                (0..n)
                    .filter(|&j| (j > i || !own[j]) && self.cross(i, j))
                    .count()
            })
            .sum()
    }

    /// The faces of every pair of triangles that pass through each other.
    fn crossings(&self) -> Vec<[usize; 2]> {
        let n = self.ids.len();
        (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .filter(|&(i, j)| self.cross(i, j))
            .map(|(i, j)| [self.face[i], self.face[j]])
            .collect()
    }
}

fn middle(p: impl ExactSizeIterator<Item = P3>) -> P3 {
    let w = 1.0 / p.len() as f64;
    scale(p.fold([0.0; 3], add), w)
}

/// Whether the segment passes through the inside of the triangle, its ends
/// on the two sides, by more than `slack`.
fn pierces(p: P3, q: P3, t: &[P3; 3], slack: f64) -> bool {
    let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
    let least = slack * norm(n);
    let (a, b) = (dot(n, sub(p, t[0])), dot(n, sub(q, t[0])));
    if a.abs() <= least || b.abs() <= least || (a > 0.0) == (b > 0.0) {
        return false;
    }
    let mut way = 0;
    for k in 0..3 {
        let across = cross(sub(q, p), sub(t[(k + 1) % 3], t[k]));
        let gap = dot(across, sub(t[k], p));
        let s = if gap.abs() <= slack * norm(across) {
            return false;
        } else if gap > 0.0 {
            1
        } else {
            -1
        };
        if way != 0 && s != way {
            return false;
        }
        way = s;
    }
    true
}

/// The pieces of the faces that are taken apart.
type Parts = BTreeMap<usize, Vec<Vec<u32>>>;

/// Loads the cell with the pieces of its faces.
fn load(shell: &mut Shell, m: &Mesh, c: usize, parts: &Parts, more: &Parts) {
    shell.ids.clear();
    shell.at.clear();
    shell.face.clear();
    shell.boxes.clear();
    shell.slack = 0.0;
    for (f, back) in m.cell_face_iter(c) {
        match more.get(&f).or_else(|| parts.get(&f)) {
            None => shell.fan(&m.points, f, m.face(f), back),
            Some(v) => v.iter().for_each(|r| shell.fan(&m.points, f, r, back)),
        }
    }
}

/// What a ring is cut into triangles for: the shortest cuts, the smallest
/// area (the least bend) or the roundest triangles.
#[derive(Clone, Copy)]
enum Aim {
    Short,
    Flat,
    Round,
}

/// The ring of a face in convex pieces, `height` the height of its thinner
/// cell, no cut along one of the edges `taken`. Nothing if it cannot be
/// taken apart.
fn pieces(
    points: &[P3],
    ring: &[u32],
    height: f64,
    aim: Aim,
    taken: &HashSet<(u32, u32)>,
) -> Option<Vec<Vec<u32>>> {
    let k = ring.len();
    if !(4..=MOST).contains(&k) {
        return None;
    }
    let p: Vec<P3> = ring.iter().map(|&i| points[i as usize]).collect();
    let whole = area(&p);
    let size = norm(whole);
    let n = scale(whole, 1.0 / size);
    if !n.iter().all(|x| x.is_finite()) {
        return None;
    }
    let cost = |i: usize, j: usize, l: usize| {
        let s = scale(cross(sub(p[j], p[i]), sub(p[l], p[i])), 0.5);
        let sides = [sub(p[j], p[i]), sub(p[l], p[j]), sub(p[i], p[l])].map(norm);
        let ahead = dot(s, n) / size;
        // (turned over or without area: only if nothing else is left)
        let wrong = if ahead <= 1e-9 {
            1e3 - 1e3 * ahead
        } else {
            0.0
        };
        wrong
            + match aim {
                Aim::Short => sides.iter().sum::<f64>() / size.sqrt(),
                Aim::Flat => norm(s) / size,
                Aim::Round => {
                    let long = sides.iter().fold(0.0, |a: f64, &b| a.max(b));
                    1e-2 * long * long / norm(s).max(1e-9 * size)
                }
            }
    };
    // the best cut of every part of the ring, from the small to the large
    let mut best = vec![(0.0, 0usize); k * k];
    for len in 2..k {
        for i in 0..k - len {
            let l = i + len;
            if len < k - 1 && taken.contains(&edge(ring[i], ring[l])) {
                best[i * k + l] = (1e3, i + 1);
                continue;
            }
            let mut b = (f64::INFINITY, 0);
            for j in i + 1..l {
                let v = best[i * k + j].0 + best[j * k + l].0 + cost(i, j, l);
                if v < b.0 {
                    b = (v, j);
                }
            }
            best[i * k + l] = b;
        }
    }
    if best[k - 1].0.is_nan() || best[k - 1].0 >= 1e3 {
        return None;
    }
    let mut parts: Vec<Vec<usize>> = Vec::new();
    let mut cuts: Vec<(usize, usize)> = Vec::new();
    let mut todo = vec![(0, k - 1)];
    while let Some((i, l)) = todo.pop() {
        if l < i + 2 {
            continue;
        }
        let j = best[i * k + l].1;
        parts.push(vec![i, j, l]);
        for (a, b) in [(i, j), (j, l)] {
            if b > a + 1 {
                cuts.push((a, b));
                todo.push((a, b));
            }
        }
    }
    // take the cuts away again, the longest first, where a flat convex
    // piece stays
    let length = |&(a, b): &(usize, usize)| norm(sub(p[a], p[b]));
    cuts.sort_by(|a, b| length(b).total_cmp(&length(a)).then(a.cmp(b)));
    for (a, b) in cuts {
        let find = |u: usize, v: usize| {
            (parts.iter())
                .position(|r| (0..r.len()).any(|i| r[i] == u && r[(i + 1) % r.len()] == v))
        };
        let (Some(i), Some(j)) = (find(a, b), find(b, a)) else {
            continue;
        };
        // both rings from the one end of the cut to the other
        let from = |r: &[usize], s: usize| {
            let at = r.iter().position(|&x| x == s).unwrap_or(0);
            [&r[at..], &r[..at]].concat()
        };
        let mut joined = from(&parts[i], b);
        let other = from(&parts[j], a);
        joined.extend_from_slice(&other[1..other.len() - 1]);
        if convex(
            &joined.iter().map(|&i| p[i]).collect::<Vec<_>>(),
            FLAT * height,
        ) {
            parts[i.min(j)] = joined;
            parts.remove(i.max(j));
        }
    }
    (parts.len() > 1).then(|| {
        (parts.iter())
            .map(|r| r.iter().map(|&i| ring[i]).collect())
            .collect()
    })
}

fn edge(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// Area vector of a ring.
fn area(p: &[P3]) -> P3 {
    let k = p.len();
    let s = (0..k).fold([0.0; 3], |s, i| {
        add(s, cross(sub(p[i], p[0]), sub(p[(i + 1) % k], p[0])))
    });
    scale(s, 0.5)
}

/// Whether the ring turns one way only and lies in a plane up to `off`.
fn convex(p: &[P3], off: f64) -> bool {
    let k = p.len();
    let whole = area(p);
    let n = scale(whole, 1.0 / norm(whole));
    let mid = middle(p.iter().copied());
    (0..k).all(|i| {
        let (a, b, c) = (p[i], p[(i + 1) % k], p[(i + 2) % k]);
        let (u, v) = (sub(b, a), sub(c, b));
        dot(cross(u, v), n) >= -1e-6 * norm(u) * norm(v) && dot(sub(a, mid), n).abs() <= off
    })
}

/// Whether the faces of a cell run along an edge twice in one direction: a
/// cut through a face lies on an edge or a cut of another one.
fn pinched(m: &Mesh, c: usize, parts: &Parts, more: &Parts) -> bool {
    let mut edges: Vec<(u32, u32)> = Vec::new();
    let mut add = |r: &[u32], back: bool| {
        for i in 0..r.len() {
            let (u, v) = (r[i], r[(i + 1) % r.len()]);
            edges.push(if back { (v, u) } else { (u, v) });
        }
    };
    for (f, back) in m.cell_face_iter(c) {
        match more.get(&f).or_else(|| parts.get(&f)) {
            None => add(m.face(f), back),
            Some(v) => v.iter().for_each(|r| add(r, back)),
        }
    }
    edges.sort_unstable();
    edges.windows(2).any(|w| w[0] == w[1])
}

/// The state of some cells with the faces `set` in other pieces: how many
/// are pinched or tangled, and how often. With each cell stand the crossings
/// of its other faces.
fn score(
    shell: &mut Shell,
    m: &Mesh,
    cells: &[(usize, usize)],
    set: &[usize],
    parts: &Parts,
    more: &Parts,
) -> (usize, usize) {
    cells.iter().fold((0, 0), |(a, b), &(c, rest)| {
        load(shell, m, c, parts, more);
        let n = rest + shell.crossings_of(set);
        let worst = if pinched(m, c, parts, more) { 1000 } else { 0 };
        (a + worst + usize::from(n > 0), b + n)
    })
}

/// The tangled cells, ascending.
pub(crate) fn tangled(m: &Mesh, geo: &Geometry) -> Vec<usize> {
    let none = Parts::new();
    (0..m.n_cells)
        .into_par_iter()
        .map_init(Shell::default, |shell, c| {
            load(shell, m, c, &none, &none);
            (!shell.star_shaped(geo.cell_centroid[c]) && !shell.crossings().is_empty()).then_some(c)
        })
        .flatten_iter()
        .collect()
}

/// What [`untangle`] makes.
pub(crate) struct Untangled {
    /// The new mesh, if there is one.
    pub mesh: Option<Mesh>,
    /// The cells that stay tangled.
    pub left: Vec<usize>,
}

/// Takes the faces apart that make the cells `bad` tangled, but for those in
/// `whole`.
pub(crate) fn untangle(
    m: &Mesh,
    geo: &Geometry,
    bad: &[usize],
    whole: &HashSet<usize>,
) -> Result<Untangled, String> {
    let ni = m.n_interior_faces();
    let none = Parts::new();
    let mut parts = Parts::new();
    let mut shell = Shell::default();
    let sides = |f: usize| {
        let n = m.neighbour.get(f).filter(|_| f < ni);
        [Some(m.owner[f]), n.copied()]
            .into_iter()
            .flatten()
            .map(|c| c as usize)
    };
    // the height of a face's thinner cell
    let height = |f: usize| {
        let a = norm(geo.face_area[f]);
        sides(f).fold(f64::INFINITY, |h, c| h.min(geo.cell_volume[c] / a))
    };
    // the pieces of a wall lie ahead of the centre of their cell
    let ahead = |f: usize, v: &[Vec<u32>]| {
        f < ni
            || v.iter().all(|r| {
                let p: Vec<P3> = r.iter().map(|&i| m.points[i as usize]).collect();
                let s = area(&p);
                let d = sub(
                    middle(p.iter().copied()),
                    geo.cell_centroid[m.owner[f] as usize],
                );
                dot(d, s) > AHEAD * norm(d) * norm(s)
            })
    };
    let mut left = bad.to_vec();
    for _ in 0..PASSES {
        let mut changed = false;
        for &c in &left {
            load(&mut shell, m, c, &parts, &none);
            let mut faces: Vec<usize> = shell.crossings().into_iter().flatten().collect();
            faces.sort_unstable();
            faces.dedup();
            faces.retain(|f| !parts.contains_key(f) && !whole.contains(f) && m.face(*f).len() > 3);
            // each face alone, then all of them
            let mut sets: Vec<Vec<usize>> = faces.iter().map(|&f| vec![f]).collect();
            if faces.len() > 1 {
                sets.push(faces);
            }
            // the crossings of these cells as they are
            let mut known: BTreeMap<usize, Vec<[usize; 2]>> = BTreeMap::new();
            let mut best: Option<((usize, usize), Parts)> = None;
            for set in sets {
                let cells: BTreeSet<usize> = set.iter().flat_map(|&f| sides(f)).collect();
                // the edges of these cells, where no cut may lie
                let mut taken: HashSet<(u32, u32)> = HashSet::new();
                for (g, _) in cells.iter().flat_map(|&c| m.cell_face_iter(c)) {
                    let whole = [m.face(g)];
                    let mut add = |r: &[u32]| {
                        taken.extend((0..r.len()).map(|i| edge(r[i], r[(i + 1) % r.len()])));
                    };
                    match parts.get(&g) {
                        None => whole.iter().for_each(|r| add(r)),
                        Some(v) => v.iter().for_each(|r| add(r)),
                    }
                }
                let cells: Vec<(usize, usize)> = (cells.into_iter())
                    .map(|c| {
                        let all = known.entry(c).or_insert_with(|| {
                            load(&mut shell, m, c, &parts, &none);
                            shell.crossings()
                        });
                        let rest = all.iter().filter(|p| !p.iter().any(|f| set.contains(f)));
                        (c, rest.count())
                    })
                    .collect();
                let before = score(&mut shell, m, &cells, &set, &parts, &none);
                for aim in [Aim::Short, Aim::Flat, Aim::Round] {
                    let more: Parts = (set.iter())
                        .filter_map(|&f| {
                            let v = pieces(&m.points, m.face(f), height(f), aim, &taken)?;
                            ahead(f, &v).then_some((f, v))
                        })
                        .collect();
                    if more.is_empty() {
                        continue;
                    }
                    let now = score(&mut shell, m, &cells, &set, &parts, &more);
                    if now >= before {
                        continue;
                    }
                    let gain = (before.0 - now.0, (before.1 + 1000).saturating_sub(now.1));
                    if best.as_ref().is_none_or(|b| gain > b.0) {
                        best = Some((gain, more));
                    }
                }
            }
            if let Some((_, more)) = best {
                parts.extend(more);
                changed = true;
            }
        }
        // (a neighbour of a face that was taken apart may be worse now)
        let mut cells: BTreeSet<usize> = left.iter().copied().collect();
        cells.extend(parts.keys().flat_map(|&f| sides(f)));
        left = (cells.into_iter())
            .filter(|&c| {
                load(&mut shell, m, c, &parts, &none);
                !shell.crossings().is_empty()
            })
            .collect();
        if !changed || left.is_empty() {
            break;
        }
    }
    if parts.is_empty() {
        return Ok(Untangled { mesh: None, left });
    }
    let mut b = MeshBuilder::new(m.points.clone(), m.n_cells);
    b.allow_shared_pairs();
    b.set_zones(m.zones.clone(), m.cell_zone.clone());
    for bd in &m.boundaries {
        b.declare_boundary(&bd.name);
    }
    for f in 0..m.n_faces() {
        let whole = [m.face(f)];
        let rings: Vec<&[u32]> = match parts.get(&f) {
            None => whole.to_vec(),
            Some(v) => v.iter().map(Vec::as_slice).collect(),
        };
        for r in rings {
            if f < ni {
                b.add_interior(r, m.owner[f], m.neighbour[f]);
            } else {
                let k = m.boundary_of(f).ok_or("a face without a boundary")?;
                b.add_boundary(r, m.owner[f], &m.boundaries[k].name);
            }
        }
    }
    Ok(Untangled {
        mesh: Some(b.finish()?),
        left,
    })
}
