//! Swept solids in the boundary recovery of the scaffold (MD-24).
//!
//! The surface of a swept solid ([`crate::assembly_sweep`]) is a sweep:
//! its far end carries the image of every triangle of its start end, and
//! its side faces are strips of quadrilaterals, one per rim edge and row,
//! each cut by a diagonal. The prisms of the solid need that surface as it
//! is, but the recovery of the scaffold splits a surface edge that is not
//! in the tetrahedralization, wherever it lies. Here the edges of a swept
//! solid are tied into classes that are split together, at the same share
//! of their length, so that a sweep stays a sweep:
//!
//! - an edge of the start end, its image on the far end and, for a rim
//!   edge, its copies in every row of the strip above it are one class;
//! - an edge through the rows (between two points of one column) is never
//!   split: a class that holds one cannot be split, and one of the solids
//!   that tie it lets go and is recovered like any surface from then on;
//! - a diagonal of a strip quadrilateral is not split either: the other
//!   diagonal is taken where the tetrahedralization has it, else the
//!   quadrilateral is halved with its rim edge.
//!
//! One solid's strip can lie on another's start end (the wall of a hole
//! in a plate on the tube that passes through it), so the classes are the
//! closure over all solids, kept in a union-find with the direction of
//! every edge against its class.
use super::sorted;
use crate::delaunay::{Delaunay, HashMap, HashSet};
use mesh_core::geometry::Vec3;
use std::collections::BTreeMap;

/// A surface triangle of the recovery: corners, tag or shell index,
/// whether it is a shell triangle.
pub(super) type Entry = ([usize; 3], usize, bool);

/// A swept solid for [`super::build_with_mirrors`], in the vertices given
/// to the builder (and, as its answer, in the points of the scaffold).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mirror {
    /// The triangles of the start end.
    pub start: Vec<[usize; 3]>,
    /// For every vertex of the start end its image on the far end.
    pub far: BTreeMap<usize, usize>,
    /// For every vertex on the rim of the start end its column up the
    /// side faces: itself, one vertex per row, the last its image.
    pub columns: BTreeMap<usize, Vec<usize>>,
    /// The rim edges of the start end, each as its triangle runs along it.
    pub rim: Vec<[usize; 2]>,
    /// The rows of quadrilaterals up the side faces.
    pub layers: usize,
}

pub(super) fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// A swept solid during the recovery, in the vertices of the
/// tetrahedralization.
pub(super) struct Kept {
    /// Why it is no longer kept as a sweep; `None` while it is.
    pub lost: Option<String>,
    /// The triangles of its start end, corners sorted.
    pub start: HashSet<[usize; 3]>,
    pub far: HashMap<usize, usize>,
    pub columns: HashMap<usize, Vec<usize>>,
    pub rim: Vec<[usize; 2]>,
    pub layers: usize,
    /// The splits of its edges so far, and how many it may take: one per
    /// point of its start end. A sweep that needs more is not worth
    /// keeping, and the bound ends the recovery.
    pub spent: usize,
    pub budget: usize,
}

impl Kept {
    /// `mirror` in the vertices `id` gives for the builder's; `surface`
    /// holds every surface triangle, corners sorted.
    pub fn new(mirror: &Mirror, id: &[usize], surface: &HashSet<[usize; 3]>) -> Self {
        let mut kept = Kept {
            lost: None,
            start: HashSet::default(),
            far: HashMap::default(),
            columns: HashMap::default(),
            rim: Vec::new(),
            layers: mirror.layers,
            spent: 0,
            budget: mirror.far.len().max(16),
        };
        let known = |v: &usize| *v < id.len();
        let sound = mirror.layers > 0
            && mirror.start.iter().flatten().all(known)
            && mirror.far.iter().all(|(a, b)| known(a) && known(b))
            && mirror.columns.values().flatten().all(known)
            && mirror.rim.iter().flatten().all(known);
        if !sound {
            kept.lost = Some("its sweep names a point the surface does not have".into());
            return kept;
        }
        kept.start = mirror
            .start
            .iter()
            .map(|t| sorted(t.map(|v| id[v])))
            .collect();
        kept.far = mirror.far.iter().map(|(&a, &b)| (id[a], id[b])).collect();
        kept.columns = (mirror.columns.iter())
            .map(|(&a, column)| (id[a], column.iter().map(|&v| id[v]).collect()))
            .collect();
        kept.rim = mirror.rim.iter().map(|e| e.map(|v| id[v])).collect();
        let columns = kept.columns.iter().all(|(a, column)| {
            column.len() == kept.layers + 1 && column[0] == *a && kept.far.get(a) == column.last()
        });
        let rim = (kept.rim.iter().flatten()).all(|v| kept.columns.contains_key(v));
        let images = (kept.start.iter().flatten()).all(|v| kept.far.contains_key(v));
        if !(columns && rim && images) {
            kept.lost = Some("its sweep has a point without its image or its column".into());
        } else if !kept.start.iter().all(|t| surface.contains(t)) {
            kept.lost = Some("a triangle of its start end is not in the surface".into());
        }
        kept
    }

    pub fn live(&self) -> bool {
        self.lost.is_none()
    }

    /// The image of a triangle of the start end, corners sorted.
    pub fn image(&self, t: [usize; 3]) -> Option<[usize; 3]> {
        let [a, b, c] = t;
        Some(sorted([
            *self.far.get(&a)?,
            *self.far.get(&b)?,
            *self.far.get(&c)?,
        ]))
    }

    /// Take the points `midpoint` gives the split edges into the sweep:
    /// the image of every new point of the start end, the column of every
    /// new point of the rim. Returns the rim edges that were split, each
    /// with its new point. The triangles are split by the caller.
    pub fn split(&mut self, midpoint: &HashMap<(usize, usize), usize>) -> Vec<[usize; 3]> {
        let mut images = Vec::new();
        for t in &self.start {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let Some(&m) = midpoint.get(&key(a, b)) else {
                    continue;
                };
                let image = (self.far.get(&a).zip(self.far.get(&b)))
                    .and_then(|(&fa, &fb)| midpoint.get(&key(fa, fb)));
                match image {
                    Some(&fm) => images.push((m, fm)),
                    None => {
                        self.lost =
                            Some("an edge of its start end was split without its image".into());
                    }
                }
            }
        }
        self.far.extend(images);
        let mut rim = Vec::with_capacity(self.rim.len());
        let mut halved = Vec::new();
        for &[a, b] in &self.rim {
            let Some(&m) = midpoint.get(&key(a, b)) else {
                rim.push([a, b]);
                continue;
            };
            let mut column = vec![m];
            if let (Some(ca), Some(cb)) = (self.columns.get(&a), self.columns.get(&b)) {
                for (&x, &y) in ca.iter().zip(cb).skip(1) {
                    column.extend(midpoint.get(&key(x, y)));
                }
            }
            if column.len() != self.layers + 1 {
                self.lost = Some("a rim edge was split without its rows".into());
            }
            self.columns.insert(m, column);
            rim.push([a, m]);
            rim.push([m, b]);
            halved.push([a, b, m]);
        }
        self.rim = rim;
        halved
    }
}

/// The edges of the kept solids, tied into the classes that are split
/// together.
#[derive(Default)]
pub(super) struct Classes {
    index: HashMap<(usize, usize), usize>,
    pub edges: Vec<(usize, usize)>,
    parent: Vec<usize>,
    /// Whether the edge runs against its parent.
    against: Vec<bool>,
    /// The solids that tie this edge to another.
    pub by: Vec<Vec<usize>>,
    /// The edges through the rows of a solid, with the solid.
    pub upright: HashMap<(usize, usize), usize>,
    /// Both diagonals of every strip quadrilateral: solid, rim edge, row.
    pub diagonal: HashMap<(usize, usize), (usize, usize, usize)>,
}

impl Classes {
    pub fn of(kept: &[Kept]) -> Self {
        let mut c = Classes::default();
        for (m, k) in kept.iter().enumerate() {
            if !k.live() {
                continue;
            }
            let mut start: Vec<(usize, usize)> = (k.start.iter())
                .flat_map(|t| (0..3).map(move |i| key(t[i], t[(i + 1) % 3])))
                .collect();
            start.sort_unstable();
            start.dedup();
            for (a, b) in start {
                if let (Some(&fa), Some(&fb)) = (k.far.get(&a), k.far.get(&b)) {
                    c.tie([a, b], [fa, fb], m);
                }
            }
            for (r, &[a, b]) in k.rim.iter().enumerate() {
                let (Some(ca), Some(cb)) = (k.columns.get(&a), k.columns.get(&b)) else {
                    continue;
                };
                for (&x, &y) in ca.iter().zip(cb).skip(1) {
                    c.tie([a, b], [x, y], m);
                }
                for (row, (x, y)) in ca.windows(2).zip(cb.windows(2)).enumerate() {
                    c.diagonal.insert(key(x[0], y[1]), (m, r, row));
                    c.diagonal.insert(key(y[0], x[1]), (m, r, row));
                }
            }
            for column in k.columns.values() {
                for w in column.windows(2) {
                    c.upright.insert(key(w[0], w[1]), m);
                }
            }
        }
        c
    }

    /// Every edge of a kept solid's surface.
    pub fn all(&self) -> HashSet<(usize, usize)> {
        (self.index.keys())
            .chain(self.upright.keys())
            .chain(self.diagonal.keys())
            .copied()
            .collect()
    }

    pub fn id(&mut self, e: (usize, usize)) -> usize {
        if let Some(&i) = self.index.get(&e) {
            return i;
        }
        let i = self.edges.len();
        self.index.insert(e, i);
        self.edges.push(e);
        self.parent.push(i);
        self.against.push(false);
        self.by.push(Vec::new());
        i
    }

    /// The class of edge `i`, and whether the edge runs against it.
    pub fn find(&mut self, i: usize) -> (usize, bool) {
        let mut path = Vec::new();
        let (mut root, mut turned) = (i, false);
        while self.parent[root] != root {
            path.push(root);
            turned ^= self.against[root];
            root = self.parent[root];
        }
        let mut rest = turned;
        for n in path {
            let own = self.against[n];
            self.parent[n] = root;
            self.against[n] = rest;
            rest ^= own;
        }
        (root, turned)
    }

    /// Tie the edge `from` to `to`, corner to corner, for solid `m`.
    fn tie(&mut self, from: [usize; 2], to: [usize; 2], m: usize) {
        let (i, j) = (self.id(key(from[0], from[1])), self.id(key(to[0], to[1])));
        self.by[i].push(m);
        self.by[j].push(m);
        let ((ri, ti), (rj, tj)) = (self.find(i), self.find(j));
        if ri != rj {
            self.parent[rj] = ri;
            self.against[rj] = ti ^ tj ^ (from[0] > from[1]) ^ (to[0] > to[1]);
        }
    }
}

/// The triangles at every edge of the surface.
pub(super) fn sides(surface: &[Entry]) -> HashMap<(usize, usize), Vec<usize>> {
    let mut sides: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    for (i, (t, _, _)) in surface.iter().enumerate() {
        for k in 0..3 {
            sides.entry(key(t[k], t[(k + 1) % 3])).or_default().push(i);
        }
    }
    sides
}

/// Flip the edge `e` between two triangles of the surface: they become
/// the two triangles at the other diagonal of their quadrilateral, facing
/// as before. In a kept solid whose start end holds both, the image of
/// the edge is flipped too, so the far end stays the image. Returns
/// whether `e` was flipped.
pub(super) fn flip_edge(
    surface: &mut [Entry],
    sides: &mut HashMap<(usize, usize), Vec<usize>>,
    kept: &mut [Kept],
    e: (usize, usize),
) -> bool {
    let mut todo = vec![e];
    let mut first = true;
    let mut flipped = false;
    while let Some(e) = todo.pop() {
        let Some(&[i, j]) = sides.get(&e).and_then(|v| v.first_chunk::<2>()) else {
            continue;
        };
        if sides.get(&e).is_none_or(|v| v.len() != 2) {
            continue;
        }
        let (t, u) = (surface[i].0, surface[j].0);
        let Some(k) = (0..3).find(|&k| key(t[k], t[(k + 1) % 3]) == e) else {
            continue;
        };
        let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
        let Some(d) = u.iter().copied().find(|&v| v != a && v != b) else {
            continue;
        };
        if c == d || sides.contains_key(&key(c, d)) {
            continue;
        }
        let (new_t, new_u) = ([c, a, d], [d, b, c]);
        surface[i].0 = new_t;
        surface[j].0 = new_u;
        sides.remove(&e);
        sides.insert(key(c, d), vec![i, j]);
        for (edge, from, to) in [(key(a, d), j, i), (key(b, c), i, j)] {
            for x in sides.get_mut(&edge).into_iter().flatten() {
                if *x == from {
                    *x = to;
                }
            }
        }
        flipped |= first;
        first = false;
        for solid in kept.iter_mut().filter(|k| k.live()) {
            let (kt, ku) = (sorted(t), sorted(u));
            if solid.start.contains(&kt) && solid.start.contains(&ku) {
                solid.start.remove(&kt);
                solid.start.remove(&ku);
                solid.start.insert(sorted(new_t));
                solid.start.insert(sorted(new_u));
                if let (Some(&fa), Some(&fb)) = (solid.far.get(&a), solid.far.get(&b)) {
                    todo.push(key(fa, fb));
                }
            }
        }
    }
    flipped
}

/// Take the other diagonal on both ends of a kept solid where the
/// tetrahedralization has it on both: an edge inside the start end and
/// its image, of which at least one is not an edge of the
/// tetrahedralization (`edges`), are flipped together when the other
/// diagonals of their two quadrilaterals both are. The far end of a tube
/// wall is its start end pressed together round the axis, so an edge can
/// be Delaunay on one end and not on the other; where a flip serves both
/// no point is needed. The ends of a swept solid are planes or cylinders
/// and the corners stay where they are, so the wall keeps its shape.
/// Returns the number of pairs flipped.
pub(super) fn flip_pairs(
    points: &[Vec3],
    surface: &mut [Entry],
    kept: &mut [Kept],
    classes: &mut Classes,
    edges: &HashSet<(usize, usize)>,
) -> usize {
    // the edges tied to exactly one other: an edge and its image
    let mut size: HashMap<usize, usize> = HashMap::default();
    for i in 0..classes.edges.len() {
        *size.entry(classes.find(i).0).or_default() += 1;
    }
    let back: Vec<HashMap<usize, usize>> = (kept.iter())
        .map(|k| k.far.iter().map(|(&a, &b)| (b, a)).collect())
        .collect();
    let mut flips = 0;
    for _ in 0..8 {
        let mut sides = sides(surface);
        let mut missing: Vec<(usize, usize)> = (sides.keys())
            .filter(|e| !edges.contains(e))
            .copied()
            .collect();
        missing.sort_unstable();
        let mut round = 0;
        for e in missing {
            // the edge of a start end that `e` is, or is the image of
            let pair = kept.iter().enumerate().find_map(|(m, k)| {
                if !k.live() {
                    return None;
                }
                let inside = |s: (usize, usize)| {
                    sides.get(&s).is_some_and(|v| {
                        v.len() == 2 && v.iter().all(|&i| k.start.contains(&sorted(surface[i].0)))
                    })
                };
                let from = (back[m].get(&e.0)).zip(back[m].get(&e.1));
                let s = if inside(e) {
                    e
                } else {
                    from.map(|(&a, &b)| key(a, b)).filter(|s| inside(*s))?
                };
                let image = key(*k.far.get(&s.0)?, *k.far.get(&s.1)?);
                Some((m, s, image))
            });
            let Some((m, s, image)) = pair else {
                continue;
            };
            let plain = |x: (usize, usize), classes: &mut Classes| {
                !classes.upright.contains_key(&x)
                    && !classes.diagonal.contains_key(&x)
                    && classes.index.get(&x).copied().is_some_and(|i| {
                        let root = classes.find(i).0;
                        size.get(&root) == Some(&2)
                    })
            };
            if !(plain(s, classes) && plain(image, classes)) {
                continue;
            }
            // the other diagonal of the quadrilateral at `x`, where a flip
            // leaves two triangles that face as before
            let other = |x: (usize, usize)| -> Option<(usize, usize)> {
                let &[i, j] = sides.get(&x)?.first_chunk::<2>()?;
                if sides.get(&x)?.len() != 2
                    || surface[i].1 != surface[j].1
                    || surface[i].2 != surface[j].2
                {
                    return None;
                }
                let (t, u) = (surface[i].0, surface[j].0);
                let k = (0..3).find(|&k| key(t[k], t[(k + 1) % 3]) == x)?;
                let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
                let d = u.iter().copied().find(|&v| v != a && v != b)?;
                if c == d || sides.contains_key(&key(c, d)) {
                    return None;
                }
                let normal = |p: usize, q: usize, r: usize| {
                    (points[q] - points[p]).cross(points[r] - points[p])
                };
                let before = normal(a, b, c) + normal(b, a, d);
                let convex = [normal(c, a, d), normal(d, b, c)]
                    .iter()
                    .all(|n| n.dot(before) > 1e-3 * before.length() * before.length());
                convex.then_some((c, d))
            };
            let (Some(g), Some(h)) = (other(s), other(image)) else {
                continue;
            };
            let far = |v: usize| kept[m].far.get(&v).copied();
            if (far(g.0).zip(far(g.1))).map(|(a, b)| key(a, b)) != Some(key(h.0, h.1)) {
                continue;
            }
            if !(edges.contains(&key(g.0, g.1)) && edges.contains(&key(h.0, h.1))) {
                continue;
            }
            if flip_edge(surface, &mut sides, kept, s) {
                round += 1;
            }
        }
        flips += round;
        if round == 0 {
            break;
        }
    }
    flips
}

/// What [`settle_ties`] did.
#[derive(Default)]
pub(super) struct Settled {
    /// Quadrilaterals of the surface that took the other diagonal.
    pub flips: usize,
    /// Quadrilaterals where the tetrahedralization took the other one.
    pub turned: usize,
    /// Solids that could not be kept.
    pub lost: usize,
}

/// Replace the edge `from` of the tetrahedralization by `to`, the other
/// diagonal of a planar quadrilateral whose corners lie on one circle:
/// with exactly one point above and one below (four tetrahedra round
/// `from`) both choices are Delaunay, and the four tetrahedra round `to`
/// take their place (the 4-4 flip; done as the edge removal of Shewchuk
/// 2002 with every outcome but that one refused).
fn turn(dt: &mut Delaunay, from: (usize, usize), to: (usize, usize)) -> bool {
    let has = |t: &[usize; 4], e: (usize, usize)| t.contains(&e.0) && t.contains(&e.1);
    let Some(at) = (0..dt.tets.len()).find(|&t| dt.alive[t] && has(&dt.tets[t], from)) else {
        return false;
    };
    let (pb, pd) = (dt.points[to.0], dt.points[to.1]);
    let same = |x: &Vec3, y: Vec3| {
        x.x.to_bits() == y.x.to_bits()
            && x.y.to_bits() == y.y.to_bits()
            && x.z.to_bits() == y.z.to_bits()
    };
    let wanted = |p: [Vec3; 4]| {
        if p.iter().any(|x| same(x, pb)) && p.iter().any(|x| same(x, pd)) {
            1.0
        } else {
            -1.0
        }
    };
    dt.remove_edge(at, from.0, from.1, wanted).is_some()
}

/// Make the strip quadrilaterals of the kept solids agree with the
/// tetrahedralization. Such a quadrilateral is planar with its corners on
/// one circle (a rectangle on a rim or a hole, a trapezoid on a tube's
/// end), so either diagonal is Delaunay and the tetrahedralization took
/// one by rounding. Free, the surface takes that one: either makes the
/// same strip. On the start end of another kept solid its image has to
/// take the image of the same diagonal, and the tetrahedralization chose
/// there on its own: where the two choices differ, the tetrahedralization
/// is turned on one side ([`turn`]); a solid whose image cannot be made
/// to agree lets go. A quadrilateral with neither diagonal in the
/// tetrahedralization is left to the splits.
pub(super) fn settle_ties(
    dt: &mut Delaunay,
    surface: &mut [Entry],
    kept: &mut [Kept],
    classes: &Classes,
    edges: &HashSet<(usize, usize)>,
) -> Settled {
    let mut done = Settled::default();
    if classes.diagonal.is_empty() {
        return done;
    }
    let mut sides = sides(surface);
    let mut drawn: Vec<(usize, usize)> = (classes.diagonal.keys())
        .filter(|e| sides.get(e).is_some_and(|v| v.len() == 2))
        .copied()
        .collect();
    drawn.sort_unstable();
    // what the turns changed in the tetrahedralization
    let mut made: HashSet<(usize, usize)> = HashSet::default();
    let mut gone: HashSet<(usize, usize)> = HashSet::default();
    for e in drawn {
        let Some(&[i, j]) = sides.get(&e).and_then(|v| v.first_chunk::<2>()) else {
            continue;
        };
        let (t, u) = (surface[i].0, surface[j].0);
        let (Some(c), Some(d)) = (
            t.iter().copied().find(|&v| v != e.0 && v != e.1),
            u.iter().copied().find(|&v| v != e.0 && v != e.1),
        ) else {
            continue;
        };
        // the quadrilateral and its images: (the surface's diagonal, the other)
        let mut chain = vec![(e, key(c, d))];
        let mut owner = None;
        let (kt, ku) = (sorted(t), sorted(u));
        for (m, k) in kept.iter().enumerate() {
            if !(k.live() && k.start.contains(&kt) && k.start.contains(&ku)) {
                continue;
            }
            let far = |v: usize| k.far.get(&v).copied();
            if let (Some(a), Some(b), Some(fc), Some(fd)) = (far(e.0), far(e.1), far(c), far(d)) {
                chain.push((key(a, b), key(fc, fd)));
                owner = Some(m);
            }
        }
        let has =
            |x: &(usize, usize), made: &HashSet<(usize, usize)>, gone: &HashSet<(usize, usize)>| {
                made.contains(x) || (edges.contains(x) && !gone.contains(x))
            };
        if chain.iter().all(|(own, _)| has(own, &made, &gone)) {
            continue;
        }
        if chain.iter().all(|(_, other)| has(other, &made, &gone)) {
            done.flips += usize::from(flip_edge(surface, &mut sides, kept, e));
            continue;
        }
        if !chain
            .iter()
            .all(|(own, other)| has(own, &made, &gone) || has(other, &made, &gone))
        {
            continue;
        }
        // the choices differ: turn the tetrahedralization to the
        // surface's diagonal, else to the other one
        let mut agreed = true;
        for &(own, other) in &chain {
            if !has(&own, &made, &gone) {
                if turn(dt, other, own) {
                    made.insert(own);
                    gone.insert(other);
                    made.remove(&other);
                    gone.remove(&own);
                    done.turned += 1;
                } else {
                    agreed = false;
                }
            }
        }
        if agreed {
            continue;
        }
        agreed = true;
        for &(own, other) in &chain {
            if !has(&other, &made, &gone) {
                if turn(dt, own, other) {
                    made.insert(other);
                    gone.insert(own);
                    made.remove(&own);
                    gone.remove(&other);
                    done.turned += 1;
                } else {
                    agreed = false;
                }
            }
        }
        if agreed {
            done.flips += usize::from(flip_edge(surface, &mut sides, kept, e));
        } else if let Some(m) = owner {
            kept[m].lost = Some(
                "the tetrahedral scaffold cuts a quadrilateral of its start end and the image of it by different diagonals".into(),
            );
            done.lost += 1;
        }
    }
    done
}
