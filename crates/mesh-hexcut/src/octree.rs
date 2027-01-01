//! The background of the cut: cubes of an octree that reaches the walls.
//!
//! The leaves are 2:1 balanced over faces, edges and corners. Leaves that
//! lie outside the part are left out. A lattice point is computed from its
//! integer coordinates by one formula, so neighbours share their points; the
//! side of a cube against smaller ones is given by the sides of those, and
//! an edge with a point of a smaller cube in its middle has that point in
//! every face around it. The result is a conformal polyhedral mesh.

use mesh_cut::{Mesh, MeshBuilder};
use mesh_query::parallel::map;
use std::collections::{BTreeMap, HashMap, HashSet};

/// Name of the sides of the cubes at the border of the background: outside
/// the part, so the cut takes all of them away.
pub const OUTSIDE: &str = "outside";

type P3 = [f64; 3];
type Key = (u32, [i64; 3]);

/// What the octree is refined by.
pub trait Sizes: Sync {
    /// Whether a ball about `x` reaches the part.
    fn reaches(&self, x: P3, radius: f64) -> bool;
    /// The cube edge asked for somewhere in the ball about `x`.
    fn edge(&self, x: P3, radius: f64) -> f64;
}

/// The lattice of the octree.
pub struct Lattice {
    /// Lower corner.
    pub lower: P3,
    /// Edge of the largest cubes and how often they may be halved.
    pub edge: f64,
    pub depth: u32,
    /// Largest cubes in each direction.
    pub count: [i64; 3],
}

impl Lattice {
    /// The lattice of cubes with the edge `edge` about a box, with half a
    /// cube and more to spare on every side.
    pub fn about(lo: P3, hi: P3, edge: f64, depth: u32) -> Self {
        let count: [i64; 3] =
            std::array::from_fn(|i| ((hi[i] - lo[i]) / edge).ceil().max(1.0) as i64 + 1);
        Self {
            lower: std::array::from_fn(|i| 0.5 * (lo[i] + hi[i]) - 0.5 * edge * count[i] as f64),
            edge,
            depth,
            count,
        }
    }

    fn units(&self, level: u32) -> i64 {
        1 << (self.depth - level)
    }

    fn at(&self, p: [i64; 3]) -> P3 {
        let unit = self.edge / (1i64 << self.depth) as f64;
        std::array::from_fn(|i| self.lower[i] + p[i] as f64 * unit)
    }

    fn edge_of(&self, level: u32) -> f64 {
        self.edge / (1i64 << level) as f64
    }

    fn ball(&self, (level, idx): Key) -> (P3, f64) {
        let e = self.edge_of(level);
        let s = self.units(level);
        let lo = self.at(idx.map(|v| v * s));
        (lo.map(|v| v + 0.5 * e), 0.5 * 3f64.sqrt() * e)
    }
}

/// The octree: every leaf and whether it is kept.
pub struct Octree<'a> {
    lattice: &'a Lattice,
    leaves: HashMap<Key, bool>,
}

enum Found {
    Leaf(u32, bool),
    Finer,
    Nothing,
}

fn children((level, idx): Key) -> [Key; 8] {
    std::array::from_fn(|k| {
        let bit = [k & 1, (k >> 1) & 1, (k >> 2) & 1];
        (
            level + 1,
            std::array::from_fn(|i| 2 * idx[i] + bit[i] as i64),
        )
    })
}

impl<'a> Octree<'a> {
    /// Builds the octree; an error above `most` leaves.
    pub fn build(lattice: &'a Lattice, sizes: &dyn Sizes, most: usize) -> Result<Self, String> {
        let too_many = || {
            format!(
                "the cubes would be more than {most}; take a coarser level, a larger size.max or a larger size.min"
            )
        };
        let n = lattice.count;
        if n.iter().map(|&v| v as f64).product::<f64>() > most as f64 {
            return Err(too_many());
        }
        let mut tree = Self {
            lattice,
            leaves: HashMap::new(),
        };
        let mut now: Vec<Key> = Vec::new();
        for i in 0..n[0] {
            for j in 0..n[1] {
                for k in 0..n[2] {
                    now.push((0, [i, j, k]));
                }
            }
        }
        // level by level: the queries of one level run side by side
        while !now.is_empty() {
            let found = map(now.len(), 64, 0, |i| {
                let (c, r) = lattice.ball(now[i]);
                let kept = sizes.reaches(c, r);
                let e = lattice.edge_of(now[i].0);
                let split = kept
                    && now[i].0 < lattice.depth
                    && e > std::f64::consts::SQRT_2 * sizes.edge(c, r);
                (kept, split)
            });
            let mut next = Vec::new();
            for (&key, (kept, split)) in now.iter().zip(found) {
                if split {
                    next.extend(children(key));
                } else {
                    tree.leaves.insert(key, kept);
                }
            }
            if tree.leaves.len() + next.len() > most {
                return Err(too_many());
            }
            now = next;
        }
        tree.balance(sizes);
        if tree.leaves.len() > most {
            return Err(too_many());
        }
        Ok(tree)
    }

    fn find(&self, (level, idx): Key) -> Found {
        let s = 1i64 << level;
        if (0..3).any(|a| idx[a] < 0 || idx[a] >= self.lattice.count[a] * s) {
            return Found::Nothing;
        }
        for l in (0..=level).rev() {
            if let Some(&kept) = self.leaves.get(&(l, idx.map(|v| v >> (level - l)))) {
                return Found::Leaf(l, kept);
            }
        }
        Found::Finer
    }

    /// Splits kept leaves until no two that touch differ by more than one
    /// level.
    fn balance(&mut self, sizes: &dyn Sizes) {
        let mut queue: Vec<Key> = self.kept();
        while let Some((level, idx)) = queue.pop() {
            if level < 2 || self.leaves.get(&(level, idx)) != Some(&true) {
                continue;
            }
            for k in 0..27i64 {
                let n: [i64; 3] = [
                    idx[0] + k / 9 - 1,
                    idx[1] + (k / 3) % 3 - 1,
                    idx[2] + k % 3 - 1,
                ];
                while let Found::Leaf(l, true) = self.find((level, n)) {
                    if l + 1 >= level {
                        break;
                    }
                    let key = (l, n.map(|v| v >> (level - l)));
                    self.leaves.remove(&key);
                    for child in children(key) {
                        let (c, r) = self.lattice.ball(child);
                        let kept = sizes.reaches(c, r);
                        self.leaves.insert(child, kept);
                        if kept {
                            queue.push(child);
                        }
                    }
                }
            }
        }
    }

    /// The kept leaves, in an order of their own.
    fn kept(&self) -> Vec<Key> {
        let mut v: Vec<Key> = (self.leaves.iter())
            .filter(|(_, kept)| **kept)
            .map(|(k, _)| *k)
            .collect();
        v.sort_unstable_by_key(|&(l, idx)| (idx.map(|v| v * self.lattice.units(l)), l));
        v
    }

    /// The cubes per edge length, largest first.
    pub fn counts(&self) -> Vec<(f64, usize)> {
        let mut n = BTreeMap::new();
        for (k, _) in self.leaves.iter().filter(|(_, kept)| **kept) {
            *n.entry(k.0).or_insert(0usize) += 1;
        }
        n.into_iter()
            .map(|(l, n)| (self.lattice.edge_of(l), n))
            .collect()
    }

    /// The kept leaves as a mesh.
    pub fn mesh(&self) -> Result<Mesh, String> {
        let t = self.lattice;
        let cubes = self.kept();
        let number: HashMap<Key, u32> = (cubes.iter().enumerate())
            .map(|(i, &k)| (k, i as u32))
            .collect();
        let corner = |(level, idx): Key, k: usize| -> [i64; 3] {
            let s = t.units(level);
            std::array::from_fn(|i| (idx[i] + ((k >> i) & 1) as i64) * s)
        };
        let mut corners: HashSet<[i64; 3]> = (cubes.iter())
            .flat_map(|&c| (0..8).map(move |k| (c, k)))
            .map(|(c, k)| corner(c, k))
            .collect();
        // the squares between two cells or at the border: a side falls apart
        // also where only some of the smaller cubes across are kept, and its
        // points then belong to every face around
        let mut sides = Vec::new();
        for (c, &key) in cubes.iter().enumerate() {
            let (level, idx) = key;
            let s = t.units(level);
            for axis in 0..3 {
                for up in [false, true] {
                    let mut n = idx;
                    n[axis] += if up { 1 } else { -1 };
                    let mut low = idx.map(|v| v * s);
                    low[axis] += if up { s } else { 0 };
                    let mut squares = Vec::new();
                    self.squares((level, n), low, axis, up, &number, &mut squares);
                    for (low, size, other) in squares {
                        let (b, d) = ((axis + 1) % 3, (axis + 2) % 3);
                        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                            let mut q = low;
                            q[b] += i * size;
                            q[d] += j * size;
                            corners.insert(q);
                        }
                        // a side against a cube of the same size or larger
                        // comes once: from the smaller cube, or the lower one
                        if other.is_none_or(|(_, l)| l < level || (l == level && up)) {
                            sides.push((low, size, axis, up, c as u32, other.map(|o| o.0)));
                        }
                    }
                }
            }
        }
        let mut ids: HashMap<[i64; 3], u32> = HashMap::with_capacity(corners.len());
        let mut points: Vec<P3> = Vec::with_capacity(corners.len());
        let mut faces: Vec<(Vec<u32>, u32, Option<u32>)> = Vec::new();
        for (low, size, axis, up, c, other) in sides {
            let ring = (self.ring(low, size, axis, up, &corners).into_iter())
                .map(|p| {
                    *ids.entry(p).or_insert_with(|| {
                        points.push(t.at(p));
                        points.len() as u32 - 1
                    })
                })
                .collect();
            faces.push((ring, c, other));
        }
        let mut b = MeshBuilder::new(points, cubes.len());
        b.declare_boundary(OUTSIDE);
        for (ring, c, other) in faces {
            match other {
                Some(o) => b.add_interior(&ring, c, o),
                None => b.add_boundary(&ring, c, OUTSIDE),
            }
        }
        b.finish()
    }

    /// The pieces of the square at `low` against the cell `across` and what
    /// is in it; only where something smaller lies there does it fall apart.
    #[allow(clippy::type_complexity)]
    fn squares(
        &self,
        across: Key,
        low: [i64; 3],
        axis: usize,
        up: bool,
        number: &HashMap<Key, u32>,
        out: &mut Vec<([i64; 3], i64, Option<(u32, u32)>)>,
    ) {
        let (level, idx) = across;
        let size = self.lattice.units(level);
        match self.find(across) {
            Found::Nothing | Found::Leaf(_, false) => out.push((low, size, None)),
            Found::Leaf(l, true) => {
                let key = (l, idx.map(|v| v >> (level - l)));
                out.push((low, size, Some((number[&key], l))));
            }
            Found::Finer => {
                let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
                for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                    let mut child = idx.map(|v| 2 * v);
                    child[axis] += i64::from(!up);
                    child[b] += i;
                    child[c] += j;
                    let mut lo = low;
                    lo[b] += i * size / 2;
                    lo[c] += j * size / 2;
                    self.squares((level + 1, child), lo, axis, up, number, out);
                }
            }
        }
    }

    /// The corners of a square, out of the cube on its lower side if `up`,
    /// with the points that smaller cubes put on its edges.
    fn ring(
        &self,
        low: [i64; 3],
        size: i64,
        axis: usize,
        up: bool,
        corners: &HashSet<[i64; 3]>,
    ) -> Vec<[i64; 3]> {
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        let p = |i: i64, j: i64| {
            let mut q = low;
            q[b] += i;
            q[c] += j;
            q
        };
        let square = [p(0, 0), p(size, 0), p(size, size), p(0, size)];
        let mut ring = Vec::with_capacity(8);
        for k in 0..4 {
            ring.push(square[k]);
            self.between(square[k], square[(k + 1) % 4], corners, &mut ring);
        }
        if !up {
            ring.reverse();
        }
        ring
    }

    fn between(
        &self,
        a: [i64; 3],
        b: [i64; 3],
        corners: &HashSet<[i64; 3]>,
        out: &mut Vec<[i64; 3]>,
    ) {
        if (0..3).map(|i| (a[i] - b[i]).abs()).sum::<i64>() < 2 {
            return;
        }
        let m = std::array::from_fn(|i| (a[i] + b[i]) / 2);
        if corners.contains(&m) {
            self.between(a, m, corners, out);
            out.push(m);
            self.between(m, b, corners, out);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_cut::Geometry;

    struct Ball;
    impl Sizes for Ball {
        fn reaches(&self, x: P3, r: f64) -> bool {
            x.iter().map(|v| v * v).sum::<f64>().sqrt() - r < 1.0
        }
        fn edge(&self, x: P3, r: f64) -> f64 {
            let d = (x[0] - 0.9).hypot(x[1]).hypot(x[2]);
            (0.01 + 0.3 * (d - r).max(0.0)).min(1.0)
        }
    }

    /// Keep rule. Invariant: cubes of different size meet face to face and
    /// every cell is closed, with the leaves outside the part left out. A
    /// missing point of a smaller cube on the edge of a larger one, or a
    /// side left out or listed twice, breaks it; the cut would only show it
    /// as an open cell far from the cause.
    #[test]
    fn cubes_of_four_sizes_make_a_conformal_mesh() {
        let t = Lattice::about([-1.0; 3], [1.0; 3], 0.25, 4);
        let tree = Octree::build(&t, &Ball, 1_000_000).unwrap();
        let counts = tree.counts();
        assert!(counts.len() >= 4, "{counts:?}");
        let m = tree.mesh().unwrap();
        m.validate().unwrap();
        let g = Geometry::compute(&m);
        let cubes: f64 = counts.iter().map(|(e, n)| e.powi(3) * *n as f64).sum();
        let all: f64 = g.cell_volume.iter().sum();
        assert!((all / cubes - 1.0).abs() < 1e-12);
        for f in 0..m.n_interior_faces() {
            let v = |c: u32| g.cell_volume[c as usize];
            let ratio = v(m.owner[f]) / v(m.neighbour[f]);
            assert!((0.12..8.1).contains(&ratio), "{ratio}");
        }
    }
}
