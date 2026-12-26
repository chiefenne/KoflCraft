//! The faces of all cells of a mesh in one block of memory, and how the two
//! cells of a face find each other in it: the inside of
//! [`HandoffMesh::from_cells`](crate::handoff::HandoffMesh::from_cells).
//!
//! The dual gives a core cell some seventy quadrilaterals, of which several
//! lie between the same two cells. As lists of lists every one of them was
//! a block of memory of its own, and each went through one large table of
//! faces. Here the rings lie one after the other as 32 bit numbers; the
//! rings that may be the same face are those with the same lowest vertex,
//! which a counting sort brings together, a few rings at a time, so every
//! group is matched on its own and in parallel. See
//! `research/mesher-memory.md`.

use std::ops::Range;
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering};

use mesh_algorithms::duct::Faces;
use mesh_core::geometry::Vec3;

use crate::handoff::{HandoffError, fail, ring_volume6};

/// No cell: the ring has not been matched.
const NONE: u32 = u32::MAX;

/// Rings of vertices, cell by cell.
#[derive(Default)]
pub(crate) struct Rings {
    ids: Vec<u32>,
    /// One past the last vertex of every ring.
    ends: Vec<u32>,
    /// One past the last ring of every cell.
    cells: Vec<u32>,
    /// Rings that another face stands in for, rising.
    dropped: Vec<u32>,
}

/// A number of the block. The largest one is kept free for [`NONE`].
fn short(n: usize) -> Result<u32, HandoffError> {
    match u32::try_from(n) {
        Ok(n) if n != NONE => Ok(n),
        _ => fail(
            "the mesh has more points or face corners than a hand-off can hold (4,294,967,294)",
        ),
    }
}

impl Rings {
    /// Room for this many cells, rings and corners.
    pub(crate) fn with_capacity(cells: usize, rings: usize, corners: usize) -> Self {
        Self {
            ids: Vec::with_capacity(corners),
            ends: Vec::with_capacity(rings),
            cells: Vec::with_capacity(cells),
            dropped: Vec::new(),
        }
    }

    /// One more ring of the cell that [`Self::end_cell`] will close.
    pub(crate) fn push(
        &mut self,
        ring: impl IntoIterator<Item = usize>,
    ) -> Result<(), HandoffError> {
        for v in ring {
            self.ids.push(short(v)?);
        }
        self.ends.push(short(self.ids.len())?);
        Ok(())
    }

    /// All faces of a cell.
    pub(crate) fn push_faces(&mut self, faces: &Faces) -> Result<(), HandoffError> {
        faces.iter().try_for_each(|f| self.push(f.iter()))
    }

    pub(crate) fn end_cell(&mut self) -> Result<(), HandoffError> {
        self.cells.push(short(self.ends.len())?);
        Ok(())
    }

    pub(crate) fn cell_count(&self) -> usize {
        self.cells.len()
    }

    fn ring_count(&self) -> usize {
        self.ends.len()
    }

    /// The rings of cell `c`.
    pub(crate) fn cell(&self, c: usize) -> Range<usize> {
        let start = if c == 0 { 0 } else { self.cells[c - 1] };
        start as usize..self.cells[c] as usize
    }

    fn span(&self, ring: usize) -> Range<usize> {
        let start = if ring == 0 { 0 } else { self.ends[ring - 1] };
        start as usize..self.ends[ring] as usize
    }

    pub(crate) fn ring(&self, ring: usize) -> &[u32] {
        &self.ids[self.span(ring)]
    }

    /// Ring `ring` in `buffer`, in place of what that held.
    pub(crate) fn read_into<'b>(&self, ring: usize, buffer: &'b mut Vec<usize>) -> &'b [usize] {
        buffer.clear();
        buffer.extend(self.ring(ring).iter().map(|&v| v as usize));
        buffer
    }

    /// Leave these rings out: another face stands in for them.
    pub(crate) fn drop_rings(&mut self, rings: Vec<usize>) {
        // a ring's number was made from a 32 bit one
        self.dropped.extend(rings.into_iter().map(|r| r as u32));
        self.dropped.sort_unstable();
        self.dropped.dedup();
    }

    /// The rings of cell `c` that are not left out.
    fn live(&self, c: usize) -> impl Iterator<Item = usize> + '_ {
        let rings = self.cell(c);
        let from = (self.dropped).partition_point(|&d| (d as usize) < rings.start);
        let mut dropped = self.dropped[from..].iter().peekable();
        rings.filter(move |&r| dropped.next_if(|&&d| d as usize == r).is_none())
    }

    /// Wind the rings of every cell outward: a cell whose signed volume is
    /// negative has all its rings reversed.
    pub(crate) fn outward(&mut self, points: &[Vec3]) -> Result<(), HandoffError> {
        let this = &*self;
        let parts = parallel(this.cell_count(), |cells| {
            let mut inward = Vec::new();
            let mut ring = Vec::new();
            for c in cells {
                let mut v6 = 0.0;
                let mut origin = Vec3::ZERO;
                for (k, r) in this.cell(c).enumerate() {
                    let ring = this.read_into(r, &mut ring);
                    if k == 0 {
                        origin = ring.first().map_or(Vec3::ZERO, |&v| points[v]);
                    }
                    v6 += ring_volume6(points, ring, origin);
                }
                if v6 < 0.0 {
                    inward.push(c);
                }
            }
            Ok(inward)
        })?;
        for c in parts.into_iter().flatten() {
            for r in self.cell(c) {
                let span = self.span(r);
                self.ids[span].reverse();
            }
        }
        Ok(())
    }

    /// Every ring is a polygon of the points, every cell has four faces or
    /// more; `more[k]` are cells with a further face, one entry per face,
    /// rising.
    pub(crate) fn check(&self, points: usize, more: &[usize]) -> Result<(), HandoffError> {
        parallel(self.cell_count(), |cells| {
            for c in cells {
                let further = more.partition_point(|&m| m <= c) - more.partition_point(|&m| m < c);
                let faces = self.live(c).count() + further;
                if faces < 4 {
                    return fail(format!("cell {c} has {faces} faces"));
                }
                for (f, r) in self.live(c).enumerate() {
                    let ring = self.ring(r);
                    if ring.len() < 3 || ring.iter().any(|&v| v as usize >= points) {
                        return fail(format!("cell {c} face {f} is not a polygon of the points"));
                    }
                }
            }
            Ok(())
        })?;
        Ok(())
    }

    /// The cell on the other side of every ring, or [`NONE`]. Two rings are
    /// one face when they have the same vertices; of three, the third is
    /// left without a partner.
    pub(crate) fn partners(&self, points: usize) -> Result<Partners, HandoffError> {
        // the rings in the order of their lowest vertices
        let mut start = vec![0u32; points + 1];
        let mut cell_of = vec![NONE; self.ring_count()];
        let lowest = |r: usize| self.ring(r).iter().min().map_or(0, |&v| v as usize);
        for c in 0..self.cell_count() {
            for r in self.live(c) {
                // cells are fewer than rings, which have 32 bit numbers
                cell_of[r] = c as u32;
                start[lowest(r) + 1] += 1;
            }
        }
        for v in 0..points {
            start[v + 1] += start[v];
        }
        let mut next = start.clone();
        let mut order = vec![0u32; start[points] as usize];
        for (r, _) in cell_of.iter().enumerate().filter(|&(_, &c)| c != NONE) {
            let slot = &mut next[lowest(r)];
            order[*slot as usize] = r as u32;
            *slot += 1;
        }
        drop(next);
        let partner: Vec<AtomicU32> = (0..self.ring_count())
            .map(|_| AtomicU32::new(NONE))
            .collect();
        parallel(points, |vertices| {
            let mut group: Vec<(u64, u32)> = Vec::new();
            for v in vertices {
                let rings = &order[start[v] as usize..start[v + 1] as usize];
                group.clear();
                group.extend(rings.iter().map(|&r| (code(self.ring(r as usize)), r)));
                group.sort_unstable();
                for run in group.chunk_by(|a, b| a.0 == b.0) {
                    self.match_run(run, &cell_of, &partner)?;
                }
            }
            Ok(())
        })?;
        Ok(Partners(
            partner.into_iter().map(AtomicU32::into_inner).collect(),
        ))
    }

    /// Match the rings of `run`, which have one code: each with the first
    /// one before it that has its vertices and no partner yet.
    fn match_run(
        &self,
        run: &[(u64, u32)],
        cell_of: &[u32],
        partner: &[AtomicU32],
    ) -> Result<(), HandoffError> {
        // each ring is in one run only, so no other thread writes to it
        for (k, &(_, b)) in run.iter().enumerate() {
            let b = b as usize;
            let mate = run[..k].iter().map(|&(_, a)| a as usize).find(|&a| {
                partner[a].load(Ordering::Relaxed) == NONE && same_set(self.ring(a), self.ring(b))
            });
            let Some(a) = mate else { continue };
            if cell_of[a] == cell_of[b] {
                return fail(format!("cell {} has a face twice", cell_of[b]));
            }
            partner[a].store(cell_of[b], Ordering::Relaxed);
            partner[b].store(cell_of[a], Ordering::Relaxed);
        }
        Ok(())
    }

    /// The faces between two cells, by the lower cell and then the higher
    /// one, each wound outward from the lower. Where two cells share
    /// several rings their union becomes one polygon ([`union`]).
    pub(crate) fn interior(&self, partners: &Partners) -> Result<Interior, HandoffError> {
        let parts = parallel(self.cell_count(), |cells| {
            let mut out = Interior::default();
            let mut of_cell: Vec<(u32, usize)> = Vec::new();
            let mut work = Union::default();
            for c in cells {
                of_cell.clear();
                of_cell.extend(self.live(c).filter_map(|r| {
                    let other = partners.0[r];
                    (other != NONE && other as usize > c).then_some((other, r))
                }));
                of_cell.sort_unstable();
                for shared in of_cell.chunk_by(|a, b| a.0 == b.0) {
                    let other = shared[0].0 as usize;
                    if let [(_, r)] = shared {
                        (out.nodes).extend(self.ring(*r).iter().map(|&v| v as usize));
                    } else {
                        let rings = shared.iter().map(|&(_, r)| self.ring(r));
                        work.union(rings, &mut out.nodes)
                            .map_err(|why| why.between(c, other, shared.len()))?;
                        out.merged += shared.len() - 1;
                    }
                    out.ends.push(out.nodes.len());
                    out.owner.push(c);
                    out.neighbour.push(other);
                }
            }
            Ok(out)
        })?;
        Ok(Interior::joined(parts))
    }

    /// The rings without a partner: (cell, number of the ring).
    pub(crate) fn unmatched<'a>(
        &'a self,
        partners: &'a Partners,
    ) -> impl Iterator<Item = (usize, usize)> + 'a {
        (0..self.cell_count()).flat_map(move |c| {
            self.live(c)
                .filter(|&r| partners.0[r] == NONE)
                .map(move |r| (c, r))
        })
    }
}

/// The cell on the other side of every ring (see [`Rings::partners`]).
pub(crate) struct Partners(Vec<u32>);

/// The faces between the cells, in the order of the hand-off.
#[derive(Default)]
pub(crate) struct Interior {
    pub(crate) nodes: Vec<usize>,
    /// One past the last node of every face.
    pub(crate) ends: Vec<usize>,
    pub(crate) owner: Vec<usize>,
    pub(crate) neighbour: Vec<usize>,
    /// Rings that went into a face with others, less that face.
    pub(crate) merged: usize,
}

impl Interior {
    /// The parts one after the other; each goes as soon as it is read.
    fn joined(parts: Vec<Self>) -> Self {
        let faces = parts.iter().map(|p| p.ends.len()).sum();
        let mut all = Self {
            nodes: Vec::with_capacity(parts.iter().map(|p| p.nodes.len()).sum()),
            ends: Vec::with_capacity(faces),
            owner: Vec::with_capacity(faces),
            neighbour: Vec::with_capacity(faces),
            merged: 0,
        };
        for part in parts {
            let before = all.nodes.len();
            all.nodes.extend(part.nodes);
            all.ends.extend(part.ends.into_iter().map(|e| before + e));
            all.owner.extend(part.owner);
            all.neighbour.extend(part.neighbour);
            all.merged += part.merged;
        }
        all
    }
}

/// A number that rings with the same vertices share, in whatever order
/// they list them; others nearly never do (the vertices are compared).
fn code(ring: &[u32]) -> u64 {
    ring.iter().fold(ring.len() as u64, |sum, &v| {
        let x = (u64::from(v) ^ 0x5851_f42d_4c95_7f2d).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        let x = (x ^ (x >> 32)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        sum.wrapping_add(x ^ (x >> 29))
    })
}

/// Whether two rings have the same vertices, each as often.
fn same_set(a: &[u32], b: &[u32]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    // nearly always the one is the other backwards
    let n = a.len();
    let backwards = (b.iter().position(|v| Some(v) == a.first()))
        .is_some_and(|s| (0..n).all(|i| a[i] == b[(s + n - i) % n]));
    if backwards {
        return true;
    }
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    a.sort_unstable();
    b.sort_unstable();
    a == b
}

/// Why several faces between two cells are not one polygon.
enum NoUnion {
    Branches,
    Nothing,
    Loops,
}

impl NoUnion {
    fn between(self, lo: usize, hi: usize, faces: usize) -> HandoffError {
        HandoffError(match self {
            Self::Branches => format!(
                "cells {lo} and {hi} share {faces} faces that do not merge into one polygon"
            ),
            Self::Nothing => format!("cells {lo} and {hi} share faces that cancel out"),
            Self::Loops => {
                format!("cells {lo} and {hi} share {faces} faces whose union is not one polygon")
            }
        })
    }
}

/// FoehnCraft (like most finite-volume solvers) allows one face between two
/// cells. Where KoflCraft's mesh has several (the pieces of a non-planar
/// interface of the polyhedral dual), their union becomes one polygon: the
/// edges shared by two pieces cancel and the rest must form one loop.
/// Anything else (a ring with a hole, two separate patches) is an error.
#[derive(Default)]
struct Union {
    /// Lower and higher vertex of an edge, and whether a ring runs up it.
    edges: Vec<(u32, u32, bool)>,
    /// The edges that are left: from, to.
    next: Vec<(u32, u32)>,
}

impl Union {
    /// Add the union of `rings` to `out`, from its lowest vertex on.
    fn union<'a>(
        &mut self,
        rings: impl Iterator<Item = &'a [u32]>,
        out: &mut Vec<usize>,
    ) -> Result<(), NoUnion> {
        self.edges.clear();
        for ring in rings {
            for (k, &a) in ring.iter().enumerate() {
                let b = ring[(k + 1) % ring.len()];
                self.edges.push((a.min(b), a.max(b), a < b));
            }
        }
        self.edges.sort_unstable();
        self.next.clear();
        for edge in self.edges.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
            let (low, high, _) = edge[0];
            let up = edge.iter().filter(|e| e.2).count();
            let down = edge.len() - up;
            match up.abs_diff(down) {
                0 => {}
                1 if up > down => self.next.push((low, high)),
                1 => self.next.push((high, low)),
                _ => return Err(NoUnion::Branches),
            }
        }
        self.next.sort_unstable();
        if self.next.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err(NoUnion::Branches);
        }
        let Some(&(start, mut at)) = self.next.first() else {
            return Err(NoUnion::Nothing);
        };
        let mut length = 1;
        out.push(start as usize);
        while at != start {
            if length > self.next.len() {
                break;
            }
            out.push(at as usize);
            length += 1;
            // every vertex a loop comes to it also leaves
            let Ok(k) = self.next.binary_search_by_key(&at, |e| e.0) else {
                return Err(NoUnion::Branches);
            };
            at = self.next[k].1;
        }
        if length != self.next.len() {
            return Err(NoUnion::Loops);
        }
        Ok(())
    }
}

/// `work` on the numbers below `count` in pieces that follow each other,
/// shared out among the processors; the results in the order of the
/// pieces, or the error of the first piece that has one.
pub(crate) fn parallel<T: Send>(
    count: usize,
    work: impl Fn(Range<usize>) -> Result<T, HandoffError> + Sync,
) -> Result<Vec<T>, HandoffError> {
    /// Below this a thread costs more than it does.
    const PIECE: usize = 2048;
    /// Pieces for each thread: cells of the core take longer than others.
    const SHARES: usize = 8;
    let workers = std::thread::available_parallelism()
        .map_or(1, usize::from)
        .min(count.div_ceil(PIECE))
        .max(1);
    if workers == 1 {
        return Ok(vec![work(0..count)?]);
    }
    let pieces = workers * SHARES;
    let next = AtomicUsize::new(0);
    let run = || {
        let mut done = Vec::new();
        loop {
            let k = next.fetch_add(1, Ordering::Relaxed);
            if k >= pieces {
                return done;
            }
            done.push((k, work(count * k / pieces..count * (k + 1) / pieces)));
        }
    };
    let mut results = std::thread::scope(|scope| {
        let running: Vec<_> = (0..workers).map(|_| scope.spawn(run)).collect();
        let mut results = Vec::with_capacity(pieces);
        for worker in running {
            match worker.join() {
                Ok(done) => results.extend(done),
                Err(_) => return fail("a worker of the hand-off stopped"),
            }
        }
        Ok(results)
    })?;
    results.sort_by_key(|r| r.0);
    results.into_iter().map(|r| r.1).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::handoff::{CellFaces, HandoffMesh, patches_from_names};

    /// Keep rule (SW-18). Invariant (FC-02, OBJ-06): the faces of a mesh
    /// large enough to be shared out among threads come out as they would
    /// one by one: in the order of the lower and then the higher cell,
    /// wound outward from the lower, with one face where two cells share
    /// several pieces, and every ring in its own place in the block.
    ///
    /// Broken by: pieces of the work put together in the order they end,
    /// ends of rings not moved on by what lies before them, a number of
    /// cells the shares do not add up to. The other tests of the hand-off
    /// have a handful of cells and run on one thread, and the assembly
    /// tests would only say that some cell is not closed.
    #[test]
    fn a_mesh_shared_out_among_threads_has_its_faces_in_order() {
        const N: usize = 18;
        let point = |i: usize, j: usize, k: usize| i + (N + 1) * (j + (N + 1) * k);
        let points: Vec<Vec3> = (0..(N + 1).pow(3))
            .map(|p| {
                let (i, j, k) = (p % (N + 1), p / (N + 1) % (N + 1), p / (N + 1).pow(2));
                Vec3::new(i as f64, j as f64, k as f64)
            })
            .collect();
        let (mut cells, mut boundary) = (Vec::new(), Vec::new());
        let mut want = Vec::new();
        for c in 0..N.pow(3) {
            let at = [c % N, c / N % N, c / N.pow(2)];
            let corner = |x: usize| point(at[0] + (x & 1), at[1] + (x >> 1 & 1), at[2] + (x >> 2));
            let mut faces = Vec::new();
            // each side as two triangles: down and up along x, y and z
            for (axis, quads) in [
                [[0, 4, 6, 2], [1, 3, 7, 5]],
                [[0, 1, 5, 4], [2, 6, 7, 3]],
                [[0, 2, 3, 1], [4, 5, 7, 6]],
            ]
            .into_iter()
            .enumerate()
            {
                for (up, quad) in quads.into_iter().enumerate() {
                    let q = quad.map(corner);
                    // cut from the lowest corner, so both cells cut alike
                    let low = (0..4).min_by_key(|&k| q[k]).unwrap();
                    let q = [0, 1, 2, 3].map(|k| q[(low + k) % 4]);
                    let halves = [vec![q[0], q[1], q[2]], vec![q[0], q[2], q[3]]];
                    if at[axis] == [0, N - 1][up] {
                        boundary.extend(halves.iter().map(|h| (h.clone(), 0)));
                    } else if up == 1 {
                        want.push((c, c + N.pow(axis as u32), q.to_vec()));
                    }
                    faces.extend(halves);
                }
            }
            cells.push(CellFaces { faces, zone: 0 });
        }
        want.sort();
        let patches = patches_from_names(&["wall"]);
        let mesh = HandoffMesh::from_cells(points, cells, vec!["fluid".into()], &boundary, patches)
            .unwrap();
        assert_eq!(mesh.neighbour.len(), want.len());
        assert_eq!(mesh.merged_faces, want.len());
        for (f, (lo, hi, ring)) in want.iter().enumerate() {
            assert_eq!((mesh.owner[f], mesh.neighbour[f]), (*lo, *hi), "face {f}");
            assert_eq!(mesh.face(f), ring, "face {f}");
        }
        assert_eq!(mesh.patch_faces(0).len(), 12 * N * N);
        assert!(
            mesh.cell_volumes()
                .iter()
                .all(|(v, _)| (v - 1.0).abs() < 1e-12)
        );
    }

    /// Keep rule (SW-18). Invariant: rings are one face when they have the
    /// same vertices, whatever the winding, the start or the order, and
    /// only then; a third ring of a face and a ring that is left out get
    /// no partner.
    ///
    /// Broken by: a code that depends on the order of the vertices,
    /// vertices compared as a cycle only, two rings with one lowest vertex
    /// taken for one face, a left-out ring that is still matched. In a
    /// mesh any of these is an error about some cell far away.
    #[test]
    fn rings_with_the_same_vertices_find_each_other() {
        let mut rings = Rings::default();
        for cell in [
            vec![vec![7, 2, 5, 3], vec![2, 3, 9], vec![2, 8, 9]],
            vec![vec![2, 7, 5, 3], vec![9, 3, 2], vec![9, 8, 2]],
            vec![vec![2, 3, 9], vec![2, 3, 5]],
        ] {
            for ring in cell {
                rings.push(ring).unwrap();
            }
            rings.end_cell().unwrap();
        }
        rings.drop_rings(vec![5]);
        assert_eq!(rings.live(1).collect::<Vec<_>>(), vec![3, 4]);
        let partners = rings.partners(10).unwrap();
        assert_eq!(partners.0, vec![1, 1, NONE, 0, 0, NONE, NONE, NONE]);
        let left: Vec<_> = rings.unmatched(&partners).collect();
        assert_eq!(left, vec![(0, 2), (2, 6), (2, 7)]);
        assert!(same_set(&[1, 1, 2], &[1, 2, 1]));
        assert!(!same_set(&[1, 1, 2], &[2, 2, 1]));
    }

    /// Keep rule (SW-18). Invariant: a number that does not fit the block
    /// is refused by name, not cut off to another vertex.
    ///
    /// Broken by: `as u32` in place of the check. No mesh of a test comes
    /// near four thousand million points.
    #[test]
    fn a_vertex_beyond_the_block_is_refused() {
        let mut rings = Rings::default();
        assert!(rings.push([0, 1, NONE as usize - 1]).is_ok());
        let error = rings.push([0, 1, NONE as usize]).unwrap_err();
        assert!(error.0.contains("4,294,967,294"), "{error}");
        assert!(rings.push([0, 1, (1 << 32) + 5]).is_err());
    }
}
