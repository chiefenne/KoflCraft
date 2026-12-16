//! Block topologies of a plane section and their grids.
//!
//! A topology is a set of vertices and of quadrilateral blocks between
//! them (corners counter-clockwise). Every block edge is straight and
//! carries a cell count and a spacing law; opposite edges of a block have
//! the same count, and an edge without its own entry takes the count of
//! the opposite edge (uniform spacing). Blocks that share an edge share its
//! nodes, so the grid is point-matched (conforming). Boundary edges belong
//! to named patches (the boundaries of the mesh).
//!
//! The grid of a topology at any position of its vertices is its
//! transfinite interpolation (TFI, Gordon and Hall 1973): the nodes of an
//! edge lie on it at fixed fractions of its length (those of the spacing
//! law at the reference positions), and the nodes inside a block follow
//! the Coons patch of its four edges, with the parameters of a node taken
//! where the two grid lines through it cross (so opposite edges may have
//! different spacings). Moving vertices (a valve plate) give a new TFI grid
//! at every step; [`crate::plane`] smooths it.

use std::collections::HashMap;

/// A point of the plane (m).
pub type P2 = [f64; 2];

/// How the nodes of an edge are spaced.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Spacing {
    /// Equal cells.
    Uniform,
    /// The first and the last cell lengths (m, at the reference positions
    /// of the vertices; from the edge's first vertex to its second). The
    /// cells grow by one ratio g from each given end, the smaller of the
    /// two sequences wins in every cell, and g is what makes them fill the
    /// edge: two-sided geometric growth, no neighbour ratio above g.
    Ends {
        first: Option<f64>,
        last: Option<f64>,
    },
}

/// The cells of one edge.
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeSpec {
    pub a: usize,
    pub b: usize,
    pub cells: usize,
    pub spacing: Spacing,
}

/// A named boundary: block edges, as vertex pairs.
#[derive(Clone, Debug, PartialEq)]
pub struct Patch {
    pub name: String,
    pub edges: Vec<[usize; 2]>,
}

/// A block topology of a plane section.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Topology {
    /// Reference positions of the vertices (m).
    pub vertices: Vec<P2>,
    /// Blocks: four vertices, counter-clockwise.
    pub blocks: Vec<[usize; 4]>,
    /// Edge counts and spacings (the others follow from opposite edges).
    pub edges: Vec<EdgeSpec>,
    pub patches: Vec<Patch>,
    /// Boundary edges whose nodes may slide along them.
    pub sliding: Vec<[usize; 2]>,
    /// Edges whose nodes stay where the TFI puts them (a seal line).
    pub held: Vec<[usize; 2]>,
}

/// A boundary face of the grid (a segment).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundaryFace {
    /// Its two nodes, in the direction that keeps the cell on the left.
    pub nodes: [usize; 2],
    /// The cell it bounds.
    pub quad: usize,
    /// The patch.
    pub patch: usize,
    /// The topology edge it lies on.
    pub edge: usize,
}

/// The grid of a topology: nodes, cells, boundary faces, and where each
/// lies in the blocks.
#[derive(Clone, Debug, PartialEq)]
pub struct Grid {
    /// Reference vertex positions.
    pub vertices: Vec<P2>,
    /// Count of nodes (vertices first, then edge nodes, then block nodes).
    pub nodes: usize,
    /// Cells, counter-clockwise, block by block, i fastest.
    pub quads: Vec<[usize; 4]>,
    /// The block of each cell.
    pub quad_block: Vec<usize>,
    pub boundary: Vec<BoundaryFace>,
    pub patch_names: Vec<String>,
    /// Edges (vertex pairs, as the grid orders them) with their nodes from
    /// `a` to `b` and the fractions of the length at them.
    pub edges: Vec<[usize; 2]>,
    edge_nodes: Vec<Vec<usize>>,
    edge_fraction: Vec<Vec<f64>>,
    blocks: Vec<[usize; 4]>,
    block_dims: Vec<[usize; 2]>,
    block_nodes: Vec<Vec<usize>>,
    /// Per node: on a sliding edge, on a held edge.
    pub on_sliding: Vec<bool>,
    pub on_held: Vec<bool>,
    /// Per edge: sliding.
    pub edge_sliding: Vec<bool>,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn len(a: P2) -> f64 {
    a[0].hypot(a[1])
}

/// The fractions 0 = t₀ < … < t_n = 1 of an edge of `length` with `cells`
/// cells and the spacing law `spacing`.
pub fn fractions(cells: usize, length: f64, spacing: Spacing) -> Result<Vec<f64>, String> {
    if cells == 0 {
        return Err("an edge needs at least one cell".into());
    }
    if !(length > 0.0 && length.is_finite()) {
        return Err(format!("an edge has the length {length}"));
    }
    let (first, last) = match spacing {
        Spacing::Uniform
        | Spacing::Ends {
            first: None,
            last: None,
        } => {
            return Ok((0..=cells).map(|k| k as f64 / cells as f64).collect());
        }
        Spacing::Ends { first, last } => (first, last),
    };
    for h in [first, last].into_iter().flatten() {
        if !(h > 0.0 && h.is_finite()) {
            return Err(format!("a cell length of an edge is {h}"));
        }
    }
    let n = cells;
    let sizes = |lg: f64| -> Vec<f64> {
        (0..n)
            .map(|k| {
                let a = first.map_or(f64::INFINITY, |h| h * (lg * k as f64).exp());
                let b = last.map_or(f64::INFINITY, |h| h * (lg * (n - 1 - k) as f64).exp());
                a.min(b)
            })
            .collect()
    };
    let total = |lg: f64| sizes(lg).iter().sum::<f64>();
    // the sum grows with g: bisection on ln g; with both ends given the
    // cells grow from both (g ≥ 1), else a shrinking sequence would take
    // the ends from the other side
    let both = first.is_some() && last.is_some();
    let (mut lo, mut hi) = (if both { 0.0 } else { -6.0f64 }, 6.0f64);
    if total(lo) > length || total(hi) < length {
        return Err(format!(
            "{n} cells of first length {first:?} and last length {last:?} cannot fill an edge of {length} m with a growth ratio between {:.4} and {:.1}",
            lo.exp(),
            hi.exp()
        ));
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if total(mid) < length {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let s = sizes(0.5 * (lo + hi));
    let sum: f64 = s.iter().sum();
    let mut t = Vec::with_capacity(n + 1);
    let mut acc = 0.0;
    t.push(0.0);
    for h in &s[..n - 1] {
        acc += h;
        t.push(acc / sum);
    }
    t.push(1.0);
    Ok(t)
}

impl Grid {
    /// The grid of `topology`.
    pub fn build(t: &Topology) -> Result<Grid, String> {
        let nv = t.vertices.len();
        if t.vertices.iter().flatten().any(|x| !x.is_finite()) {
            return Err("a vertex is not finite".into());
        }
        // edges of the blocks
        let mut index: HashMap<(usize, usize), usize> = HashMap::new();
        let mut edges: Vec<[usize; 2]> = Vec::new();
        let mut users: Vec<Vec<usize>> = Vec::new();
        for (bi, b) in t.blocks.iter().enumerate() {
            if b.iter().any(|&v| v >= nv) {
                return Err(format!("block {bi} names a vertex that does not exist"));
            }
            for k in 0..4 {
                for l in k + 1..4 {
                    if b[k] == b[l] {
                        return Err(format!("block {bi} names vertex {} twice", b[k]));
                    }
                }
            }
            let p: Vec<P2> = b.iter().map(|&v| t.vertices[v]).collect();
            let area: f64 = (0..4)
                .map(|k| {
                    let (a, c) = (p[k], p[(k + 1) % 4]);
                    a[0] * c[1] - c[0] * a[1]
                })
                .sum();
            if area <= 0.0 {
                return Err(format!(
                    "block {bi} ({b:?}) is not counter-clockwise (signed area {:.3e} m²)",
                    0.5 * area
                ));
            }
            for k in 0..4 {
                let (a, c) = (b[k], b[(k + 1) % 4]);
                let e = *index.entry(key(a, c)).or_insert_with(|| {
                    edges.push([a, c]);
                    users.push(Vec::new());
                    edges.len() - 1
                });
                users[e].push(bi);
            }
        }
        for (e, u) in users.iter().enumerate() {
            if u.len() > 2 {
                return Err(format!(
                    "edge {:?} is shared by {} blocks",
                    edges[e],
                    u.len()
                ));
            }
        }
        // counts and spacings
        let ne = edges.len();
        let mut cells: Vec<Option<usize>> = vec![None; ne];
        let mut spacing = vec![Spacing::Uniform; ne];
        for s in &t.edges {
            let Some(&e) = index.get(&key(s.a, s.b)) else {
                return Err(format!("edge {} {} is no block edge", s.a, s.b));
            };
            if cells[e].is_some() {
                return Err(format!("edge {} {} is given twice", s.a, s.b));
            }
            cells[e] = Some(s.cells);
            // spacing from the grid's a to b
            spacing[e] = if edges[e][0] == s.a {
                s.spacing
            } else {
                match s.spacing {
                    Spacing::Ends { first, last } => Spacing::Ends {
                        first: last,
                        last: first,
                    },
                    u => u,
                }
            };
        }
        let block_edge = |b: &[usize; 4], k: usize| index[&key(b[k], b[(k + 1) % 4])];
        loop {
            let mut changed = false;
            for (bi, b) in t.blocks.iter().enumerate() {
                for (p, q) in [(0, 2), (1, 3)] {
                    let (ep, eq) = (block_edge(b, p), block_edge(b, q));
                    match (cells[ep], cells[eq]) {
                        (Some(x), None) => {
                            cells[eq] = Some(x);
                            changed = true;
                        }
                        (None, Some(x)) => {
                            cells[ep] = Some(x);
                            changed = true;
                        }
                        (Some(x), Some(y)) if x != y => {
                            return Err(format!(
                                "block {bi}: opposite edges {:?} and {:?} have {x} and {y} cells",
                                edges[ep], edges[eq]
                            ));
                        }
                        _ => {}
                    }
                }
            }
            if !changed {
                break;
            }
        }
        let mut fraction = Vec::with_capacity(ne);
        for e in 0..ne {
            let Some(n) = cells[e] else {
                return Err(format!(
                    "edge {:?} has no cell count, and no opposite edge gives one",
                    edges[e]
                ));
            };
            let [a, b] = edges[e];
            let l = len(sub(t.vertices[b], t.vertices[a]));
            fraction.push(fractions(n, l, spacing[e]).map_err(|m| format!("edge {a} {b}: {m}"))?);
        }
        // nodes: vertices, edge nodes, block nodes
        let mut next = nv;
        let mut edge_nodes = Vec::with_capacity(ne);
        for (e, f) in fraction.iter().enumerate() {
            let n = f.len() - 1;
            let mut v = Vec::with_capacity(n + 1);
            v.push(edges[e][0]);
            for _ in 1..n {
                v.push(next);
                next += 1;
            }
            v.push(edges[e][1]);
            edge_nodes.push(v);
        }
        let mut block_dims = Vec::new();
        let mut block_nodes = Vec::new();
        let mut quads = Vec::new();
        let mut quad_block = Vec::new();
        for (bi, b) in t.blocks.iter().enumerate() {
            let ni = fraction[block_edge(b, 0)].len() - 1;
            let nj = fraction[block_edge(b, 3)].len() - 1;
            let mut ids = vec![usize::MAX; (ni + 1) * (nj + 1)];
            // the node at step k from vertex `from` along the edge k of b
            let along = |side: usize, from: usize, k: usize| {
                let e = block_edge(b, side);
                let v = &edge_nodes[e];
                if edges[e][0] == from {
                    v[k]
                } else {
                    v[v.len() - 1 - k]
                }
            };
            for i in 0..=ni {
                ids[i] = along(0, b[0], i);
                ids[i + nj * (ni + 1)] = along(2, b[3], i);
            }
            for j in 0..=nj {
                ids[j * (ni + 1)] = along(3, b[0], j);
                ids[ni + j * (ni + 1)] = along(1, b[1], j);
            }
            for j in 1..nj {
                for i in 1..ni {
                    ids[i + j * (ni + 1)] = next;
                    next += 1;
                }
            }
            for j in 0..nj {
                for i in 0..ni {
                    let n = |i: usize, j: usize| ids[i + j * (ni + 1)];
                    quads.push([n(i, j), n(i + 1, j), n(i + 1, j + 1), n(i, j + 1)]);
                    quad_block.push(bi);
                }
            }
            block_dims.push([ni, nj]);
            block_nodes.push(ids);
        }
        // patches and boundary faces
        let mut patch_of: Vec<Option<usize>> = vec![None; ne];
        for (pi, p) in t.patches.iter().enumerate() {
            for &[a, b] in &p.edges {
                let Some(&e) = index.get(&key(a, b)) else {
                    return Err(format!("patch {}: {a} {b} is no block edge", p.name));
                };
                if users[e].len() != 1 {
                    return Err(format!(
                        "patch {}: edge {a} {b} is inside the domain",
                        p.name
                    ));
                }
                if patch_of[e].is_some() {
                    return Err(format!("edge {a} {b} is in two patches"));
                }
                patch_of[e] = Some(pi);
            }
        }
        let mut boundary = Vec::new();
        for (e, u) in users.iter().enumerate() {
            if u.len() != 1 {
                continue;
            }
            let Some(patch) = patch_of[e] else {
                return Err(format!("boundary edge {:?} is in no patch", edges[e]));
            };
            let bi = u[0];
            let b = &t.blocks[bi];
            let side = (0..4)
                .find(|&k| block_edge(b, k) == e)
                .ok_or("a block lost its edge")?;
            let [ni, nj] = block_dims[bi];
            let ids = &block_nodes[bi];
            let n = |i: usize, j: usize| ids[i + j * (ni + 1)];
            let base: usize = block_dims[..bi].iter().map(|d| d[0] * d[1]).sum();
            let q = |i: usize, j: usize| base + i + j * ni;
            // counter-clockwise around the block: the cell is on the left
            match side {
                0 => (0..ni).for_each(|i| {
                    boundary.push(BoundaryFace {
                        nodes: [n(i, 0), n(i + 1, 0)],
                        quad: q(i, 0),
                        patch,
                        edge: e,
                    })
                }),
                1 => (0..nj).for_each(|j| {
                    boundary.push(BoundaryFace {
                        nodes: [n(ni, j), n(ni, j + 1)],
                        quad: q(ni - 1, j),
                        patch,
                        edge: e,
                    })
                }),
                2 => (0..ni).for_each(|i| {
                    boundary.push(BoundaryFace {
                        nodes: [n(i + 1, nj), n(i, nj)],
                        quad: q(i, nj - 1),
                        patch,
                        edge: e,
                    })
                }),
                _ => (0..nj).for_each(|j| {
                    boundary.push(BoundaryFace {
                        nodes: [n(0, j + 1), n(0, j)],
                        quad: q(0, j),
                        patch,
                        edge: e,
                    })
                }),
            }
        }
        let mut on_sliding = vec![false; next];
        let mut on_held = vec![false; next];
        let mut edge_sliding = vec![false; ne];
        for &[a, b] in &t.sliding {
            let Some(&e) = index.get(&key(a, b)) else {
                return Err(format!("sliding edge {a} {b} is no block edge"));
            };
            if users[e].len() != 1 {
                return Err(format!("sliding edge {a} {b} is inside the domain"));
            }
            edge_sliding[e] = true;
            edge_nodes[e].iter().for_each(|&v| on_sliding[v] = true);
        }
        for &[a, b] in &t.held {
            let Some(&e) = index.get(&key(a, b)) else {
                return Err(format!("held edge {a} {b} is no block edge"));
            };
            edge_nodes[e].iter().for_each(|&v| on_held[v] = true);
        }
        Ok(Grid {
            vertices: t.vertices.clone(),
            nodes: next,
            quads,
            quad_block,
            boundary,
            patch_names: t.patches.iter().map(|p| p.name.clone()).collect(),
            edges,
            edge_nodes,
            edge_fraction: fraction,
            blocks: t.blocks.clone(),
            block_dims,
            block_nodes,
            on_sliding,
            on_held,
            edge_sliding,
        })
    }

    /// The cells of each block, as (cells along i, cells along j).
    pub fn block_dims(&self) -> &[[usize; 2]] {
        &self.block_dims
    }

    /// The nodes of edge `e` from its first vertex to its second.
    pub fn edge_nodes(&self, e: usize) -> &[usize] {
        &self.edge_nodes[e]
    }

    /// The TFI grid with the vertices at `v`.
    pub fn tfi(&self, v: &[P2]) -> Vec<P2> {
        let mut x = vec![[0.0; 2]; self.nodes];
        for (i, p) in v.iter().enumerate() {
            x[i] = *p;
        }
        for (e, nodes) in self.edge_nodes.iter().enumerate() {
            let [a, b] = self.edges[e];
            let d = sub(v[b], v[a]);
            let f = &self.edge_fraction[e];
            for k in 1..nodes.len() - 1 {
                x[nodes[k]] = [v[a][0] + f[k] * d[0], v[a][1] + f[k] * d[1]];
            }
        }
        for (bi, ids) in self.block_nodes.iter().enumerate() {
            let [ni, nj] = self.block_dims[bi];
            let b = self.blocks[bi];
            // the fractions of the four sides at their nodes
            let side = |k: usize, from: usize| -> Vec<f64> {
                let e = self
                    .edges
                    .iter()
                    .position(|&[p, q]| key(p, q) == key(b[k], b[(k + 1) % 4]))
                    .unwrap_or(0);
                let f = &self.edge_fraction[e];
                if self.edges[e][0] == from {
                    f.clone()
                } else {
                    f.iter().rev().map(|t| 1.0 - t).collect()
                }
            };
            let s_bottom = side(0, b[0]);
            let s_top = side(2, b[3]);
            let s_left = side(3, b[0]);
            let s_right = side(1, b[1]);
            let n = |i: usize, j: usize| ids[i + j * (ni + 1)];
            let (p00, p10, p11, p01) = (v[b[0]], v[b[1]], v[b[2]], v[b[3]]);
            for j in 1..nj {
                for i in 1..ni {
                    let (sb, st) = (s_bottom[i], s_top[i]);
                    let (tl, tr) = (s_left[j], s_right[j]);
                    // where the line from bottom to top through i crosses
                    // the line from left to right through j
                    let den = 1.0 - (st - sb) * (tr - tl);
                    let xi = (sb + tl * (st - sb)) / den;
                    let eta = (tl + sb * (tr - tl)) / den;
                    let (bt, tp, lf, rt) = (x[n(i, 0)], x[n(i, nj)], x[n(0, j)], x[n(ni, j)]);
                    let mut p = [0.0; 2];
                    for c in 0..2 {
                        p[c] = (1.0 - eta) * bt[c] + eta * tp[c] + (1.0 - xi) * lf[c] + xi * rt[c]
                            - ((1.0 - xi) * (1.0 - eta) * p00[c]
                                + xi * (1.0 - eta) * p10[c]
                                + xi * eta * p11[c]
                                + (1.0 - xi) * eta * p01[c]);
                    }
                    x[n(i, j)] = p;
                }
            }
        }
        x
    }

    /// The TFI grid at the reference positions.
    pub fn reference(&self) -> Vec<P2> {
        self.tfi(&self.vertices)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_blocks() -> Topology {
        //  3 --- 4 --- 5
        //  |  0  |  1  |
        //  0 --- 1 --- 2
        Topology {
            vertices: vec![
                [0.0, 0.0],
                [1.0, 0.0],
                [3.0, 0.0],
                [0.0, 1.0],
                [1.0, 1.0],
                [3.0, 1.0],
            ],
            blocks: vec![[0, 1, 4, 3], [1, 2, 5, 4]],
            edges: vec![
                EdgeSpec {
                    a: 0,
                    b: 1,
                    cells: 4,
                    spacing: Spacing::Uniform,
                },
                EdgeSpec {
                    a: 1,
                    b: 2,
                    cells: 6,
                    spacing: Spacing::Ends {
                        first: Some(0.1),
                        last: None,
                    },
                },
                EdgeSpec {
                    a: 0,
                    b: 3,
                    cells: 5,
                    spacing: Spacing::Ends {
                        first: Some(0.05),
                        last: Some(0.05),
                    },
                },
            ],
            patches: vec![
                Patch {
                    name: "bottom".into(),
                    edges: vec![[0, 1], [1, 2]],
                },
                Patch {
                    name: "top".into(),
                    edges: vec![[3, 4], [4, 5]],
                },
                Patch {
                    name: "sides".into(),
                    edges: vec![[0, 3], [2, 5]],
                },
            ],
            sliding: vec![[0, 1], [1, 2]],
            held: vec![],
        }
    }

    /// Invariant: the spacing law gives the asked end cells and fills the
    /// edge with one growth ratio. A wrong bisection bracket or an
    /// unnormalised sum moves the ends.
    #[test]
    fn spacing_hits_both_ends() {
        let t = fractions(
            20,
            2.0,
            Spacing::Ends {
                first: Some(0.01),
                last: Some(0.05),
            },
        )
        .unwrap();
        assert_eq!(t.len(), 21);
        assert!((t[1] * 2.0 - 0.01).abs() < 1e-9, "{}", t[1] * 2.0);
        assert!(((1.0 - t[19]) * 2.0 - 0.05).abs() < 1e-9);
        assert!(t.windows(2).all(|w| w[1] > w[0]));
        let h: Vec<f64> = t.windows(2).map(|w| w[1] - w[0]).collect();
        let g = h
            .windows(2)
            .map(|w| (w[1] / w[0]).max(w[0] / w[1]))
            .fold(0.0, f64::max);
        assert!(g < 1.4, "{g}");
        assert!(
            fractions(
                3,
                1.0,
                Spacing::Ends {
                    first: Some(0.5),
                    last: Some(0.5)
                }
            )
            .is_err()
        );
    }

    /// Invariant: blocks that share an edge share its nodes, counts pass
    /// to opposite edges, and the TFI of a rectangle is the tensor grid of
    /// its edge spacings. A wrong node table breaks the shared column.
    #[test]
    fn grid_is_point_matched_and_tfi_is_exact_on_rectangles() {
        let t = two_blocks();
        let g = Grid::build(&t).unwrap();
        assert_eq!(g.quads.len(), 4 * 5 + 6 * 5);
        assert_eq!(g.nodes, 11 * 6);
        let x = g.reference();
        // every cell counter-clockwise and of positive area
        for q in &g.quads {
            let a: f64 = (0..4)
                .map(|k| {
                    let (p, r) = (x[q[k]], x[q[(k + 1) % 4]]);
                    p[0] * r[1] - r[0] * p[1]
                })
                .sum();
            assert!(a > 0.0);
        }
        // the first cell at x = 1 of block 1 is 0.1 wide
        let b1 = g.block_nodes[1][1];
        assert!((x[b1][0] - 1.1).abs() < 1e-9, "{:?}", x[b1]);
        // boundary length per patch
        let mut l = [0.0; 3];
        for f in &g.boundary {
            l[f.patch] += len(sub(x[f.nodes[1]], x[f.nodes[0]]));
        }
        assert!(
            (l[0] - 3.0).abs() < 1e-12 && (l[1] - 3.0).abs() < 1e-12 && (l[2] - 2.0).abs() < 1e-12
        );
        // each interior face is used by two cells in opposite directions
        let mut seen: HashMap<(usize, usize), i32> = HashMap::new();
        for q in &g.quads {
            for k in 0..4 {
                *seen.entry((q[k], q[(k + 1) % 4])).or_default() += 1;
            }
        }
        for f in &g.boundary {
            assert_eq!(seen.get(&(f.nodes[0], f.nodes[1])), Some(&1));
            assert!(!seen.contains_key(&(f.nodes[1], f.nodes[0])));
        }
        let open = seen
            .keys()
            .filter(|(a, b)| !seen.contains_key(&(*b, *a)))
            .count();
        assert_eq!(open, g.boundary.len());
    }

    /// Invariant: two given counts on opposite edges that differ are an
    /// error, not a grid with hanging nodes.
    #[test]
    fn opposite_counts_must_match() {
        let mut t = two_blocks();
        t.edges.push(EdgeSpec {
            a: 3,
            b: 4,
            cells: 3,
            spacing: Spacing::Uniform,
        });
        assert!(Grid::build(&t).unwrap_err().contains("opposite edges"));
    }
}
