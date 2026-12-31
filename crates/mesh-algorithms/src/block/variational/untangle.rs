//! Unfold the few places of a grid that have folded cells, before (or
//! without) smoothing all of it.
//!
//! A block grid of millions of cells often folds in a handful of strongly
//! skewed blocks only. The energy of the smoother (its module) unfolds
//! them, but over the whole grid every step costs seconds. Here only the
//! nodes within a few cells of a folded corner move, by the same energy
//! over the cells they belong to, with everything else held: the local
//! repair of a mesh by solving small patches of it with a fixed rim, as
//! Freitag and Plassmann do for single nodes (*Local optimization-based
//! simplicial mesh untangling and improvement*, Int. J. Numer. Meth. Engng
//! 49, 2000). A patch that stays folded is tried again with a wider rim.
//! Nodes on the boundary slide as they do in the smoother; nodes tied to
//! others (rings of a revolution, periodic pairs) stay.

use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};

use block_smoother::lbfgs::{Limits, minimise};
use mesh_core::block::corner_slot;
use mesh_core::geometry::Vec3;

use super::super::attach::{AttachOptions, attach, only_planes};
use super::super::grid::BlockGrid;
use super::super::{corner_edges, slot_corner};
use super::{
    Corner, Problem, VariationalOptions, corners_of, freedoms, offsets, tie_rings, tie_twins,
};
use crate::tangle::{Shell, tangled};

/// The rounds: how many cells around a folded one move, and whether nodes
/// on curved walls slide. The walls stay as they are as long as that is
/// enough.
const ROUNDS: [(usize, bool); 5] = [(2, false), (4, false), (2, true), (4, true), (8, true)];
/// Descent steps for one patch, all outer steps together.
const STEPS: usize = 4000;
/// A patch is done when every corner has this det J against its target. A
/// cell can still be tangled then: the patch goes on to the next value.
const OPEN: [f64; 3] = [1e-3, 0.05, 0.2];
/// Descent steps per value of ε.
const INNER: usize = 50;

/// What [`untangle`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Untangled {
    /// Cells with a folded corner before and after.
    pub folded_before: usize,
    pub folded_after: usize,
    /// Patches solved, over all rounds.
    pub patches: usize,
    /// Nodes that moved and the farthest move.
    pub moved: usize,
    pub farthest: f64,
}

fn folded(p: &[Vec3; 8]) -> bool {
    (0..8).any(|slot| {
        let e = corner_edges(p, slot);
        let det = e[0].cross(e[1]).dot(e[2]);
        det.is_nan() || det <= 0.0
    })
}

/// The faces of a cell, outward, by its slots.
fn rings() -> [[usize; 4]; 6] {
    let at = corner_slot;
    [
        [at(0, 0, 0), at(0, 0, 1), at(0, 1, 1), at(0, 1, 0)],
        [at(1, 0, 0), at(1, 1, 0), at(1, 1, 1), at(1, 0, 1)],
        [at(0, 0, 0), at(1, 0, 0), at(1, 0, 1), at(0, 0, 1)],
        [at(0, 1, 0), at(0, 1, 1), at(1, 1, 1), at(1, 1, 0)],
        [at(0, 0, 0), at(0, 1, 0), at(1, 1, 0), at(1, 0, 0)],
        [at(0, 0, 1), at(1, 0, 1), at(1, 1, 1), at(0, 1, 1)],
    ]
}

/// Whether the cell has a folded corner, or two of its warped faces pass
/// through each other though no corner is folded ([`tangled`]): the
/// hand-off refuses both.
fn broken(p: &[Vec3; 8], rings: &[[usize; 4]; 6], shell: &mut Shell) -> bool {
    folded(p) || {
        let centre = p.iter().fold(Vec3::ZERO, |s, &q| s + q) / 8.0;
        tangled(shell, p, rings.iter().map(<[usize; 4]>::as_slice), centre)
    }
}

/// The cells to repair ([`broken`]).
fn broken_cells(grid: &BlockGrid) -> Vec<usize> {
    let (rings, mut shell) = (rings(), Shell::default());
    (0..grid.hexes.len())
        .filter(|&c| broken(&grid.hexes[c].map(|v| grid.points[v]), &rings, &mut shell))
        .collect()
}

/// Sweeps of [`even_targets`].
const EVEN: usize = 20;

/// The energy aims at the edge lengths of the grid it starts from. Those of
/// folded cells are no aim, so every edge takes the mean (of the logarithms)
/// of the edges opposite to it in its cells, over a few cells.
fn even_targets(hexes: &[[usize; 8]], corners: &mut [Corner]) {
    // the edges of a cell, axis after axis, by the slots of their ends
    let ends: Vec<[usize; 2]> = (0..3)
        .flat_map(|axis| {
            (0..8)
                .filter(move |&s| slot_corner(s)[axis] == 0)
                .map(move |s| {
                    let mut o = slot_corner(s);
                    o[axis] = 1;
                    [s, corner_slot(o[0], o[1], o[2])]
                })
        })
        .collect();
    let mut number: HashMap<(usize, usize), usize> = HashMap::new();
    let of: Vec<[usize; 12]> = hexes
        .iter()
        .map(|h| {
            std::array::from_fn(|k| {
                let [a, b] = ends[k].map(|s| h[s]);
                let next = number.len();
                *number.entry((a.min(b), a.max(b))).or_insert(next)
            })
        })
        .collect();
    let edge = |c: &Corner, axis: usize| {
        let (a, b) = (c.node, c.nb[axis]);
        number[&(a.min(b), a.max(b))]
    };
    let mut length = vec![0.0; number.len()];
    for c in corners.iter() {
        for axis in 0..3 {
            length[edge(c, axis)] = -c.inv_h[axis].ln();
        }
    }
    for _ in 0..EVEN {
        let mut sum = vec![(0.0, 0.0); length.len()];
        for e in &of {
            for axis in e.chunks(4) {
                let mean = axis.iter().map(|&k| length[k]).sum::<f64>() / 4.0;
                for &k in axis {
                    sum[k].0 += mean;
                    sum[k].1 += 1.0;
                }
            }
        }
        for (l, (s, n)) in length.iter_mut().zip(sum) {
            *l = s / n;
        }
    }
    for c in corners.iter_mut() {
        for axis in 0..3 {
            c.inv_h[axis] = (-length[edge(c, axis)]).exp();
        }
    }
}

/// Whether a cell of the grid is folded or tangled.
pub fn has_folds(grid: &BlockGrid) -> bool {
    let (rings, mut shell) = (rings(), Shell::default());
    grid.hexes
        .iter()
        .any(|h| broken(&h.map(|v| grid.points[v]), &rings, &mut shell))
}

/// Unfold the grid in place where cells are folded. The nodes far from
/// folded cells keep their bits; a grid without folded cells is left as it
/// is.
pub fn untangle(grid: &mut BlockGrid, options: &VariationalOptions) -> Result<Untangled, String> {
    let mut bad = broken_cells(grid);
    let mut out = Untangled {
        folded_before: bad.len(),
        folded_after: bad.len(),
        ..Untangled::default()
    };
    if bad.is_empty() {
        return Ok(out);
    }
    let start = grid.points.clone();
    let threads = match options.threads {
        0 => std::thread::available_parallelism().map_or(1, usize::from),
        t => t,
    };
    // the cells at each node
    let mut first = vec![0usize; grid.points.len() + 1];
    for v in grid.hexes.iter().flatten() {
        first[v + 1] += 1;
    }
    for v in 0..grid.points.len() {
        first[v + 1] += first[v];
    }
    let mut at_node = vec![0usize; first[grid.points.len()]];
    let mut next = first.clone();
    for (c, h) in grid.hexes.iter().enumerate() {
        for &v in h {
            at_node[next[v]] = c;
            next[v] += 1;
        }
    }
    let around = |v: usize| &at_node[first[v]..first[v + 1]];

    // where the nodes may go, with the curved walls held or sliding
    let ways = |grid: &BlockGrid, slide: bool| {
        let slide = slide && options.slide_curved;
        let att = attach(
            grid,
            &AttachOptions {
                sliding_patches: options.sliding_patches.clone(),
                all_planar: options.slide_planar,
                curved: slide,
                fine: if slide {
                    options.fine_faces.clone()
                } else {
                    Vec::new()
                },
                revolutions: options.revolutions.clone(),
            },
        );
        let mut freedom = freedoms(grid, &att);
        let (mut ties, _) = tie_rings(&mut freedom, &grid.points, &options.revolutions);
        ties.extend(tie_twins(&mut freedom, &ties, &options.twins).0);
        for v in ties.iter().flat_map(|t| &t.nodes) {
            freedom[*v] = super::Freedom::Fixed;
        }
        (att, freedom)
    };
    let mut now = None;
    for (reach, slide) in ROUNDS {
        let (_, (att, freedom)) = match now.take() {
            Some((s, w)) if s == slide => now.insert((s, w)),
            _ => now.insert((slide, ways(grid, slide))),
        };
        // the cells within `reach` cells of a folded one
        let mut near: HashMap<usize, bool> = bad.iter().map(|&c| (c, false)).collect();
        let mut front = bad.clone();
        for _ in 0..reach {
            let mut wider = Vec::new();
            for &c in &front {
                for &v in &grid.hexes[c] {
                    for &d in around(v) {
                        if let std::collections::hash_map::Entry::Vacant(e) = near.entry(d) {
                            e.insert(false);
                            wider.push(d);
                        }
                    }
                }
            }
            front = wider;
        }
        // its connected pieces, in the order of their first folded cell
        let mut patches: Vec<Vec<usize>> = Vec::new();
        for &c in &bad {
            if near.insert(c, true) == Some(true) {
                continue;
            }
            let mut patch = vec![c];
            let mut k = 0;
            while k < patch.len() {
                for &v in &grid.hexes[patch[k]] {
                    for &d in around(v) {
                        if let Some(seen) = near.get_mut(&d)
                            && !*seen
                        {
                            *seen = true;
                            patch.push(d);
                        }
                    }
                }
                k += 1;
            }
            patch.sort_unstable();
            patches.push(patch);
        }
        out.patches += patches.len();
        // the patches share no node, so each is solved on its own
        let (points, here) = (&grid.points, &*grid);
        let within = threads.div_ceil(patches.len().min(threads).max(1));
        let solve = |patch: &Vec<usize>| -> Result<Vec<(usize, Vec3)>, String> {
            let mut names: Vec<usize> = patch.iter().flat_map(|&c| here.hexes[c]).collect();
            names.sort_unstable();
            names.dedup();
            let place: HashMap<usize, usize> =
                names.iter().enumerate().map(|(k, &v)| (v, k)).collect();
            // the rim stays: nodes with a cell outside the patch
            let held = |v: usize| around(v).iter().any(|c| patch.binary_search(c).is_err());
            let free: Vec<super::Freedom> = names
                .iter()
                .map(|&v| {
                    if held(v) {
                        super::Freedom::Fixed
                    } else {
                        freedom[v]
                    }
                })
                .collect();
            let (offset, dofs, tie_of) = offsets(&free, &[]);
            if dofs == 0 {
                return Ok(Vec::new());
            }
            let hexes: Vec<[usize; 8]> = patch
                .iter()
                .map(|&c| here.hexes[c].map(|v| place[&v]))
                .collect();
            let x0: Vec<Vec3> = names.iter().map(|&v| points[v]).collect();
            let mut corners = corners_of(&hexes, &x0);
            even_targets(&hexes, &mut corners);
            if corners
                .iter()
                .any(|c| c.inv_h.iter().any(|h| !h.is_finite()))
            {
                return Ok(Vec::new());
            }
            let mut scale = vec![f64::INFINITY; names.len()];
            let mut hmin = f64::INFINITY;
            for c in &corners {
                let h = c.inv_h.iter().fold(0.0f64, |a, &b| a.max(b)).recip();
                scale[c.node] = scale[c.node].min(h);
                hmin = hmin.min(h);
            }
            let curved: Vec<usize> = (0..names.len())
                .filter(|&k| free[k].dofs() > 0 && !only_planes(att, names[k]))
                .collect();
            let count = |x: &[Vec3]| {
                let (rings, mut shell) = (rings(), Shell::default());
                hexes
                    .iter()
                    .filter(|h| broken(&h.map(|k| x[k]), &rings, &mut shell))
                    .count()
            };
            let before = count(&x0);
            let mut problem = Problem {
                x0,
                names: Some(&names),
                freedom: free,
                offset,
                dofs,
                ties: Vec::new(),
                tie_of,
                corners: &corners,
                walls: Vec::new(),
                att,
                curved,
                hints: Vec::new(),
                scale,
                wall_quads: &[],
                lambda: options.lambda,
                wall_weight: 0.0,
                spacing_weight: 0.0,
                threads: within.min(corners.len() / super::CORNERS_PER_THREAD + 1),
            };
            problem.take_hints();
            let mut best = (before, Vec::new());
            for open in OPEN {
                let limits = Limits {
                    max_iterations: STEPS,
                    inner_iterations: INNER,
                    tolerance: 1e-2,
                    unfold: Some(open),
                };
                let done = minimise(
                    &mut problem,
                    dofs,
                    &vec![1.0; dofs],
                    hmin,
                    &limits,
                    &mut |_| {},
                );
                let x = problem.positions(&done.u);
                let left = count(&x);
                let (_, _, det) = problem.evaluate(&done.u, 0.0);
                if done.energy_after.is_finite() && left < best.0 {
                    best = (left, x);
                }
                // a corner that does not open now will not open further
                if best.0 == 0 || det < open {
                    break;
                }
            }
            let (left, x) = best;
            if left >= before {
                return Ok(Vec::new());
            }
            Ok(names
                .iter()
                .zip(x)
                .zip(&problem.freedom)
                .filter(|(_, f)| f.dofs() > 0)
                .map(|((&v, p), _)| (v, p))
                .collect())
        };
        // the largest first, so that no thread is left with one at the end
        patches.sort_by_key(|p| std::cmp::Reverse(p.len()));
        let next = AtomicUsize::new(0);
        let solved: Vec<Result<Vec<(usize, Vec3)>, String>> = std::thread::scope(|scope| {
            let workers: Vec<_> = (0..threads.min(patches.len()))
                .map(|_| {
                    scope.spawn(|| {
                        let mut done = Vec::new();
                        while let Some(patch) = patches.get(next.fetch_add(1, Ordering::Relaxed)) {
                            done.push(solve(patch));
                        }
                        done
                    })
                })
                .collect();
            workers
                .into_iter()
                .flat_map(|w| {
                    w.join()
                        .unwrap_or_else(|_| vec![Err("the repair of a fold stopped".into())])
                })
                .collect()
        });
        for moves in solved {
            for (v, p) in moves? {
                grid.points[v] = p;
            }
        }
        bad = broken_cells(grid);
        if bad.is_empty() {
            break;
        }
    }
    out.folded_after = bad.len();
    for (a, b) in start.iter().zip(&grid.points) {
        if a != b {
            out.moved += 1;
            out.farthest = out.farthest.max((*b - *a).length());
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_core::block::{BlockSpec, BlockTopology, PatchSpec};

    /// A unit cube of `n`³ cells in one block.
    fn cube(n: usize) -> BlockGrid {
        let p = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let t = BlockTopology {
            vertices: [0.0, 1.0]
                .iter()
                .flat_map(|&z| [p(0., 0., z), p(1., 0., z), p(1., 1., z), p(0., 1., z)])
                .collect(),
            blocks: vec![BlockSpec {
                vertices: [0, 1, 2, 3, 4, 5, 6, 7],
                cells: [n; 3],
                domain: "fluid".into(),
            }],
            patches: vec![PatchSpec {
                name: "walls".into(),
                faces: vec![
                    [0, 1, 2, 3],
                    [4, 5, 6, 7],
                    [0, 1, 5, 4],
                    [2, 3, 7, 6],
                    [0, 3, 7, 4],
                    [1, 2, 6, 5],
                ],
            }],
            ..Default::default()
        };
        super::super::super::grid::build(&t).unwrap()
    }

    // Invariant: a folded place is unfolded, and only the nodes within a
    // few cells of it move: the others keep their bits (a mesh of millions
    // of cells is not smoothed for one fold). A grid without a fold is left
    // as it is.
    #[test]
    fn only_the_place_around_a_fold_moves() {
        let mut grid = cube(12);
        let good = grid.points.clone();
        let options = VariationalOptions::default();
        assert_eq!(untangle(&mut grid, &options).unwrap(), Untangled::default());
        assert_eq!(grid.points, good);

        let centre = Vec3::new(0.5, 0.5, 0.5);
        let v = (0..good.len())
            .find(|&v| (good[v] - centre).length() < 1e-9)
            .unwrap();
        grid.points[v].x += 1.7 / 12.0;
        let start = grid.points.clone();
        assert!(has_folds(&grid));
        let done = untangle(&mut grid, &options).unwrap();
        assert!(
            done.folded_before >= 4 && done.folded_after == 0,
            "{done:?}"
        );
        assert!(!has_folds(&grid));
        for (a, b) in start.iter().zip(&grid.points) {
            let d = *a - centre;
            if d.x.abs().max(d.y.abs()).max(d.z.abs()) > 5.5 / 12.0 {
                assert_eq!(a, b);
            }
        }
        assert!(done.moved < good.len() / 4, "{done:?}");
    }

    // Invariant: a cell whose warped faces pass through each other counts
    // as broken though each of its corners is right (the hand-off refuses
    // it), and a warped cell that is only warped does not.
    #[test]
    fn a_tangled_cell_without_a_folded_corner_is_found() {
        let p = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let (rings, mut shell) = (rings(), Shell::default());
        let mut cell = [
            p(-1.0, -0.8, 0.5),
            p(0.6, -0.3, -0.2),
            p(0.1, 1.0, 0.2),
            p(0.2, 0.1, 0.0),
            p(-0.9, -0.7, 0.55),
            p(0.4, -0.5, 1.0),
            p(0.5, 0.9, 0.65),
            p(-0.2, 1.8, 0.3),
        ];
        assert!(!folded(&cell));
        assert!(broken(&cell, &rings, &mut shell));
        for (slot, q) in cell.iter_mut().enumerate() {
            let [i, j, k] = slot_corner(slot).map(|x| x as f64);
            *q = p(i, j, k + 0.4 * i * j);
        }
        assert!(!broken(&cell, &rings, &mut shell));
    }
}
