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
use mesh_core::geometry::Vec3;

use super::super::attach::{AttachOptions, attach, only_planes};
use super::super::corner_edges;
use super::super::grid::BlockGrid;
use super::{Problem, VariationalOptions, corners_of, freedoms, offsets, tie_rings, tie_twins};

/// The rounds: how many cells around a folded one move, and whether nodes
/// on curved walls slide. The walls stay as they are as long as that is
/// enough.
const ROUNDS: [(usize, bool); 5] = [(2, false), (4, false), (4, true), (8, true), (16, true)];
/// Descent steps for one patch, all outer steps together.
const STEPS: usize = 1500;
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

/// The cells with a folded corner.
fn folded_cells(grid: &BlockGrid) -> Vec<usize> {
    (0..grid.hexes.len())
        .filter(|&c| folded(&grid.hexes[c].map(|v| grid.points[v])))
        .collect()
}

/// Whether a cell of the grid has a folded corner.
pub fn has_folds(grid: &BlockGrid) -> bool {
    grid.hexes
        .iter()
        .any(|h| folded(&h.map(|v| grid.points[v])))
}

/// Unfold the grid in place where cells are folded. The nodes far from
/// folded cells keep their bits; a grid without folded cells is left as it
/// is.
pub fn untangle(grid: &mut BlockGrid, options: &VariationalOptions) -> Result<Untangled, String> {
    let mut bad = folded_cells(grid);
    let mut out = Untangled {
        folded_before: bad.len(),
        folded_after: bad.len(),
        ..Untangled::default()
    };
    if bad.is_empty() {
        return Ok(out);
    }
    let start = grid.points.clone();
    let t0 = std::time::Instant::now();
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
            let corners = corners_of(&hexes, &x0);
            if corners
                .iter()
                .any(|c| c.inv_h.iter().any(|h| !h.is_finite()))
            {
                return Err("a hexahedron of the grid has an edge of zero length".into());
            }
            let mut scale = vec![f64::INFINITY; names.len()];
            let mut hmin = f64::INFINITY;
            for c in &corners {
                let h = c.inv_h.iter().fold(0.0f64, |a, &b| a.max(b)).recip();
                scale[c.node] = scale[c.node].min(h);
                hmin = hmin.min(h);
            }
            let curved: Vec<usize> = (0..names.len())
                .filter(|&k| free[k].dofs() > 0 && !only_planes(&att, names[k]))
                .collect();
            let count = |x: &[Vec3]| hexes.iter().filter(|h| folded(&h.map(|k| x[k]))).count();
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
                att: &att,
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
            let limits = Limits {
                max_iterations: STEPS,
                inner_iterations: INNER,
                tolerance: 1e-2,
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
            if !done.energy_after.is_finite() || count(&x) >= before {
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
        bad = folded_cells(grid);
        eprintln!(
            "S6 reach {reach}: {} patches, sizes {:?}, left {} {:?}",
            patches.len(),
            patches
                .iter()
                .map(|p| p.len())
                .collect::<Vec<_>>()
                .iter()
                .take(40)
                .collect::<Vec<_>>(),
            bad.len(),
            t0.elapsed()
        );
        {
            let mut per: std::collections::BTreeMap<usize, (usize, [usize; 4], [usize; 6])> =
                Default::default();
            for &c in &bad {
                let b = grid
                    .blocks
                    .iter()
                    .find(|b| {
                        c >= b.first_cell && c < b.first_cell + b.cells[0] * b.cells[1] * b.cells[2]
                    })
                    .unwrap();
                let k = c - b.first_cell;
                let n = b.cells;
                let ijk = [k % n[0], k / n[0] % n[1], k / n[0] / n[1]];
                let e = per.entry(b.block).or_insert((
                    0,
                    [0; 4],
                    [usize::MAX, 0, usize::MAX, 0, usize::MAX, 0],
                ));
                e.0 += 1;
                for d in 0..3 {
                    e.2[2 * d] = e.2[2 * d].min(ijk[d]);
                    e.2[2 * d + 1] = e.2[2 * d + 1].max(ijk[d]);
                }
                let p = grid.hexes[c].map(|v| grid.points[v]);
                for slot in 0..8 {
                    let x = corner_edges(&p, slot);
                    if x[0].cross(x[1]).dot(x[2]) > 0.0 {
                        continue;
                    }
                    let o = super::super::slot_corner(slot);
                    let nodes: Vec<usize> = std::iter::once(slot)
                        .chain((0..3).map(|d| {
                            let mut q = o;
                            q[d] = 1 - q[d];
                            mesh_core::block::corner_slot(q[0], q[1], q[2])
                        }))
                        .collect();
                    let fixed = nodes
                        .iter()
                        .filter(|&&s| freedom[grid.hexes[c][s]].dofs() == 0)
                        .count();
                    e.1[fixed.min(4).saturating_sub(1)] += 1;
                }
            }
            let mut v: Vec<_> = per.into_iter().collect();
            v.sort_by_key(|x| std::cmp::Reverse(x.1.0));
            for (b, x) in v.iter().take(30) {
                eprintln!(
                    "  B{b} {:?} folded cells {} corners by fixed nodes(0-1,2,3,4) {:?} range {:?}",
                    grid.blocks[*b].cells, x.0, x.1, x.2
                );
            }
        }
        if std::env::var("S6STOP").is_ok_and(|v| v == format!("{reach}{slide}")) {
            break;
        }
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
