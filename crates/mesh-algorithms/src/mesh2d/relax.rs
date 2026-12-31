//! Smoothing the free nodes of a quad mesh without folding a cell.
//!
//! The energy is the one of the block smoother (`block_smoother::energy`,
//! after Garanzha, Kaporin, Kudryavtseva, Protais, Ray and Sokolov,
//! *Foldover-free maps in 50 lines of code*, ACM Trans. Graph. 40(4),
//! 2021): every corner of every quad is measured against a square corner
//! of the size asked for the cell, with a barrier at a flat corner. Here
//! the grid has no blocks: any number of quads may meet at a node. The
//! size asked for a cell is the size it has, evened out with its
//! neighbours, so the smoothing changes shapes and leaves the sizes about
//! as the mesher made them. The minimiser is the L-BFGS of the block
//! smoother; it starts from a mesh without folds and its barrier keeps it
//! so.

use block_smoother::energy::corner2;
use block_smoother::lbfgs::{Limits, Objective, minimise};

use super::quality::{GOOD, centroid, scaled_jacobian};
use super::{P2, sub};

/// What the smoothing did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Relaxed {
    pub iterations: usize,
    pub converged: bool,
    /// The least scaled Jacobian of the cells with a free node, before and
    /// after.
    pub least_before: f64,
    pub least_after: f64,
    /// Whether the smoothed nodes were kept. They are dropped when the
    /// worst cell got worse and is not good.
    pub kept: bool,
}

struct Corner {
    node: usize,
    nb: [usize; 2],
    inv_h: f64,
}

const HELD: usize = usize::MAX;

struct Problem<'a> {
    x0: Vec<P2>,
    /// Where the two coordinates of a free node are, [`HELD`] for a node
    /// that stays.
    offset: &'a [usize],
    dofs: usize,
    corners: &'a [Corner],
}

impl Problem<'_> {
    fn positions(&self, u: &[f64]) -> Vec<P2> {
        let mut x = self.x0.clone();
        for (v, &o) in self.offset.iter().enumerate() {
            if o != HELD {
                x[v][0] += u[o];
                x[v][1] += u[o + 1];
            }
        }
        x
    }
}

impl Objective for Problem<'_> {
    fn evaluate(&self, u: &[f64], eps: f64) -> (f64, Vec<f64>, f64) {
        let x = self.positions(u);
        let mut g = vec![0.0; self.dofs];
        let mut energy = 0.0;
        let mut least = f64::INFINITY;
        for c in self.corners {
            let o = x[c.node];
            let e = [sub(x[c.nb[0]], o), sub(x[c.nb[1]], o)];
            let (ec, de, d) = corner2(e, [c.inv_h; 2], 1.0, eps);
            energy += ec;
            least = least.min(d);
            for a in 0..2 {
                let (to, from) = (self.offset[c.nb[a]], self.offset[c.node]);
                for k in 0..2 {
                    if to != HELD {
                        g[to + k] += de[a][k];
                    }
                    if from != HELD {
                        g[from + k] -= de[a][k];
                    }
                }
            }
        }
        (energy, g, least)
    }

    fn rebase(&mut self, u: &[f64]) -> Vec<f64> {
        self.x0 = self.positions(u);
        vec![0.0; self.dofs]
    }
}

/// Smooth the nodes from `free_from` on; the nodes before stay, and so
/// does every node of a cell that is not a quad. At most `iterations`
/// descent steps.
pub fn relax(
    nodes: &mut [P2],
    cells: &[Vec<usize>],
    free_from: usize,
    iterations: usize,
) -> Relaxed {
    relax_around(nodes, cells, free_from, &[], iterations)
}

/// [`relax`] with the nodes `held` staying as well, wherever they are in
/// the order.
pub fn relax_around(
    nodes: &mut [P2],
    cells: &[Vec<usize>],
    free_from: usize,
    held: &[usize],
    iterations: usize,
) -> Relaxed {
    let mut free: Vec<bool> = (0..nodes.len()).map(|v| v >= free_from).collect();
    for &v in held {
        free[v] = false;
    }
    let (moved, mut done) = run(nodes, cells, free, iterations, false);
    let Some(x) = moved else {
        return done;
    };
    let finite = x.iter().flatten().all(|c| c.is_finite());
    done.kept = finite
        && done.least_after > 0.0
        && (done.least_after >= done.least_before || done.least_after >= GOOD);
    if done.kept {
        nodes.copy_from_slice(&x);
    } else {
        done.least_after = done.least_before;
    }
    done
}

/// [`relax`] from a start that may have folded cells: the minimiser then
/// begins with a wide barrier that lets a folded corner through and
/// narrows it as the corners unfold (the continuation of Garanzha et al.
/// 2021). Returns the nodes as the minimiser left them, for the caller to
/// measure and keep or drop: `kept` says whether no quad with a free node
/// is folded any more. The nodes marked in `held` stay.
pub fn untangle(
    nodes: &[P2],
    cells: &[Vec<usize>],
    held: &[bool],
    iterations: usize,
) -> (Vec<P2>, Relaxed) {
    let free: Vec<bool> = (0..nodes.len())
        .map(|v| !held.get(v).copied().unwrap_or(false))
        .collect();
    let (moved, mut done) = run(nodes, cells, free, iterations, true);
    match moved {
        Some(x) if x.iter().flatten().all(|c| c.is_finite()) => {
            done.kept = done.least_after > 0.0;
            (x, done)
        }
        _ => (nodes.to_vec(), done),
    }
}

/// The minimiser on the nodes marked in `free`: where it left them (none
/// when it had nothing to move or was not started), and the least scaled
/// Jacobian before and after. `folded` allows a start with folded cells.
fn run(
    nodes: &[P2],
    cells: &[Vec<usize>],
    mut free: Vec<bool>,
    iterations: usize,
    folded: bool,
) -> (Option<Vec<P2>>, Relaxed) {
    let n = nodes.len();
    for cell in cells.iter().filter(|c| c.len() != 4) {
        for &v in cell {
            free[v] = false;
        }
    }
    // the size of every quad, evened out over the nodes; a folded quad has
    // no area to take it from and gets it from the lengths of its sides
    let size_of = |cell: &Vec<usize>| -> f64 {
        let p: Vec<P2> = cell.iter().map(|&v| nodes[v]).collect();
        let area = centroid(&p).0;
        if area > 0.0 || !folded {
            area.max(0.0).sqrt()
        } else {
            let side = |i: usize| super::dist(p[i], p[(i + 1) % 4]);
            (0.25 * (side(0) + side(2)) * (side(1) + side(3))).sqrt()
        }
    };
    let mut at_node = vec![(0.0, 0usize); n];
    for cell in cells.iter().filter(|c| c.len() == 4) {
        let h = size_of(cell);
        for &v in cell {
            at_node[v].0 += h;
            at_node[v].1 += 1;
        }
    }
    let mut corners = Vec::new();
    let mut moving: Vec<usize> = Vec::new();
    let mut smallest = f64::INFINITY;
    let mut h_node = vec![f64::INFINITY; n];
    for (ci, cell) in cells.iter().enumerate() {
        if cell.len() != 4 || !cell.iter().any(|&v| free[v]) {
            continue;
        }
        let h = cell
            .iter()
            .map(|&v| at_node[v].0 / at_node[v].1.max(1) as f64)
            .sum::<f64>()
            / 4.0;
        if !(h.is_finite() && h > 0.0) {
            continue;
        }
        moving.push(ci);
        smallest = smallest.min(h);
        for k in 0..4 {
            corners.push(Corner {
                node: cell[k],
                nb: [cell[(k + 1) % 4], cell[(k + 3) % 4]],
                inv_h: 1.0 / h,
            });
            h_node[cell[k]] = h_node[cell[k]].min(h);
        }
    }
    let least = |x: &[P2]| -> f64 {
        moving
            .iter()
            .map(|&ci| {
                let p: Vec<P2> = cells[ci].iter().map(|&v| x[v]).collect();
                scaled_jacobian(&p)
            })
            .fold(f64::INFINITY, f64::min)
    };
    let least_before = least(nodes);
    let mut offset = vec![HELD; n];
    let mut dofs = 0;
    for v in 0..n {
        if free[v] && h_node[v].is_finite() {
            offset[v] = dofs;
            dofs += 2;
        }
    }
    if dofs == 0 || corners.is_empty() || (least_before <= 0.0 && !folded) {
        // nothing to move, or a start with a fold: the mesh is left as it
        // is and the caller's check names the fold
        return (
            None,
            Relaxed {
                least_before,
                least_after: least_before,
                ..Relaxed::default()
            },
        );
    }
    // the energy of a corner does not change with its size, so its
    // curvature at a node goes as 1/h² (see `block_smoother::plane`)
    let mut weight = vec![1.0; dofs];
    for v in 0..n {
        if offset[v] != HELD {
            let w = h_node[v] * h_node[v];
            weight[offset[v]] = w;
            weight[offset[v] + 1] = w;
        }
    }
    let mut problem = Problem {
        x0: nodes.to_vec(),
        offset: &offset,
        dofs,
        corners: &corners,
    };
    let limits = Limits {
        max_iterations: iterations,
        inner_iterations: iterations.clamp(1, 100),
        tolerance: 1e-4,
        unfold: None,
    };
    let outcome = minimise(&mut problem, dofs, &weight, smallest, &limits, &mut |_| {});
    let x = problem.positions(&outcome.u);
    let least_after = least(&x);
    (
        Some(x),
        Relaxed {
            iterations: outcome.iterations,
            converged: outcome.converged,
            least_before,
            least_after,
            kept: false,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A grid of n x n unit squares whose inner nodes are pushed aside by
    /// up to `amount` of a cell: the nodes (the ones of the rim first),
    /// the cells, and the number of rim nodes.
    fn pushed_grid(n: usize, amount: f64) -> (Vec<P2>, Vec<Vec<usize>>, usize) {
        let mut nodes = Vec::new();
        let mut free = Vec::new();
        for j in 0..=n {
            for i in 0..=n {
                let inner = i > 0 && i < n && j > 0 && j < n;
                let (dx, dy) = if inner {
                    (
                        amount * ((3 * i + 5 * j) as f64).sin(),
                        amount * ((7 * i + 2 * j) as f64).cos(),
                    )
                } else {
                    (0.0, 0.0)
                };
                nodes.push([i as f64 + dx, j as f64 + dy]);
                free.push(inner);
            }
        }
        // the nodes that stay first
        let mut number = vec![0; nodes.len()];
        let mut ordered = Vec::new();
        for keep in [false, true] {
            for v in 0..nodes.len() {
                if free[v] == keep {
                    number[v] = ordered.len();
                    ordered.push(nodes[v]);
                }
            }
        }
        let free_from = free.iter().filter(|f| !**f).count();
        let at = |i: usize, j: usize| number[j * (n + 1) + i];
        let mut cells = Vec::new();
        for j in 0..n {
            for i in 0..n {
                cells.push(vec![at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)]);
            }
        }
        (ordered, cells, free_from)
    }

    /// Invariant: the smoothing moves free nodes only, never folds a
    /// cell, and makes a mesh with displaced nodes better: a grid of
    /// squares whose inner nodes were pushed aside gets square corners
    /// again.
    /// A gradient scattered to the wrong node, or a step taken without
    /// the barrier, breaks it; the mesh tests start from meshes that are
    /// nearly smooth already.
    #[test]
    fn a_displaced_grid_gets_square_corners_again() {
        // pushed aside by up to 0.35 of a cell, not folded
        let (mut ordered, cells, free_from) = pushed_grid(6, 0.35);
        let before = ordered.clone();
        let done = relax(&mut ordered, &cells, free_from, 300);
        assert!(done.kept, "{done:?}");
        assert!(
            done.least_before > 0.0 && done.least_before < 0.9,
            "{done:?}"
        );
        assert!(done.least_after > 0.99, "{done:?}");
        assert_eq!(&ordered[..free_from], &before[..free_from]);
        // square corners again; the sizes stay about as they were, so
        // the nodes need not be back on the unit grid
        assert!(ordered[free_from..] != before[free_from..]);
    }

    /// Invariant: a grid with folded cells is untangled (PL-21): pushed
    /// aside by more than a cell, some squares are folded; `untangle`
    /// leaves every cell with a positive Jacobian and a good shape, moves
    /// no node that is held, and says so. `relax` does not start from
    /// such a grid: it leaves it as it is, for the caller to name the
    /// fold. A minimiser started without the wide barrier of a folded
    /// start stops at once (nothing moves), and one that moved a held
    /// node would pull the blocks into a place that has none yet; the
    /// test of the wing shows either only as fewer blocks.
    #[test]
    fn a_folded_grid_is_untangled_and_its_held_nodes_stay() {
        let (nodes, cells, free_from) = pushed_grid(6, 1.3);
        let least = |x: &[P2]| {
            cells
                .iter()
                .map(|c| {
                    let p: Vec<P2> = c.iter().map(|&v| x[v]).collect();
                    scaled_jacobian(&p)
                })
                .fold(f64::INFINITY, f64::min)
        };
        assert!(
            least(&nodes) < 0.0,
            "the start is folded: {}",
            least(&nodes)
        );
        // the rim is held, and one inner node with it
        let pinned = free_from + 7;
        let mut held: Vec<bool> = (0..nodes.len()).map(|v| v < free_from).collect();
        held[pinned] = true;
        let (moved, done) = untangle(&nodes, &cells, &held, 2000);
        assert!(done.kept && done.least_before < 0.0, "{done:?}");
        assert!(least(&moved) >= GOOD, "least {}", least(&moved));
        assert_eq!(done.least_after, least(&moved));
        for v in 0..nodes.len() {
            assert_eq!(held[v], moved[v] == nodes[v], "node {v}");
        }
        // the smoothing proper does not start from a fold
        let mut same = nodes.clone();
        let done = relax(&mut same, &cells, free_from, 300);
        assert!(!done.kept && done.iterations == 0, "{done:?}");
        assert_eq!(same, nodes);
    }
}
