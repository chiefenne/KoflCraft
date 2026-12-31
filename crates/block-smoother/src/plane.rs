//! The variational smoother of a plane block grid, with sliding walls and
//! a warm start.
//!
//! Every node of the grid is an unknown of one energy, the sum of the
//! corner energies ([`crate::energy::corner2`]) of all cells against their
//! targets: orthogonal corners with the edge lengths of a target grid (the
//! TFI grid of the topology at the current vertex positions, so the
//! spacing laws of the edges set the cell sizes). The minimiser
//! ([`crate::lbfgs`]) keeps every corner valid: a grid that starts folded
//! is unfolded first.
//!
//! **How nodes move.** A node inside the domain moves freely. A node on
//! the boundary moves along it where all its boundary faces lie on
//! sliding edges of the topology and on one straight line (a wall whose
//! grid lines may slide in their plane); every other boundary node, and
//! every node of a held edge, stays at its place in the target grid.
//!
//! **Warm start.** The minimiser starts from a given grid (the smoothed
//! grid of an earlier position, moved along with the TFI), with the fixed
//! nodes put at their target places and the sliding ones dropped onto
//! their lines; it then needs a few iterations where a cold start from
//! the TFI needs many.

use crate::energy::corner2;
use crate::lbfgs::{Limits, Objective, Step, minimise};
use crate::topology::{Grid, P2};

/// Options of the plane smoother.
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Weight λ of the area term against the shape term.
    pub lambda: f64,
    /// Let the nodes of the sliding edges slide (off: they stay).
    pub slide: bool,
    /// Total L-BFGS iterations allowed.
    pub max_iterations: usize,
    /// L-BFGS iterations per outer step (one value of ε).
    pub inner_iterations: usize,
    /// Stop when an outer step lowers the energy by less than this
    /// fraction and no corner is folded.
    pub tolerance: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            lambda: 1.0,
            slide: true,
            max_iterations: 20_000,
            inner_iterations: 200,
            tolerance: 1e-5,
        }
    }
}

/// What the smoother did.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    pub iterations: usize,
    pub outer_steps: usize,
    pub converged: bool,
    pub energy_before: f64,
    pub energy_after: f64,
    /// Smallest det J of a corner against its target, at the start and
    /// at the end (not above zero: a folded corner).
    pub min_det_before: f64,
    pub min_det_after: f64,
    /// Nodes by how they may move.
    pub free_nodes: usize,
    pub line_nodes: usize,
    pub fixed_nodes: usize,
}

#[derive(Clone, Copy, Debug)]
enum Freedom {
    Fixed,
    Line(P2),
    Free,
}

impl Freedom {
    fn dofs(self) -> usize {
        match self {
            Self::Fixed => 0,
            Self::Line(_) => 1,
            Self::Free => 2,
        }
    }
}

/// One cell corner: the node, its two neighbours (counter-clockwise) and
/// the inverse target lengths of the two edges.
#[derive(Clone, Copy, Debug)]
struct Corner {
    node: usize,
    nb: [usize; 2],
    inv_h: [f64; 2],
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn corners(grid: &Grid, target: &[P2]) -> Result<Vec<Corner>, String> {
    let mut out = Vec::with_capacity(4 * grid.quads.len());
    for q in &grid.quads {
        for k in 0..4 {
            let node = q[k];
            let nb = [q[(k + 1) % 4], q[(k + 3) % 4]];
            let h = nb.map(|m| {
                let d = sub(target[m], target[node]);
                d[0].hypot(d[1])
            });
            if !(h[0] > 0.0 && h[1] > 0.0 && h[0].is_finite() && h[1].is_finite()) {
                return Err(format!(
                    "a cell of the target grid has an edge of zero length at ({:.6e}, {:.6e})",
                    target[node][0], target[node][1]
                ));
            }
            out.push(Corner {
                node,
                nb,
                inv_h: [1.0 / h[0], 1.0 / h[1]],
            });
        }
    }
    Ok(out)
}

/// How every node may move, with the boundary directions taken from
/// `target`.
fn freedoms(grid: &Grid, target: &[P2], slide: bool) -> Vec<Freedom> {
    let mut f = vec![Freedom::Free; grid.nodes];
    // boundary faces per node: (direction, on a sliding edge)
    let mut at: Vec<Vec<(P2, bool)>> = vec![Vec::new(); grid.nodes];
    for b in &grid.boundary {
        let d = sub(target[b.nodes[1]], target[b.nodes[0]]);
        let l = d[0].hypot(d[1]);
        let u = [d[0] / l, d[1] / l];
        let s = slide && grid.edge_sliding[b.edge];
        for &n in &b.nodes {
            at[n].push((u, s));
        }
    }
    for (n, faces) in at.iter().enumerate() {
        if faces.is_empty() {
            continue;
        }
        let first = faces[0].0;
        let straight = faces
            .iter()
            .all(|(u, _)| (u[0] * first[1] - u[1] * first[0]).abs() <= 1e-9);
        f[n] = if faces.iter().all(|&(_, s)| s) && straight {
            Freedom::Line(first)
        } else {
            Freedom::Fixed
        };
    }
    for (n, held) in grid.on_held.iter().enumerate() {
        if *held {
            f[n] = Freedom::Fixed;
        }
    }
    f
}

struct Problem<'a> {
    x0: Vec<P2>,
    freedom: Vec<Freedom>,
    offset: Vec<usize>,
    dofs: usize,
    corners: &'a [Corner],
    lambda: f64,
}

impl Problem<'_> {
    fn positions(&self, u: &[f64]) -> Vec<P2> {
        let mut x = self.x0.clone();
        for (v, f) in self.freedom.iter().enumerate() {
            let o = self.offset[v];
            match *f {
                Freedom::Fixed => {}
                Freedom::Line(t) => {
                    x[v][0] += t[0] * u[o];
                    x[v][1] += t[1] * u[o];
                }
                Freedom::Free => {
                    x[v][0] += u[o];
                    x[v][1] += u[o + 1];
                }
            }
        }
        x
    }
}

impl Objective for Problem<'_> {
    fn evaluate(&self, u: &[f64], eps: f64) -> (f64, Vec<f64>, f64) {
        let x = self.positions(u);
        let mut g = vec![[0.0; 2]; x.len()];
        let mut energy = 0.0;
        let mut dmin = f64::INFINITY;
        for c in self.corners {
            let o = x[c.node];
            let e = [sub(x[c.nb[0]], o), sub(x[c.nb[1]], o)];
            let (ec, de, d) = corner2(e, c.inv_h, self.lambda, eps);
            energy += ec;
            dmin = dmin.min(d);
            for a in 0..2 {
                for k in 0..2 {
                    g[c.nb[a]][k] += de[a][k];
                    g[c.node][k] -= de[a][k];
                }
            }
        }
        let mut gu = vec![0.0; self.dofs];
        for (v, f) in self.freedom.iter().enumerate() {
            let o = self.offset[v];
            match *f {
                Freedom::Fixed => {}
                Freedom::Line(t) => gu[o] += t[0] * g[v][0] + t[1] * g[v][1],
                Freedom::Free => {
                    gu[o] += g[v][0];
                    gu[o + 1] += g[v][1];
                }
            }
        }
        (energy, gu, dmin)
    }

    fn rebase(&mut self, u: &[f64]) -> Vec<f64> {
        self.x0 = self.positions(u);
        vec![0.0; self.dofs]
    }
}

/// Smooths the grid: `target` is the TFI grid at the current vertex
/// positions (sizes, fixed nodes, boundary lines), `start` the grid to
/// start from (`target` for a cold start). Returns the smoothed nodes.
pub fn smooth(
    grid: &Grid,
    target: &[P2],
    start: &[P2],
    options: &Options,
) -> Result<(Vec<P2>, Report), String> {
    smooth_with(grid, target, start, options, &mut |_| {})
}

/// [`smooth`], calling `progress` after each descent step.
pub fn smooth_with(
    grid: &Grid,
    target: &[P2],
    start: &[P2],
    options: &Options,
    progress: &mut dyn FnMut(&Step),
) -> Result<(Vec<P2>, Report), String> {
    if target.len() != grid.nodes || start.len() != grid.nodes {
        return Err(format!(
            "the grid has {} nodes, the target {} and the start {}",
            grid.nodes,
            target.len(),
            start.len()
        ));
    }
    let corners = corners(grid, target)?;
    let freedom = freedoms(grid, target, options.slide);
    // the start: fixed nodes at their targets, sliding nodes on their line
    let x0: Vec<P2> = freedom
        .iter()
        .enumerate()
        .map(|(v, f)| match *f {
            Freedom::Fixed => target[v],
            Freedom::Line(t) => {
                let d = sub(start[v], target[v]);
                let s = d[0] * t[0] + d[1] * t[1];
                [target[v][0] + s * t[0], target[v][1] + s * t[1]]
            }
            Freedom::Free => start[v],
        })
        .collect();
    if x0.iter().flatten().any(|c| !c.is_finite()) {
        return Err("the start grid has a node that is not finite".into());
    }
    let mut offset = vec![0; grid.nodes];
    let mut dofs = 0;
    for (v, f) in freedom.iter().enumerate() {
        offset[v] = dofs;
        dofs += f.dofs();
    }
    // A diagonal preconditioner: the energy of a corner is invariant under
    // scaling, so its curvature at a node goes as 1/h² of the node's
    // shortest target edge h; steps scaled by h² see one curvature from the
    // 0.2 mm cells of a gap to the 0.3 m cells far away.
    let mut h_node = vec![f64::INFINITY; grid.nodes];
    for c in &corners {
        let h = c.inv_h[0].max(c.inv_h[1]).recip();
        h_node[c.node] = h_node[c.node].min(h);
    }
    let mut weight = vec![1.0; dofs];
    for (v, f) in freedom.iter().enumerate() {
        for k in 0..f.dofs() {
            weight[offset[v] + k] = h_node[v] * h_node[v];
        }
    }
    let count = |k: usize| freedom.iter().filter(|f| f.dofs() == k).count();
    let hmin = corners
        .iter()
        .flat_map(|c| c.inv_h)
        .fold(0.0f64, f64::max)
        .recip();
    let mut problem = Problem {
        x0,
        freedom: freedom.clone(),
        offset,
        dofs,
        corners: &corners,
        lambda: options.lambda,
    };
    let limits = Limits {
        max_iterations: options.max_iterations,
        inner_iterations: options.inner_iterations,
        tolerance: options.tolerance,
        unfold: None,
    };
    let out = minimise(&mut problem, dofs, &weight, hmin, &limits, progress);
    if !out.energy_after.is_finite() {
        return Err("the variational energy is not finite".into());
    }
    let (_, _, d_after) = problem.evaluate(&out.u, 0.0);
    let x = problem.positions(&out.u);
    Ok((
        x,
        Report {
            iterations: out.iterations,
            outer_steps: out.outer_steps,
            converged: out.converged || dofs == 0,
            energy_before: out.energy_before,
            energy_after: out.energy_after,
            min_det_before: out.min_det_before,
            min_det_after: d_after,
            free_nodes: count(2),
            line_nodes: count(1),
            fixed_nodes: count(0),
        },
    ))
}

/// The smallest sine of a cell corner angle of the grid `x`: 1 for
/// rectangles, at or below zero where a cell is folded.
pub fn min_corner_sine(grid: &Grid, x: &[P2]) -> f64 {
    let mut m = f64::INFINITY;
    for q in &grid.quads {
        for k in 0..4 {
            let o = x[q[k]];
            let a = sub(x[q[(k + 1) % 4]], o);
            let b = sub(x[q[(k + 3) % 4]], o);
            let la = a[0].hypot(a[1]);
            let lb = b[0].hypot(b[1]);
            let s = (a[0] * b[1] - a[1] * b[0]) / (la * lb);
            m = m.min(if s.is_finite() { s } else { -1.0 });
        }
    }
    m
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::{EdgeSpec, Patch, Spacing, Topology};

    /// A square in four blocks with a free middle vertex.
    fn square(middle: P2) -> Topology {
        // 6 7 8
        // 3 4 5
        // 0 1 2
        let mut vertices = Vec::new();
        for j in 0..3 {
            for i in 0..3 {
                vertices.push([i as f64 * 0.5, j as f64 * 0.5]);
            }
        }
        vertices[4] = middle;
        Topology {
            vertices,
            blocks: vec![[0, 1, 4, 3], [1, 2, 5, 4], [3, 4, 7, 6], [4, 5, 8, 7]],
            edges: vec![
                EdgeSpec {
                    a: 0,
                    b: 1,
                    cells: 6,
                    spacing: Spacing::Ends {
                        first: None,
                        last: Some(0.02),
                    },
                },
                EdgeSpec {
                    a: 1,
                    b: 2,
                    cells: 6,
                    spacing: Spacing::Uniform,
                },
                EdgeSpec {
                    a: 3,
                    b: 4,
                    cells: 6,
                    spacing: Spacing::Ends {
                        first: None,
                        last: Some(0.02),
                    },
                },
                EdgeSpec {
                    a: 6,
                    b: 7,
                    cells: 6,
                    spacing: Spacing::Ends {
                        first: None,
                        last: Some(0.02),
                    },
                },
                EdgeSpec {
                    a: 0,
                    b: 3,
                    cells: 6,
                    spacing: Spacing::Uniform,
                },
                EdgeSpec {
                    a: 3,
                    b: 6,
                    cells: 6,
                    spacing: Spacing::Uniform,
                },
            ],
            patches: vec![
                Patch {
                    name: "bottom".into(),
                    edges: vec![[0, 1], [1, 2]],
                },
                Patch {
                    name: "right".into(),
                    edges: vec![[2, 5], [5, 8]],
                },
                Patch {
                    name: "top".into(),
                    edges: vec![[7, 8], [6, 7]],
                },
                Patch {
                    name: "left".into(),
                    edges: vec![[3, 6], [0, 3]],
                },
            ],
            sliding: vec![[0, 1], [1, 2]],
            held: vec![],
        }
    }

    /// Invariant: a folded start is unfolded, every corner ends valid, the
    /// nodes of the sliding bottom stay on it and the fixed ones in place.
    /// A wrong line projection or gradient sign leaves nodes off the wall
    /// or the grid folded.
    #[test]
    fn unfolds_and_keeps_walls() {
        let t = square([0.5, 0.5]);
        let g = Grid::build(&t).unwrap();
        let target = g.reference();
        // fold: push the middle vertex past the right side's vertex
        let mut bad = t.vertices.clone();
        bad[4] = [1.2, 0.3];
        let start = g.tfi(&bad);
        assert!(min_corner_sine(&g, &start) < 0.0);
        let (x, r) = smooth(&g, &target, &start, &Options::default()).unwrap();
        assert!(r.min_det_before < 0.0 && r.min_det_after > 0.0, "{r:?}");
        assert!(min_corner_sine(&g, &x) > 0.3, "{}", min_corner_sine(&g, &x));
        for f in &g.boundary {
            for &n in &f.nodes {
                match g.patch_names[f.patch].as_str() {
                    "bottom" => assert!(x[n][1].abs() < 1e-12),
                    _ => {
                        if !g.on_sliding[n] {
                            assert_eq!(x[n], target[n]);
                        }
                    }
                }
            }
        }
        // the bottom corners stay (where the bottom meets a fixed side)
        assert_eq!(x[0], target[0]);
        assert_eq!(x[2], target[2]);
    }

    /// Invariant: a grid of orthogonal lines with its own spacing is a
    /// minimum: smoothing from it leaves it (a wrong target or a lost
    /// spacing would move it). Warm-started from a disturbed copy, the
    /// smoother comes back near it.
    #[test]
    fn keeps_a_tensor_grid_and_returns_to_it() {
        let t = square([0.5, 0.5]);
        let g = Grid::build(&t).unwrap();
        let target = g.reference();
        let (x, r) = smooth(&g, &target, &target, &Options::default()).unwrap();
        assert!(r.converged, "{r:?}");
        let moved = x
            .iter()
            .zip(&target)
            .map(|(a, b)| (a[0] - b[0]).hypot(a[1] - b[1]))
            .fold(0.0, f64::max);
        assert!(moved < 1e-6, "{moved}");
        let mut start = target.clone();
        for (k, p) in start.iter_mut().enumerate() {
            p[0] += 0.004 * ((k * 7) % 5) as f64 / 5.0;
            p[1] += 0.004 * ((k * 3) % 4) as f64 / 4.0;
        }
        let (y, r) = smooth(&g, &target, &start, &Options::default()).unwrap();
        assert!(r.converged && r.min_det_after > 0.9, "{r:?}");
        let back = y
            .iter()
            .zip(&target)
            .map(|(a, b)| (a[0] - b[0]).hypot(a[1] - b[1]))
            .fold(0.0, f64::max);
        assert!(back < 2e-3, "{back}");
    }
}
