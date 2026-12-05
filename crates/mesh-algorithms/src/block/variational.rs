//! Variational, fold-free smoothing of a multi-block grid (B1, BS-09).
//!
//! The grid is treated as one hexahedral mesh: block corners, nodes on
//! block edges and faces inside the domain, and block interiors are all
//! unknowns of one energy, so nothing stays where the TFI put it unless the
//! energy wants it there ("floating" block corners and edges).
//!
//! **Energy.** Every hexahedron corner is a tetrahedron spanned by its three
//! edges A = [e₁ e₂ e₃]. Its Jacobian against the target corner is
//! J = A W⁻¹ with W = diag(h₁, h₂, h₃), the edge lengths of the TFI grid at
//! that corner set at right angles: the target is an orthogonal corner with
//! the spacing of the edge distributions. The corner energy is the
//! regularised quasi-isometric energy of Garanzha, Kaporin, Kudryavtseva,
//! Protais, Ray and Sokolov (*Foldover-free maps in 50 lines of code*, ACM
//! Trans. Graph. 40(4), SIGGRAPH 2021, arXiv 2102.03069):
//!
//! E = f_ε + λ g_ε,  f_ε = tr(JᵀJ) / χ(det J, ε)^{2/3},
//! g_ε = (det² J + 1) / χ(det J, ε),  χ(D, ε) = (D + √(ε² + D²)) / 2.
//!
//! f is the shape term (smallest for an orthogonal corner with the target
//! aspect), g the volume term (smallest at the target volume); as ε → 0 both
//! become barriers at det J = 0, so a minimiser has no folded corner. Every
//! corner has weight one (the paper weights by reference volume): the
//! smallest wall cells count as much as the far field. Built from the paper
//! only (clean room, LIC-03).
//!
//! **Walls.** For every node on a wall patch and its off-wall neighbour, the
//! edge e between them adds w_o (1 − e·n / |e|) (orthogonality to the wall
//! normal n) and w_s ln²(|e| / h_w) (the first spacing h_w of the TFI grid).
//!
//! **Constraints.** A node on a planar boundary piece (a symmetry plane, a
//! flat wall, inlet or outlet; with `slide_planar` off only symmetry
//! planes) moves in that plane, on the line where two such planes meet,
//! and stays where three meet. Nodes on curved boundaries (airfoil, pipe
//! wall, far-field arc) stay: sliding on curved walls is stage B2. The motion is
//! a linear map of the free coordinates, so no projection is needed. The
//! nodes of block faces at a T-junction stay (the fine side must stay on
//! the coarse face).
//!
//! **Solver.** L-BFGS (Liu and Nocedal 1989) with a backtracking Armijo line
//! search over the free coordinates; ε follows the update of the paper
//! (eq. 6): ε shrinks by the relative energy decrease σ ≥ 1/10 per outer
//! step, and while a corner is folded by the amount that keeps the folded
//! corner inside the barrier. It stops when no corner is folded and an outer
//! step lowers the energy by less than `tolerance`. Energy and gradient are
//! summed over the corners on all CPU threads.

#![allow(clippy::needless_range_loop)] // loops over the three axes read clearer by index

use std::collections::HashMap;

use mesh_core::geometry::Vec3;

use super::grid::BlockGrid;
use super::{corner_edges, slot_corner};
use mesh_core::block::{BLOCK_FACES, corner_slot};

/// Options of the variational smoother.
#[derive(Clone, Debug, PartialEq)]
pub struct VariationalOptions {
    /// Patches whose off-wall grid lines get the orthogonality and spacing
    /// terms.
    pub wall_patches: Vec<usize>,
    /// Patches whose nodes slide in their plane (symmetry); a patch that is
    /// not planar keeps its nodes fixed.
    pub sliding_patches: Vec<usize>,
    /// Let the nodes of every planar boundary piece slide in its plane
    /// (walls, inlets, outlets too), along the line where two meet.
    pub slide_planar: bool,
    /// Weight λ of the volume term against the shape term.
    pub lambda: f64,
    /// Weight of the wall orthogonality term.
    pub wall_weight: f64,
    /// Weight of the first-spacing term.
    pub spacing_weight: f64,
    /// Total L-BFGS iterations allowed over all outer steps.
    pub max_iterations: usize,
    /// L-BFGS iterations per outer step (one value of ε).
    pub inner_iterations: usize,
    /// Stop when an outer step lowers the energy by less than this
    /// fraction and no corner is folded.
    pub tolerance: f64,
    /// Threads; 0 takes all the CPU offers.
    pub threads: usize,
}

impl Default for VariationalOptions {
    fn default() -> Self {
        Self {
            wall_patches: Vec::new(),
            sliding_patches: Vec::new(),
            slide_planar: true,
            lambda: 1.0,
            wall_weight: 10.0,
            spacing_weight: 10.0,
            max_iterations: 20_000,
            inner_iterations: 200,
            tolerance: 1e-5,
            threads: 0,
        }
    }
}

/// What the variational smoother did.
#[derive(Clone, Debug, PartialEq)]
pub struct Variational {
    pub iterations: usize,
    pub outer_steps: usize,
    pub converged: bool,
    pub energy_before: f64,
    pub energy_after: f64,
    /// Smallest det J of a corner against its target (the scaled Jacobian
    /// of the corner when its target is the TFI corner's edge lengths).
    pub min_det_before: f64,
    pub min_det_after: f64,
    pub epsilon: f64,
    /// Nodes by how they may move.
    pub free_nodes: usize,
    pub plane_nodes: usize,
    pub line_nodes: usize,
    pub fixed_nodes: usize,
    pub wall_lines: usize,
    pub threads: usize,
}

/// How one node may move: the directions of its free coordinates.
#[derive(Clone, Copy, Debug)]
enum Freedom {
    Fixed,
    Line(Vec3),
    Plane(Vec3, Vec3),
    Free,
}

impl Freedom {
    fn dofs(self) -> usize {
        match self {
            Self::Fixed => 0,
            Self::Line(_) => 1,
            Self::Plane(..) => 2,
            Self::Free => 3,
        }
    }
    fn basis(self) -> [Vec3; 3] {
        let z = Vec3::ZERO;
        match self {
            Self::Fixed => [z; 3],
            Self::Line(t) => [t, z, z],
            Self::Plane(a, b) => [a, b, z],
            Self::Free => [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct PlaneOf {
    point: Vec3,
    normal: Vec3,
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// Two unit vectors normal to `n` and to each other.
fn tangents(n: Vec3) -> (Vec3, Vec3) {
    let a = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let t1 = unit(a - n * a.dot(n)).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
    (t1, n.cross(t1))
}

/// The planes of a patch: its quads split into edge-connected pieces, and
/// for each piece its plane if every node of it lies on one plane (a
/// symmetry patch of an extruded topology has a front and a back piece).
fn patch_planes(grid: &BlockGrid, patch: usize) -> Vec<(Vec<usize>, Option<PlaneOf>)> {
    let x = &grid.points;
    let quads: Vec<usize> = (0..grid.boundary.len())
        .filter(|&b| grid.boundary[b].1 == patch)
        .collect();
    // union-find over quads sharing an edge
    let mut parent: Vec<usize> = (0..quads.len()).collect();
    fn find(p: &mut [usize], mut a: usize) -> usize {
        while p[a] != a {
            p[a] = p[p[a]];
            a = p[a];
        }
        a
    }
    let mut by_edge: HashMap<(usize, usize), usize> = HashMap::new();
    for (k, &b) in quads.iter().enumerate() {
        let q = grid.boundary[b].0;
        for i in 0..4 {
            let (a, c) = (q[i], q[(i + 1) % 4]);
            let key = (a.min(c), a.max(c));
            if let Some(&o) = by_edge.get(&key) {
                let (ra, rb) = (find(&mut parent, k), find(&mut parent, o));
                parent[ra] = rb;
            } else {
                by_edge.insert(key, k);
            }
        }
    }
    let mut pieces: HashMap<usize, Vec<usize>> = HashMap::new();
    for k in 0..quads.len() {
        let r = find(&mut parent, k);
        pieces.entry(r).or_default().push(quads[k]);
    }
    pieces
        .into_values()
        .map(|piece| {
            let mut normal = Vec3::ZERO;
            let mut centre = Vec3::ZERO;
            let mut count = 0.0;
            let first = x[grid.boundary[piece[0]].0[0]];
            let (mut lo, mut hi) = (first, first);
            for &b in &piece {
                let q = grid.boundary[b].0;
                normal = normal + (x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]);
                for &v in &q {
                    centre = centre + x[v];
                    count += 1.0;
                    lo = Vec3::new(lo.x.min(x[v].x), lo.y.min(x[v].y), lo.z.min(x[v].z));
                    hi = Vec3::new(hi.x.max(x[v].x), hi.y.max(x[v].y), hi.z.max(x[v].z));
                }
            }
            let plane = unit(normal).and_then(|normal| {
                let point = centre / count;
                let scale = (hi - lo).length().max(f64::MIN_POSITIVE);
                piece
                    .iter()
                    .flat_map(|&b| grid.boundary[b].0)
                    .all(|v| (x[v] - point).dot(normal).abs() <= 1e-9 * scale)
                    .then_some(PlaneOf { point, normal })
            });
            (piece, plane)
        })
        .collect()
}

/// The freedom of every node: fixed on any boundary face that is not on a
/// planar sliding patch; in the plane of one sliding plane, on the line of
/// two, fixed at three or more; free inside.
fn freedoms(grid: &BlockGrid, sliding: &[usize]) -> Vec<Freedom> {
    let n = grid.points.len();
    let mut plane_of: Vec<Option<PlaneOf>> = vec![None; grid.boundary.len()];
    for &p in sliding {
        for (piece, plane) in patch_planes(grid, p) {
            for b in piece {
                plane_of[b] = plane;
            }
        }
    }
    let mut fixed = vec![false; n];
    // the nodes of a face at a T-junction (BS-21) stay: the fine side's
    // nodes must stay on the coarse face
    for (b, faces) in grid.junction_faces.iter().enumerate() {
        let cells = grid.blocks[b].cells;
        for (f, &(axis, side, u, w)) in BLOCK_FACES.iter().enumerate() {
            if !faces[f] {
                continue;
            }
            for a in 0..=cells[u] {
                for c in 0..=cells[w] {
                    let mut ijk = [0; 3];
                    ijk[axis] = side * cells[axis];
                    ijk[u] = a;
                    ijk[w] = c;
                    fixed[grid.block_corner(b, ijk[0], ijk[1], ijk[2])] = true;
                }
            }
        }
    }
    let mut on: Vec<Vec<PlaneOf>> = vec![Vec::new(); n];
    for (b, &(q, _, _)) in grid.boundary.iter().enumerate() {
        match plane_of[b] {
            None => q.iter().for_each(|&v| fixed[v] = true),
            Some(pl) => {
                for &v in &q {
                    let same = on[v].iter().any(|o| {
                        o.normal.cross(pl.normal).length() < 1e-9
                            && (o.point - pl.point).dot(pl.normal).abs() < 1e-9
                    });
                    if !same {
                        on[v].push(pl);
                    }
                }
            }
        }
    }
    (0..n)
        .map(|v| {
            if fixed[v] {
                return Freedom::Fixed;
            }
            match on[v].as_slice() {
                [] => Freedom::Free,
                [p] => {
                    let (a, b) = tangents(p.normal);
                    Freedom::Plane(a, b)
                }
                [p, q] => match unit(p.normal.cross(q.normal)) {
                    Some(t) => Freedom::Line(t),
                    None => Freedom::Fixed,
                },
                _ => Freedom::Fixed,
            }
        })
        .collect()
}

/// Hexahedron corners that make one thread worth starting.
const CORNERS_PER_THREAD: usize = 20_000;

/// Steps in a row that lower the energy by less than 1e-10 of it end the
/// L-BFGS run of one ε.
const STALL_STEPS: usize = 5;

/// ε of a valid grid relative to its smallest corner det J: the barrier at
/// det J = 0 without changing the energy of the valid corners.
const BARRIER: f64 = 1e-3;

/// Wall nodes whose wall quads meet at a larger angle are corners: they get
/// no wall terms and are not measured.
const SHARP_WALL_DEG: f64 = 30.0;

/// One hexahedron corner: the corner node, its three neighbours along the
/// local axes with the sign of each edge, and the inverse target lengths.
#[derive(Clone, Copy, Debug)]
struct Corner {
    node: usize,
    nb: [usize; 3],
    sign: [f64; 3],
    inv_h: [f64; 3],
}

/// A wall node, its off-wall neighbour, the wall normal (into the domain)
/// and the target first spacing.
#[derive(Clone, Copy, Debug)]
struct WallLine {
    wall: usize,
    off: usize,
    normal: Vec3,
    spacing: f64,
}

fn corners(grid: &BlockGrid) -> Vec<Corner> {
    let x = &grid.points;
    let mut out = Vec::with_capacity(grid.hexes.len() * 8);
    for h in &grid.hexes {
        let p = h.map(|v| x[v]);
        for slot in 0..8 {
            let c = slot_corner(slot);
            let e = corner_edges(&p, slot);
            let mut nb = [0; 3];
            let mut sign = [0.0; 3];
            let mut inv_h = [0.0; 3];
            for axis in 0..3 {
                let mut o = c;
                o[axis] = 1 - c[axis];
                nb[axis] = h[corner_slot(o[0], o[1], o[2])];
                sign[axis] = if c[axis] == 0 { 1.0 } else { -1.0 };
                inv_h[axis] = 1.0 / e[axis].length();
            }
            out.push(Corner {
                node: h[slot],
                nb,
                sign,
                inv_h,
            });
        }
    }
    out
}

/// The wall lines: for every node of a wall quad, the hexahedron edge of
/// the quad's owner that leaves the wall there. The normal is the mean of
/// the wall quads' normals at the node, turned into the domain.
fn wall_lines(grid: &BlockGrid, walls: &[usize]) -> Vec<WallLine> {
    let x = &grid.points;
    let mut normal: HashMap<usize, Vec3> = HashMap::new();
    let mut quad_normals: HashMap<usize, Vec<Vec3>> = HashMap::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for &(q, patch, owner) in &grid.boundary {
        if !walls.contains(&patch) {
            continue;
        }
        // boundary quads are wound outward
        let n = (x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]);
        for &v in &q {
            quad_normals.entry(v).or_default().extend(unit(n));
        }
        let h = grid.hexes[owner];
        for &v in &q {
            let sum = normal.entry(v).or_insert(Vec3::ZERO);
            *sum = *sum - n;
            let Some(slot) = h.iter().position(|&w| w == v) else {
                continue;
            };
            let c = slot_corner(slot);
            for axis in 0..3 {
                let mut o = c;
                o[axis] = 1 - c[axis];
                let w = h[corner_slot(o[0], o[1], o[2])];
                if !q.contains(&w) {
                    pairs.push((v, w));
                }
            }
        }
    }
    pairs.sort_unstable();
    pairs.dedup();
    // an edge that runs from one wall to another (a duct corner) is not an
    // off-wall line
    pairs.retain(|&(_, w)| !normal.contains_key(&w));
    // at a sharp wall corner (a trailing edge) the wall has no normal
    let sharp = SHARP_WALL_DEG.to_radians().cos();
    pairs.retain(|(v, _)| {
        let ns = &quad_normals[v];
        ns.iter().all(|a| ns.iter().all(|b| a.dot(*b) >= sharp))
    });
    pairs
        .into_iter()
        .filter_map(|(v, w)| {
            let n = unit(normal[&v])?;
            Some(WallLine {
                wall: v,
                off: w,
                normal: n,
                spacing: (x[w] - x[v]).length(),
            })
        })
        .collect()
}

/// χ(D, ε) and dχ/dD.
fn chi(d: f64, eps: f64) -> (f64, f64) {
    let s = (eps * eps + d * d).sqrt();
    let c = 0.5 * (d + s);
    (c, if s > 0.0 { c / s } else { 0.5 })
}

/// Energy of one corner and its derivative by the three edges.
fn corner_energy(e: [Vec3; 3], inv_h: [f64; 3], lambda: f64, eps: f64) -> (f64, [Vec3; 3], f64) {
    let m = [e[0] * inv_h[0], e[1] * inv_h[1], e[2] * inv_h[2]];
    let t = m[0].dot(m[0]) + m[1].dot(m[1]) + m[2].dot(m[2]);
    let dd = [m[1].cross(m[2]), m[2].cross(m[0]), m[0].cross(m[1])];
    let d = m[0].dot(dd[0]);
    let (c, dc) = chi(d, eps);
    let c23 = c.powf(2.0 / 3.0);
    let f = t / c23;
    let g = (d * d + 1.0) / c;
    let energy = f + lambda * g;
    let de_dt = 1.0 / c23;
    let de_dd = -(2.0 / 3.0) * f / c * dc + lambda * (2.0 * d / c - g / c * dc);
    let mut grad = [Vec3::ZERO; 3];
    for i in 0..3 {
        grad[i] = (m[i] * (2.0 * de_dt) + dd[i] * de_dd) * inv_h[i];
    }
    (energy, grad, d)
}

struct Problem<'a> {
    x0: Vec<Vec3>,
    freedom: Vec<Freedom>,
    /// First free coordinate of each node.
    offset: Vec<usize>,
    dofs: usize,
    corners: &'a [Corner],
    walls: &'a [WallLine],
    lambda: f64,
    wall_weight: f64,
    spacing_weight: f64,
    threads: usize,
}

impl Problem<'_> {
    fn positions(&self, u: &[f64]) -> Vec<Vec3> {
        let mut x = self.x0.clone();
        for (v, f) in self.freedom.iter().enumerate() {
            let b = f.basis();
            for k in 0..f.dofs() {
                x[v] = x[v] + b[k] * u[self.offset[v] + k];
            }
        }
        x
    }

    /// Energy, its gradient by the free coordinates, and the smallest
    /// corner det J.
    fn evaluate(&self, u: &[f64], eps: f64) -> (f64, Vec<f64>, f64) {
        let x = self.positions(u);
        let n = x.len();
        let chunk = self.corners.len().div_ceil(self.threads.max(1)).max(1);
        let parts: Vec<(f64, Vec<Vec3>, f64)> = std::thread::scope(|scope| {
            let handles: Vec<_> = self
                .corners
                .chunks(chunk)
                .map(|cs| {
                    let x = &x;
                    scope.spawn(move || {
                        let mut g = vec![Vec3::ZERO; n];
                        let mut energy = 0.0;
                        let mut dmin = f64::INFINITY;
                        for c in cs {
                            let o = x[c.node];
                            let e = [0, 1, 2].map(|a| (x[c.nb[a]] - o) * c.sign[a]);
                            let (ec, de, d) = corner_energy(e, c.inv_h, self.lambda, eps);
                            energy += ec;
                            dmin = dmin.min(d);
                            for a in 0..3 {
                                let ga = de[a] * c.sign[a];
                                g[c.nb[a]] = g[c.nb[a]] + ga;
                                g[c.node] = g[c.node] - ga;
                            }
                        }
                        (energy, g, dmin)
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(|h| {
                    h.join()
                        .unwrap_or((f64::NAN, vec![Vec3::ZERO; n], f64::NAN))
                })
                .collect()
        });
        let mut energy = 0.0;
        let mut dmin = f64::INFINITY;
        let mut g = vec![Vec3::ZERO; n];
        for (e, part, d) in parts {
            energy += e;
            dmin = dmin.min(d);
            for (a, b) in g.iter_mut().zip(part) {
                *a = *a + b;
            }
        }
        for w in self.walls {
            let e = x[w.off] - x[w.wall];
            let l = e.length();
            if l <= 0.0 || !l.is_finite() {
                energy = f64::INFINITY;
                continue;
            }
            let c = e.dot(w.normal) / l;
            energy += self.wall_weight * (1.0 - c);
            let dc = (w.normal - e * (c / l)) / l;
            let ln = (l / w.spacing).ln();
            energy += self.spacing_weight * ln * ln;
            let dl = e * (2.0 * ln / (l * l));
            let ge = dl * self.spacing_weight - dc * self.wall_weight;
            g[w.off] = g[w.off] + ge;
            g[w.wall] = g[w.wall] - ge;
        }
        let mut gu = vec![0.0; self.dofs];
        for (v, f) in self.freedom.iter().enumerate() {
            let b = f.basis();
            for k in 0..f.dofs() {
                gu[self.offset[v] + k] = b[k].dot(g[v]);
            }
        }
        (energy, gu, dmin)
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Smooth the grid in place.
pub fn smooth_variational(
    grid: &mut BlockGrid,
    options: &VariationalOptions,
) -> Result<Variational, String> {
    let threads = match options.threads {
        0 => std::thread::available_parallelism().map_or(1, usize::from),
        t => t,
    };
    let sliding: Vec<usize> = if options.slide_planar {
        let mut all: Vec<usize> = grid.boundary.iter().map(|b| b.1).collect();
        all.sort_unstable();
        all.dedup();
        all
    } else {
        options.sliding_patches.clone()
    };
    let freedom = freedoms(grid, &sliding);
    let mut offset = vec![0; freedom.len()];
    let mut dofs = 0;
    for (v, f) in freedom.iter().enumerate() {
        offset[v] = dofs;
        dofs += f.dofs();
    }
    let corners = corners(grid);
    // a thread per CORNERS_PER_THREAD corners at most: starting threads
    // costs more than small grids gain
    let threads = threads.min(corners.len() / CORNERS_PER_THREAD + 1);
    if corners
        .iter()
        .any(|c| c.inv_h.iter().any(|h| !h.is_finite()))
    {
        return Err("a hexahedron of the TFI grid has an edge of zero length".into());
    }
    let walls = wall_lines(grid, &options.wall_patches);
    let count = |k: usize| freedom.iter().filter(|f| f.dofs() == k).count();
    let problem = Problem {
        x0: grid.points.clone(),
        freedom: freedom.clone(),
        offset,
        dofs,
        corners: &corners,
        walls: &walls,
        lambda: options.lambda,
        wall_weight: if walls.is_empty() {
            0.0
        } else {
            options.wall_weight
        },
        spacing_weight: options.spacing_weight,
        threads,
    };
    let mut u = vec![0.0; dofs];
    let (_, _, d0) = problem.evaluate(&u, 0.0);
    // A valid start needs no regularisation beyond a thin barrier; a
    // folded start begins with ε = 1 (eq. 6 of the paper).
    let mut eps = if d0 > 0.0 { BARRIER * d0.min(1.0) } else { 1.0 };
    let (mut energy, mut g, mut dmin) = problem.evaluate(&u, eps);
    let energy_before = energy;
    let mut iterations = 0;
    let mut outer = 0;
    let mut converged = false;
    const MEMORY: usize = 8;
    while iterations < options.max_iterations && dofs > 0 {
        outer += 1;
        let start_energy = energy;
        let mut s_hist: Vec<Vec<f64>> = Vec::new();
        let mut y_hist: Vec<Vec<f64>> = Vec::new();
        let mut inner = 0;
        let mut stalled = 0;
        while inner < options.inner_iterations && iterations < options.max_iterations {
            // two-loop recursion
            let mut q = g.clone();
            let mut alpha = vec![0.0; s_hist.len()];
            for k in (0..s_hist.len()).rev() {
                let rho = 1.0 / dot(&y_hist[k], &s_hist[k]);
                alpha[k] = rho * dot(&s_hist[k], &q);
                for (qi, yi) in q.iter_mut().zip(&y_hist[k]) {
                    *qi -= alpha[k] * yi;
                }
            }
            let gamma = match (s_hist.last(), y_hist.last()) {
                (Some(s), Some(y)) => dot(s, y) / dot(y, y),
                _ => {
                    // first step: move the worst node by about 1 % of its
                    // shortest edge scale
                    let gmax = g.iter().fold(0.0f64, |a, b| a.max(b.abs()));
                    let hmin = corners
                        .iter()
                        .flat_map(|c| c.inv_h)
                        .fold(0.0f64, f64::max)
                        .recip();
                    if gmax > 0.0 { 0.01 * hmin / gmax } else { 0.0 }
                }
            };
            q.iter_mut().for_each(|v| *v *= gamma);
            for k in 0..s_hist.len() {
                let rho = 1.0 / dot(&y_hist[k], &s_hist[k]);
                let beta = rho * dot(&y_hist[k], &q);
                for (qi, si) in q.iter_mut().zip(&s_hist[k]) {
                    *qi += (alpha[k] - beta) * si;
                }
            }
            let mut dir: Vec<f64> = q.iter().map(|v| -v).collect();
            let mut slope = dot(&g, &dir);
            if slope.is_nan() || slope >= 0.0 {
                dir = g.iter().map(|v| -v * gamma.abs().max(1e-30)).collect();
                slope = dot(&g, &dir);
                s_hist.clear();
                y_hist.clear();
            }
            if slope.is_nan() || slope >= 0.0 {
                break;
            }
            let mut step = 1.0;
            let mut accepted = None;
            for _ in 0..40 {
                let trial: Vec<f64> = u.iter().zip(&dir).map(|(a, d)| a + step * d).collect();
                let (e, gt, dt) = problem.evaluate(&trial, eps);
                if e.is_finite() && e <= energy + 1e-4 * step * slope {
                    accepted = Some((trial, e, gt, dt));
                    break;
                }
                step *= 0.5;
            }
            iterations += 1;
            inner += 1;
            let Some((trial, e, gt, dt)) = accepted else {
                // a stale curvature model: restart from steepest descent
                // once before giving up on this ε
                if s_hist.is_empty() {
                    break;
                }
                s_hist.clear();
                y_hist.clear();
                continue;
            };
            let s: Vec<f64> = trial.iter().zip(&u).map(|(a, b)| a - b).collect();
            let y: Vec<f64> = gt.iter().zip(&g).map(|(a, b)| a - b).collect();
            let sy = dot(&s, &y);
            let small = energy - e <= 1e-10 * energy.abs();
            u = trial;
            g = gt;
            energy = e;
            dmin = dt;
            if sy > 1e-16 * dot(&y, &y).sqrt() * dot(&s, &s).sqrt() {
                s_hist.push(s);
                y_hist.push(y);
                if s_hist.len() > MEMORY {
                    s_hist.remove(0);
                    y_hist.remove(0);
                }
            }
            stalled = if small { stalled + 1 } else { 0 };
            if stalled >= STALL_STEPS {
                break;
            }
        }
        // ε update (eq. 6 of the paper)
        let sigma = (1.0 - energy / start_energy).max(0.1);
        let decrease = (start_energy - energy) / start_energy.abs().max(f64::MIN_POSITIVE);
        let barrier = BARRIER * dmin.min(1.0);
        // done once valid, behind a thin barrier, and settled
        if dmin > 0.0 && eps <= barrier * (1.0 + 1e-9) && decrease < options.tolerance {
            converged = true;
            break;
        }
        let new_eps = if dmin < 0.0 {
            let r = (dmin * dmin + eps * eps).sqrt();
            (1.0 - sigma * r / (dmin.abs() + r)) * eps
        } else {
            (1.0 - sigma) * eps
        };
        // a valid grid keeps a thin barrier
        eps = if dmin > 0.0 {
            new_eps.max(barrier)
        } else {
            new_eps
        };
        let (e, gn, dn) = problem.evaluate(&u, eps);
        energy = e;
        g = gn;
        dmin = dn;
    }
    if !energy.is_finite() {
        return Err("the variational energy is not finite".into());
    }
    let (_, _, d_after) = problem.evaluate(&u, 0.0);
    grid.points = problem.positions(&u);
    Ok(Variational {
        iterations,
        outer_steps: outer,
        converged: converged || dofs == 0,
        energy_before,
        energy_after: energy,
        min_det_before: d0,
        min_det_after: d_after,
        epsilon: eps,
        free_nodes: count(3),
        plane_nodes: count(2),
        line_nodes: count(1),
        fixed_nodes: count(0),
        wall_lines: walls.len(),
        threads,
    })
}

/// Deviation of the first grid line off a wall from the wall normal, in
/// degrees (largest, mean), over the wall nodes that touch no boundary
/// patch other than walls and the `symmetry` patches.
pub fn wall_angles(grid: &BlockGrid, walls: &[usize], symmetry: &[usize]) -> (f64, f64) {
    let mut rim = vec![false; grid.points.len()];
    for &(q, patch, _) in &grid.boundary {
        if !walls.contains(&patch) && !symmetry.contains(&patch) {
            q.iter().for_each(|&v| rim[v] = true);
        }
    }
    let x = &grid.points;
    let (mut max, mut sum, mut n) = (0.0f64, 0.0, 0usize);
    for w in wall_lines(grid, walls) {
        if rim[w.wall] {
            continue;
        }
        let e = x[w.off] - x[w.wall];
        let deg = (e.dot(w.normal) / e.length())
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        max = max.max(deg);
        sum += deg;
        n += 1;
    }
    (max, if n > 0 { sum / n as f64 } else { 0.0 })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the analytic gradient of the energy (corners and wall
    /// terms, through the plane and line coordinates) matches central
    /// differences. A wrong sign or factor in any term breaks the descent
    /// direction, which no grid-level test pins down to one term.
    #[test]
    fn gradient_matches_differences() {
        let t = super::super::templates::channel([1.0, 0.5, 0.3], [3, 3, 3], Some(0.05))
            .unwrap()
            .topology;
        let mut grid = super::super::build(&t).unwrap();
        // a wobble keeps every corner valid but far from its target
        for (k, p) in grid.points.iter_mut().enumerate() {
            let f = k as f64;
            *p = *p + Vec3::new((0.7 * f).sin(), (1.3 * f).cos(), (2.1 * f).sin()) * 0.01;
        }
        let walls: Vec<usize> = (0..t.patches.len()).collect();
        let all: Vec<usize> = walls.clone();
        let freedom = freedoms(&grid, &all);
        let mut offset = vec![0; freedom.len()];
        let mut dofs = 0;
        for (v, f) in freedom.iter().enumerate() {
            offset[v] = dofs;
            dofs += f.dofs();
        }
        let corners = corners(&grid);
        let wl = wall_lines(&grid, &[2]);
        assert!(!wl.is_empty());
        let problem = Problem {
            x0: grid.points.clone(),
            freedom,
            offset,
            dofs,
            corners: &corners,
            walls: &wl,
            lambda: 0.7,
            wall_weight: 3.0,
            spacing_weight: 2.0,
            threads: 2,
        };
        let u: Vec<f64> = (0..dofs).map(|k| 0.003 * (k as f64 * 0.37).sin()).collect();
        let eps = 0.05;
        let (_, g, _) = problem.evaluate(&u, eps);
        let h = 1e-6;
        for k in (0..dofs).step_by(7) {
            let mut a = u.clone();
            let mut b = u.clone();
            a[k] += h;
            b[k] -= h;
            let fd = (problem.evaluate(&a, eps).0 - problem.evaluate(&b, eps).0) / (2.0 * h);
            assert!(
                (fd - g[k]).abs() <= 1e-5 * (1.0 + fd.abs()),
                "coordinate {k}: {fd} against {}",
                g[k]
            );
        }
    }
}
