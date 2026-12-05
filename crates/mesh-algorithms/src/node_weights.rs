//! Node weights that carry the motion of a body into a mesh of polyhedral
//! cells (MOT-18, `research/motion-node-weights.md`).
//!
//! A weight field is 1 on the nodes that move with the body, 0 on the
//! nodes that stay, and is found for every other node by one of five
//! methods, the candidates of the benchmark:
//!
//! * [`Method::Harmonic`]: the Laplace equation, the harmonic coordinates
//!   of Joshi et al. (2007) and the Laplace mesh motion of Löhner & Yang
//!   (1996) in one.
//! * [`Method::Graded`]: the Laplace equation with a diffusivity that
//!   grows towards the held walls (Jasak & Tuković 2006), so the cells
//!   there move almost rigidly.
//! * [`Method::Biharmonic`]: the smoothest field with the given values,
//!   the bounded biharmonic weights of Jacobson et al. (2011) without
//!   their bounds and the biharmonic mesh motion of Helenbrook (2003).
//! * [`Method::Rbf`]: radial basis functions over a sample of the held
//!   nodes (de Boer, van der Schoot & Bijl 2007) with the nearest-node
//!   correction of Rendall & Allen (2010).
//! * [`Method::Idw`]: inverse distance weighting over the held boundary
//!   faces (Witteveen & Bijl 2009; Luke, Collins & Blades 2012).
//!
//! The three equations are solved with linear finite elements on the
//! tetrahedra that define a cell's volume in this code base: (cell
//! centre, face node average, two neighbouring face nodes). The face and
//! cell centres are unknowns of their own beside the nodes (the virtual
//! vertices of the polygon Laplacian of Bunge et al. 2020, here kept
//! instead of eliminated), so a linear field is reproduced exactly on
//! cells of any shape.

use std::sync::atomic::{AtomicUsize, Ordering};

use mesh_core::geometry::Vec3;

use crate::fields::multigrid::{self, Multigrid, Reduced};
use crate::fields::sparse::Csr;
use crate::fields::tet_gradients;
use crate::neighbours::KdTree;

/// A mesh of polyhedral cells as the weight solvers see it.
pub trait Polyhedra: Sync {
    fn points(&self) -> &[Vec3];
    fn cell_count(&self) -> usize;
    fn face_count(&self) -> usize;
    /// The nodes of a face in order around it.
    fn face(&self, f: usize) -> &[usize];
    fn owner(&self, f: usize) -> usize;
    /// `None` for a boundary face.
    fn neighbour(&self, f: usize) -> Option<usize>;
}

/// How the weights of the free nodes are found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Method {
    Harmonic,
    /// Diffusivity `1 / d^exponent`, d the distance to the nearest held node.
    Graded {
        exponent: f64,
    },
    Biharmonic,
    /// At most `centres` of the held nodes carry a basis function
    /// (Wendland C2) of the radius `support` times the size of the mesh.
    Rbf {
        centres: usize,
        support: f64,
    },
    /// Weight `(L/r)^3 + (near L/r)^5` of a held face at distance r, L
    /// half the size of the mesh.
    Idw {
        near: f64,
    },
}

impl Method {
    /// The name in settings and reports.
    pub fn name(&self) -> &'static str {
        match self {
            Self::Harmonic => "harmonic",
            Self::Graded { .. } => "graded",
            Self::Biharmonic => "biharmonic",
            Self::Rbf { .. } => "rbf",
            Self::Idw { .. } => "idw",
        }
    }
}

/// What a solve gave.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Outcome {
    /// One weight per point, from 0 to 1; the held points have their value.
    pub weights: Vec<f64>,
    /// The smallest and the largest weight of a free point before the
    /// weights were limited to 0..1.
    pub raw_min: f64,
    pub raw_max: f64,
    /// Unknowns of the linear system, or evaluated points.
    pub unknowns: usize,
    pub iterations: usize,
    pub residual: f64,
    pub converged: bool,
    /// Basis functions (`Rbf`) or held faces (`Idw`) used.
    pub sources: usize,
}

/// Relative residual at which a solve stops.
const TOLERANCE: f64 = 1e-10;
/// The most iterations of a Laplace solve with the multigrid preconditioner.
const ITERATIONS: usize = 500;
/// The distance below which a tetrahedron counts as touching a held node,
/// relative to the size of the mesh ([`Method::Graded`]).
const NEAR: f64 = 1e-4;
/// The radius of the nearest-node correction of [`Method::Rbf`], relative
/// to the size of the mesh.
const CORRECTION: f64 = 0.05;

/// The tetrahedra of a mesh and the positions of their corners: the
/// points of the mesh, then one centre per face, then one per cell.
#[derive(Clone, Debug)]
pub struct Subdivision {
    pub position: Vec<Vec3>,
    pub points: usize,
    pub faces: usize,
    pub cells: usize,
    tets: Vec<[u32; 4]>,
    /// Per face: whether it is a boundary face.
    boundary: Vec<bool>,
    /// Half the diagonal of the bounding box of the points.
    pub size: f64,
}

fn mean(points: &[Vec3], ring: &[usize]) -> Vec3 {
    let mut sum = Vec3::ZERO;
    for &v in ring {
        sum = sum + points[v];
    }
    sum * (1.0 / ring.len().max(1) as f64)
}

impl Subdivision {
    pub fn new(mesh: &dyn Polyhedra) -> Result<Self, String> {
        let points = mesh.points();
        let (np, nf, nc) = (points.len(), mesh.face_count(), mesh.cell_count());
        let total = np + nf + nc;
        if u32::try_from(total).is_err() {
            return Err(format!(
                "{total} points, faces and cells are more than the weight solver numbers"
            ));
        }
        let mut position = Vec::with_capacity(total);
        position.extend_from_slice(points);
        // face centres, and a first cell centre as the mean of them
        let mut first = vec![(Vec3::ZERO, 0usize); nc];
        let mut edges = 0;
        for f in 0..nf {
            let ring = mesh.face(f);
            if ring.len() < 3 || ring.iter().any(|&v| v >= np) {
                return Err(format!(
                    "face {f} has fewer than three nodes or names a missing one"
                ));
            }
            let centre = mean(points, ring);
            position.push(centre);
            let sides = [Some(mesh.owner(f)), mesh.neighbour(f)];
            for c in sides.into_iter().flatten() {
                let Some(slot) = first.get_mut(c) else {
                    return Err(format!("face {f} names the missing cell {c}"));
                };
                slot.0 = slot.0 + centre;
                slot.1 += 1;
                edges += ring.len();
            }
        }
        let first: Vec<Vec3> = first
            .into_iter()
            .map(|(sum, n)| sum * (1.0 / n.max(1) as f64))
            .collect();
        // the centroid of every cell from its tetrahedra about that centre
        let mut volume = vec![0.0; nc];
        let mut moment = vec![Vec3::ZERO; nc];
        for f in 0..nf {
            let ring = mesh.face(f);
            let centre = position[np + f];
            let sides = [(Some(mesh.owner(f)), 1.0), (mesh.neighbour(f), -1.0)];
            for (c, sign) in sides {
                let Some(c) = c else { continue };
                let apex = first[c];
                for (k, &a) in ring.iter().enumerate() {
                    let b = ring[(k + 1) % ring.len()];
                    let (pa, pb) = (points[a], points[b]);
                    let v = sign * (centre - apex).dot((pa - apex).cross(pb - apex)) / 6.0;
                    volume[c] += v;
                    moment[c] = moment[c] + (apex + centre + pa + pb) * (0.25 * v);
                }
            }
        }
        for c in 0..nc {
            let centroid = moment[c] * (1.0 / volume[c]);
            position.push(if volume[c] > 0.0 && centroid.is_finite() {
                centroid
            } else {
                first[c]
            });
        }
        let mut tets = Vec::with_capacity(edges);
        let mut boundary = Vec::with_capacity(nf);
        for f in 0..nf {
            let ring = mesh.face(f);
            boundary.push(mesh.neighbour(f).is_none());
            let sides = [Some(mesh.owner(f)), mesh.neighbour(f)];
            for c in sides.into_iter().flatten() {
                for (k, &a) in ring.iter().enumerate() {
                    let b = ring[(k + 1) % ring.len()];
                    tets.push([(np + nf + c) as u32, (np + f) as u32, a as u32, b as u32]);
                }
            }
        }
        let (mut low, mut high) = (Vec3::ZERO, Vec3::ZERO);
        if let Some(&p) = points.first() {
            (low, high) = (p, p);
        }
        for p in points {
            low = Vec3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
            high = Vec3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
        }
        Ok(Self {
            position,
            points: np,
            faces: nf,
            cells: nc,
            tets,
            boundary,
            size: 0.5 * (high - low).length(),
        })
    }

    /// The number of unknowns: points, face centres and cell centres.
    pub fn unknowns(&self) -> usize {
        self.position.len()
    }

    /// The stiffness matrix of the Laplace operator with one coefficient
    /// per tetrahedron (1 without), and the lumped mass of every unknown.
    pub fn stiffness(&self, coefficient: Option<&[f64]>) -> (Csr, Vec<f64>) {
        let n = self.unknowns();
        let mut mass = vec![0.0; n];
        let mut entries = Vec::with_capacity(self.tets.len() * 16);
        for (k, tet) in self.tets.iter().enumerate() {
            let corners = tet.map(|v| self.position[v as usize]);
            let Some((gradients, volume)) = tet_gradients(corners) else {
                continue;
            };
            let scale = volume * coefficient.map_or(1.0, |c| c[k]);
            for a in 0..4 {
                mass[tet[a] as usize] += 0.25 * volume;
                for b in 0..4 {
                    entries.push((
                        tet[a] as usize,
                        tet[b] as usize,
                        scale * gradients[a].dot(gradients[b]),
                    ));
                }
            }
        }
        // an unknown without a tetrahedron keeps the matrix regular
        for (i, m) in mass.iter().enumerate() {
            if *m <= 0.0 {
                entries.push((i, i, 1.0));
            }
        }
        (Csr::from_triplets(n, entries), mass)
    }

    /// The values the unknowns are held at, from those of the points: a
    /// boundary face whose nodes are all held is held at their mean, an
    /// unknown without a tetrahedron at 0, every other one is free.
    pub fn held(
        &self,
        mesh: &dyn Polyhedra,
        fixed: &[Option<f64>],
        mass: &[f64],
    ) -> Vec<Option<f64>> {
        let mut held = Vec::with_capacity(self.unknowns());
        held.extend_from_slice(fixed);
        for (f, &on_boundary) in self.boundary.iter().enumerate().take(self.faces) {
            let ring = mesh.face(f);
            let values: Option<f64> = ring.iter().map(|&v| fixed[v]).sum();
            held.push(match values {
                Some(sum) if on_boundary => Some(sum / ring.len() as f64),
                _ => None,
            });
        }
        held.resize(self.unknowns(), None);
        for (h, m) in held.iter_mut().zip(mass) {
            if *m <= 0.0 && h.is_none() {
                *h = Some(0.0);
            }
        }
        held
    }
}

/// Run `work(i)` for every i below `n` on the threads of the machine and
/// give the results in order.
fn parallel<T: Send + Clone + Default>(n: usize, work: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    const CHUNK: usize = 256;
    let threads = std::thread::available_parallelism()
        .map_or(1, usize::from)
        .min(n / CHUNK + 1);
    let next = AtomicUsize::new(0);
    let run = || {
        let mut done = Vec::new();
        loop {
            let from = next.fetch_add(CHUNK, Ordering::Relaxed);
            if from >= n {
                break;
            }
            for i in from..(from + CHUNK).min(n) {
                done.push((i, work(i)));
            }
        }
        done
    };
    let parts: Vec<Vec<(usize, T)>> = if threads <= 1 {
        vec![run()]
    } else {
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..threads).map(|_| scope.spawn(run)).collect();
            handles
                .into_iter()
                .map(|h| h.join().unwrap_or_default())
                .collect()
        })
    };
    let mut result = vec![T::default(); n];
    let mut seen = vec![false; n];
    for (i, value) in parts.into_iter().flatten() {
        result[i] = value;
        seen[i] = true;
    }
    // a thread that was lost leaves its part to this one
    for i in 0..n {
        if !seen[i] {
            result[i] = work(i);
        }
    }
    result
}

/// The Wendland C2 function of compact support: 1 at 0, 0 from 1 on.
fn wendland(x: f64) -> f64 {
    if x >= 1.0 {
        0.0
    } else {
        let one = 1.0 - x;
        one * one * one * one * (4.0 * x + 1.0)
    }
}

/// Solve `a x = b` for a symmetric positive definite matrix stored by
/// rows (Cholesky); `None` when it is not positive definite in floating
/// point.
fn cholesky_solve(mut a: Vec<f64>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for j in 0..n {
        let mut d = a[j * n + j];
        for k in 0..j {
            d -= a[j * n + k] * a[j * n + k];
        }
        if d <= 0.0 || !d.is_finite() {
            return None;
        }
        let d = d.sqrt();
        a[j * n + j] = d;
        for i in j + 1..n {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = s / d;
        }
    }
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= a[i * n + k] * b[k];
        }
        b[i] = s / a[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in i + 1..n {
            s -= a[k * n + i] * b[k];
        }
        b[i] = s / a[i * n + i];
    }
    Some(b)
}

/// A solver for the weights of one mesh. The tetrahedra and the matrix of
/// the plain Laplace operator are built once and serve every body.
pub struct NodeWeights<'a> {
    mesh: &'a dyn Polyhedra,
    sub: Subdivision,
    plain: Option<(Csr, Vec<f64>)>,
}

impl<'a> NodeWeights<'a> {
    pub fn new(mesh: &'a dyn Polyhedra) -> Result<Self, String> {
        Ok(Self {
            mesh,
            sub: Subdivision::new(mesh)?,
            plain: None,
        })
    }

    pub fn subdivision(&self) -> &Subdivision {
        &self.sub
    }

    fn plain(&mut self) -> &(Csr, Vec<f64>) {
        let sub = &self.sub;
        self.plain.get_or_insert_with(|| sub.stiffness(None))
    }

    /// The weights of every point for the held values `fixed` (one entry
    /// per point: the value of a held point, `None` for a free one).
    pub fn solve(&mut self, fixed: &[Option<f64>], method: &Method) -> Result<Outcome, String> {
        let np = self.sub.points;
        if fixed.len() != np {
            return Err(format!(
                "{} held values for {np} points of the mesh",
                fixed.len()
            ));
        }
        if let Some(bad) = fixed.iter().flatten().find(|v| !(0.0..=1.0).contains(*v)) {
            return Err(format!("a held weight is {bad}, outside 0 to 1"));
        }
        let mut outcome = match method {
            Method::Harmonic => self.laplace(fixed, None),
            Method::Graded { exponent } => self.laplace(fixed, Some(*exponent)),
            Method::Biharmonic => self.biharmonic(fixed),
            Method::Rbf { centres, support } => self.rbf(fixed, *centres, *support)?,
            Method::Idw { near } => self.idw(fixed, *near),
        };
        outcome.weights.truncate(np);
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for (w, held) in outcome.weights.iter_mut().zip(fixed) {
            match held {
                Some(value) => *w = *value,
                None => {
                    if !w.is_finite() {
                        return Err(format!(
                            "the {} weights are not finite at a point",
                            method.name()
                        ));
                    }
                    low = low.min(*w);
                    high = high.max(*w);
                    *w = w.clamp(0.0, 1.0);
                }
            }
        }
        if low > high {
            (low, high) = (0.0, 0.0);
        }
        outcome.raw_min = low;
        outcome.raw_max = high;
        Ok(outcome)
    }

    fn laplace(&mut self, fixed: &[Option<f64>], exponent: Option<f64>) -> Outcome {
        let n = self.sub.unknowns();
        let (matrix, held) = match exponent {
            None => {
                let mesh = self.mesh;
                let mass = self.plain().1.clone();
                let held = self.sub.held(mesh, fixed, &mass);
                (None, held)
            }
            Some(exponent) => {
                let mass = self.plain().1.clone();
                let held = self.sub.held(self.mesh, fixed, &mass);
                let distance = self.distance(&held);
                let near = NEAR * self.sub.size;
                let coefficient: Vec<f64> = self
                    .sub
                    .tets
                    .iter()
                    .map(|tet| {
                        let d = tet.iter().map(|&v| distance[v as usize]).sum::<f64>() / 4.0;
                        (self.sub.size / (d + near)).powf(exponent)
                    })
                    .collect();
                (Some(self.sub.stiffness(Some(&coefficient)).0), held)
            }
        };
        let matrix = match &matrix {
            Some(graded) => graded,
            None => &self.plain().0,
        };
        let (weights, stats) =
            multigrid::solve(matrix, &vec![0.0; n], &held, TOLERANCE, ITERATIONS);
        Outcome {
            weights,
            unknowns: held.iter().filter(|h| h.is_none()).count(),
            iterations: stats.iterations,
            residual: stats.residual,
            converged: stats.converged,
            ..Outcome::default()
        }
    }

    /// The distance of every unknown to the nearest held one.
    fn distance(&self, held: &[Option<f64>]) -> Vec<f64> {
        let walls: Vec<Vec3> = held
            .iter()
            .zip(&self.sub.position)
            .filter(|(h, _)| h.is_some())
            .map(|(_, p)| *p)
            .collect();
        let tree = KdTree::new(&walls);
        let position = &self.sub.position;
        parallel(position.len(), &|i| {
            tree.closest(position[i])
                .map_or(self.sub.size, |k| (walls[k] - position[i]).length())
        })
    }

    /// Minimise the lumped square of the Laplacian, `w' L M^-1 L w`, over
    /// the free unknowns: the discrete biharmonic equation with the held
    /// values and no flux of the weight through any boundary.
    fn biharmonic(&mut self, fixed: &[Option<f64>]) -> Outcome {
        let mesh = self.mesh;
        let mass = self.plain().1.clone();
        let held = self.sub.held(mesh, fixed, &mass);
        let n = self.sub.unknowns();
        let matrix = &self.plain().0;
        let inverse_mass: Vec<f64> = mass
            .iter()
            .map(|m| if *m > 0.0 { 1.0 / m } else { 0.0 })
            .collect();
        // the Laplace system of the free unknowns: the start, and with its
        // multigrid cycle C the preconditioner C M C of L M^-1 L
        let reduced = Reduced::new(matrix, &vec![0.0; n], &held);
        let hierarchy = Multigrid::new(&reduced.matrix);
        let free = &reduced.free;
        let scratch = std::cell::RefCell::new((vec![0.0; n], vec![0.0; n], vec![0.0; n]));
        // L M^-1 L of a vector that is zero at the held unknowns
        let apply = |v: &[f64], out: &mut [f64]| {
            let (full, first, second) = &mut *scratch.borrow_mut();
            full.fill(0.0);
            for (value, &i) in v.iter().zip(free) {
                full[i] = *value;
            }
            matrix.mul(full, first);
            for (s, m) in first.iter_mut().zip(&inverse_mass) {
                *s *= m;
            }
            matrix.mul(first, second);
            for (o, &i) in out.iter_mut().zip(free) {
                *o = second[i];
            }
        };
        let middle = std::cell::RefCell::new(vec![0.0; free.len()]);
        let precondition = |r: &[f64], z: &mut [f64]| {
            let t = &mut *middle.borrow_mut();
            hierarchy.cycle(r, t);
            for (t, &i) in t.iter_mut().zip(free) {
                *t *= mass[i];
            }
            hierarchy.cycle(t, z);
        };
        // right-hand side: minus the operator on the held values
        let given: Vec<f64> = held.iter().map(|h| h.unwrap_or(0.0)).collect();
        let mut first = vec![0.0; n];
        let mut second = vec![0.0; n];
        matrix.mul(&given, &mut first);
        for (s, m) in first.iter_mut().zip(&inverse_mass) {
            *s *= m;
        }
        matrix.mul(&first, &mut second);
        let rhs: Vec<f64> = free.iter().map(|&i| -second[i]).collect();
        // start from the harmonic weights
        let mut x = vec![0.0; free.len()];
        multigrid::conjugate_gradients(
            &|v, out| reduced.matrix.mul(v, out),
            &|r, z| hierarchy.cycle(r, z),
            &reduced.rhs,
            &mut x,
            1e-6,
            ITERATIONS,
        );
        let stats = multigrid::conjugate_gradients(
            &apply,
            &precondition,
            &rhs,
            &mut x,
            TOLERANCE,
            10 * ITERATIONS,
        );
        let mut weights = given;
        for (value, &i) in x.iter().zip(free) {
            weights[i] = *value;
        }
        Outcome {
            weights,
            unknowns: free.len(),
            iterations: stats.iterations,
            residual: stats.residual,
            converged: stats.converged,
            ..Outcome::default()
        }
    }

    fn rbf(&self, fixed: &[Option<f64>], centres: usize, support: f64) -> Result<Outcome, String> {
        let points = self.mesh.points();
        let held: Vec<usize> = (0..points.len()).filter(|&i| fixed[i].is_some()).collect();
        let value = |i: usize| fixed[i].unwrap_or(0.0);
        if held.is_empty() {
            return Ok(Outcome {
                weights: vec![0.0; points.len()],
                converged: true,
                ..Outcome::default()
            });
        }
        // a sample of the held points, each the farthest from the ones before
        let count = centres.clamp(1, held.len());
        let mut chosen = Vec::with_capacity(count);
        let mut far = vec![f64::INFINITY; held.len()];
        let mut next = 0;
        for _ in 0..count {
            chosen.push(held[next]);
            let centre = points[held[next]];
            let mut best = (0.0, next);
            for (k, &i) in held.iter().enumerate() {
                let d = (points[i] - centre).dot(points[i] - centre);
                far[k] = far[k].min(d);
                if far[k] > best.0 {
                    best = (far[k], k);
                }
            }
            if best.0 <= 0.0 {
                break;
            }
            next = best.1;
        }
        let m = chosen.len();
        let radius = support * 2.0 * self.sub.size;
        if radius.is_nan() || radius <= 0.0 {
            return Err("the support of the radial basis functions is not positive".into());
        }
        let kernel = |a: Vec3, b: Vec3| wendland((a - b).length() / radius);
        let mut matrix = vec![0.0; m * m];
        for (r, &i) in chosen.iter().enumerate() {
            for (c, &j) in chosen.iter().enumerate().take(r + 1) {
                matrix[r * m + c] = kernel(points[i], points[j]);
                matrix[c * m + r] = matrix[r * m + c];
            }
        }
        let values: Vec<f64> = chosen.iter().map(|&i| value(i)).collect();
        let coefficients = cholesky_solve(matrix, values).ok_or_else(|| {
            "the matrix of the radial basis functions is not positive definite; use fewer centres or a smaller support".to_string()
        })?;
        let interpolant = |p: Vec3| -> f64 {
            chosen
                .iter()
                .zip(&coefficients)
                .map(|(&i, c)| c * kernel(p, points[i]))
                .sum()
        };
        // what the sample misses at the other held points is carried to
        // the free points near them
        let walls: Vec<Vec3> = held.iter().map(|&i| points[i]).collect();
        let miss = parallel(held.len(), &|k| value(held[k]) - interpolant(walls[k]));
        let tree = KdTree::new(&walls);
        let reach = CORRECTION * 2.0 * self.sub.size;
        let weights = parallel(points.len(), &|i| {
            if fixed[i].is_some() {
                return value(i);
            }
            let p = points[i];
            let correction = tree
                .closest(p)
                .map_or(0.0, |k| miss[k] * wendland((walls[k] - p).length() / reach));
            interpolant(p) + correction
        });
        Ok(Outcome {
            weights,
            unknowns: points.len() - held.len(),
            converged: true,
            sources: m,
            ..Outcome::default()
        })
    }

    fn idw(&self, fixed: &[Option<f64>], near: f64) -> Outcome {
        let points = self.mesh.points();
        // the held boundary nodes with their share of the area of the
        // boundary faces around them. Nodes and not face centres: a node
        // of the first layer sits above a wall node, a small fraction of
        // the face size away, and must get the value of that node
        let mut share = vec![0.0; points.len()];
        for f in 0..self.sub.faces {
            if !self.sub.boundary[f] {
                continue;
            }
            let ring = self.mesh.face(f);
            let centre = self.sub.position[self.sub.points + f];
            let mut area = Vec3::ZERO;
            for (k, &a) in ring.iter().enumerate() {
                let b = ring[(k + 1) % ring.len()];
                area = area + (points[a] - centre).cross(points[b] - centre);
            }
            let part = 0.5 * area.length() / ring.len() as f64;
            for &v in ring {
                share[v] += part;
            }
        }
        let sources: Vec<(Vec3, f64, f64)> = fixed
            .iter()
            .enumerate()
            .filter_map(|(v, held)| held.map(|value| (points[v], share[v], value)))
            .filter(|s| s.1 > 0.0)
            .collect();
        let length = self.sub.size;
        let inner = (near * length).powi(5) / length.powi(3);
        let weights = parallel(points.len(), &|i| {
            if let Some(value) = fixed[i] {
                return value;
            }
            let p = points[i];
            let (mut top, mut bottom) = (0.0, 0.0);
            for (centre, area, value) in &sources {
                let r2 = (p - *centre).dot(p - *centre);
                if r2 <= 0.0 {
                    return *value;
                }
                let r = r2.sqrt();
                // (L/r)^3 + (near L/r)^5, without the common factor L^3
                let w = area * (1.0 / (r2 * r) + inner / (r2 * r2 * r));
                top += w * value;
                bottom += w;
            }
            if bottom > 0.0 { top / bottom } else { 0.0 }
        });
        Outcome {
            weights,
            unknowns: fixed.iter().filter(|h| h.is_none()).count(),
            converged: true,
            sources: sources.len(),
            ..Outcome::default()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Cubes between x = 0 and x = 1, `n` along each axis.
    struct Cubes {
        points: Vec<Vec3>,
        faces: Vec<Vec<usize>>,
        owner: Vec<usize>,
        neighbour: Vec<Option<usize>>,
        cells: usize,
    }

    impl Cubes {
        fn new(n: usize, position: &dyn Fn(f64, f64, f64) -> Vec3) -> Self {
            let m = n + 1;
            let id = |i: usize, j: usize, k: usize| i + m * (j + m * k);
            let cell = |i: usize, j: usize, k: usize| i + n * (j + n * k);
            let mut points = Vec::new();
            for k in 0..m {
                for j in 0..m {
                    for i in 0..m {
                        let s = 1.0 / n as f64;
                        points.push(position(i as f64 * s, j as f64 * s, k as f64 * s));
                    }
                }
            }
            let (mut faces, mut owner, mut neighbour) = (Vec::new(), Vec::new(), Vec::new());
            for k in 0..n {
                for j in 0..n {
                    for i in 0..n {
                        // the three faces on the low sides, and the high ones at the end
                        let low = [
                            (
                                i,
                                [
                                    id(i, j, k),
                                    id(i, j, k + 1),
                                    id(i, j + 1, k + 1),
                                    id(i, j + 1, k),
                                ],
                                (i.wrapping_sub(1), j, k),
                            ),
                            (
                                j,
                                [
                                    id(i, j, k),
                                    id(i + 1, j, k),
                                    id(i + 1, j, k + 1),
                                    id(i, j, k + 1),
                                ],
                                (i, j.wrapping_sub(1), k),
                            ),
                            (
                                k,
                                [
                                    id(i, j, k),
                                    id(i, j + 1, k),
                                    id(i + 1, j + 1, k),
                                    id(i + 1, j, k),
                                ],
                                (i, j, k.wrapping_sub(1)),
                            ),
                        ];
                        for (at, ring, other) in low {
                            faces.push(ring.to_vec());
                            owner.push(cell(i, j, k));
                            neighbour.push((at > 0).then(|| cell(other.0, other.1, other.2)));
                        }
                        let high = [
                            (
                                i,
                                [
                                    id(i + 1, j, k),
                                    id(i + 1, j + 1, k),
                                    id(i + 1, j + 1, k + 1),
                                    id(i + 1, j, k + 1),
                                ],
                            ),
                            (
                                j,
                                [
                                    id(i, j + 1, k),
                                    id(i, j + 1, k + 1),
                                    id(i + 1, j + 1, k + 1),
                                    id(i + 1, j + 1, k),
                                ],
                            ),
                            (
                                k,
                                [
                                    id(i, j, k + 1),
                                    id(i + 1, j, k + 1),
                                    id(i + 1, j + 1, k + 1),
                                    id(i, j + 1, k + 1),
                                ],
                            ),
                        ];
                        for (at, ring) in high {
                            if at + 1 == n {
                                faces.push(ring.to_vec());
                                owner.push(cell(i, j, k));
                                neighbour.push(None);
                            }
                        }
                    }
                }
            }
            Self {
                points,
                faces,
                owner,
                neighbour,
                cells: n * n * n,
            }
        }

        /// 0 on x = 0, 1 on x = 1, free between.
        fn plates(&self) -> Vec<Option<f64>> {
            self.points
                .iter()
                .map(|p| {
                    if p.x == 0.0 {
                        Some(0.0)
                    } else if p.x == 1.0 {
                        Some(1.0)
                    } else {
                        None
                    }
                })
                .collect()
        }
    }

    impl Polyhedra for Cubes {
        fn points(&self) -> &[Vec3] {
            &self.points
        }
        fn cell_count(&self) -> usize {
            self.cells
        }
        fn face_count(&self) -> usize {
            self.faces.len()
        }
        fn face(&self, f: usize) -> &[usize] {
            &self.faces[f]
        }
        fn owner(&self, f: usize) -> usize {
            self.owner[f]
        }
        fn neighbour(&self, f: usize) -> Option<usize> {
            self.neighbour[f]
        }
    }

    const METHODS: [Method; 5] = [
        Method::Harmonic,
        Method::Graded { exponent: 2.0 },
        Method::Biharmonic,
        Method::Rbf {
            centres: 400,
            support: 1.0,
        },
        Method::Idw { near: 0.25 },
    ];

    /// Cubes whose inner nodes are pushed about: no inner face is a
    /// rectangle, the two plates and the four side walls stay planes.
    fn skewed(x: f64, y: f64, z: f64) -> Vec3 {
        let inside = |t: f64| t * (1.0 - t);
        Vec3::new(
            x + 0.25 * inside(x) * (y - 0.3) * (0.6 - z),
            y + 0.3 * inside(y) * (x - 0.4) * (z + 0.2),
            z + 0.3 * inside(z) * (0.7 - x) * (y + 0.1),
        )
    }

    /// Keep: between two plates with free side walls the harmonic weight
    /// is the distance from the fixed plate, on cells of any shape. A
    /// wrong tetrahedron, a wrong face centre or a side wall that is held
    /// bends it; no other test compares a weight with a closed form.
    #[test]
    fn harmonic_weights_between_two_plates_are_linear() {
        let mesh = Cubes::new(6, &skewed);
        let fixed = mesh.plates();
        let mut solver = NodeWeights::new(&mesh).expect("subdivision");
        let outcome = solver.solve(&fixed, &Method::Harmonic).expect("weights");
        assert!(outcome.converged, "{outcome:?}");
        for (w, p) in outcome.weights.iter().zip(&mesh.points) {
            assert!((w - p.x).abs() < 1e-8, "weight {w} at x = {}", p.x);
        }
    }

    /// Keep: every method gives the held values exactly, weights from 0
    /// to 1 for every point and a field that rises from the fixed plate
    /// to the moving one. A method that leaves the range would make
    /// `motion.check` refuse the bundle it wrote.
    #[test]
    fn every_method_keeps_the_held_values_and_the_range() {
        let mesh = Cubes::new(6, &skewed);
        let fixed = mesh.plates();
        let mut solver = NodeWeights::new(&mesh).expect("subdivision");
        for method in &METHODS {
            let outcome = solver.solve(&fixed, method).expect("weights");
            assert!(outcome.converged, "{}: {outcome:?}", method.name());
            let (mut near, mut far, mut count) = (0.0, 0.0, 0);
            for ((w, held), p) in outcome.weights.iter().zip(&fixed).zip(&mesh.points) {
                assert!((0.0..=1.0).contains(w), "{}: {w}", method.name());
                if let Some(value) = held {
                    assert_eq!(w, value, "{}", method.name());
                } else if p.x < 0.3 {
                    near += w;
                    count += 1;
                } else if p.x > 0.7 {
                    far += w;
                }
            }
            assert!(
                count > 0 && near < 0.5 * far,
                "{}: {near} {far}",
                method.name()
            );
        }
    }

    /// Keep: the biharmonic and the graded weights are flatter at the
    /// plates than the harmonic ones (the cells at a wall move with it),
    /// which is what they are chosen for. Solving the plain Laplace
    /// equation in their place would pass every other test.
    #[test]
    fn biharmonic_and_graded_weights_are_flat_at_the_plates() {
        let mesh = Cubes::new(8, &|x, y, z| Vec3::new(x, y, z));
        let fixed = mesh.plates();
        let mut solver = NodeWeights::new(&mesh).expect("subdivision");
        let mut first_layer = |method: &Method| -> f64 {
            let outcome = solver.solve(&fixed, method).expect("weights");
            let layer: Vec<f64> = outcome
                .weights
                .iter()
                .zip(&mesh.points)
                .filter(|(_, p)| (p.x - 0.125).abs() < 1e-12)
                .map(|(w, _)| *w)
                .collect();
            layer.iter().sum::<f64>() / layer.len() as f64
        };
        let harmonic = first_layer(&Method::Harmonic);
        assert!((harmonic - 0.125).abs() < 1e-8, "{harmonic}");
        let biharmonic = first_layer(&Method::Biharmonic);
        let graded = first_layer(&Method::Graded { exponent: 2.0 });
        assert!(biharmonic < 0.6 * harmonic, "biharmonic {biharmonic}");
        assert!(graded < 0.6 * harmonic, "graded {graded}");
    }
}
