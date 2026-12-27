//! Periodic unit cells (PS-42, PS-43, PS-49): the solid of a few lattice periods
//! in a box, as a closed triangle surface, with its numbers.
//!
//! The field is sampled on a grid and each grid cube is split into six
//! tetrahedra along its main diagonal (the Kuhn, or Freudenthal, split:
//! on every cube face the split runs from the lowest to the highest
//! corner, so neighbouring cubes agree). Marching tetrahedra (Doi and
//! Koide, IEICE Trans. E74 (1991) 214–224) puts one vertex on each grid
//! edge whose ends differ in sign, shared by every triangle that uses the
//! edge, so the surface is watertight inside the box without any repair.
//! The box faces are closed by clipping the faces' own triangles (the
//! faces of the boundary tetrahedra) to the solid side, with the same
//! shared edge vertices: the whole solid is then a closed, consistently
//! oriented surface whose volume the divergence theorem gives exactly.

use std::collections::HashMap;

/// A triangle surface.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Surface {
    pub vertices: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
    /// How many of the first triangles lie on the field's zero set (the
    /// wetted walls); the rest close the box.
    pub wall_triangles: usize,
}

/// What to sample.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    /// Grid cubes along each axis.
    pub cubes: [usize; 3],
}

impl Grid {
    pub fn nodes(&self) -> usize {
        (self.cubes[0] + 1) * (self.cubes[1] + 1) * (self.cubes[2] + 1)
    }

    fn point(&self, i: usize, j: usize, k: usize) -> [f64; 3] {
        let ijk = [i, j, k];
        let mut p = [0.0; 3];
        for a in 0..3 {
            let t = ijk[a] as f64 / self.cubes[a] as f64;
            p[a] = self.lo[a] + t * (self.hi[a] - self.lo[a]);
        }
        p
    }
}

/// Sample `field` at every grid node, on all cores. Node `(i, j, k)` is at
/// index `i + nx (j + ny k)` with `nx = cubes[0] + 1`, `ny = cubes[1] + 1`.
pub fn sample<F: Fn([f64; 3]) -> f64 + Sync>(grid: &Grid, field: &F) -> Vec<f64> {
    let (nx, ny, nz) = (grid.cubes[0] + 1, grid.cubes[1] + 1, grid.cubes[2] + 1);
    let mut values = vec![0.0; nx * ny * nz];
    let threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(nz)
        .max(1);
    let layer = nx * ny;
    let per = nz.div_ceil(threads);
    std::thread::scope(|s| {
        for (c, chunk) in values.chunks_mut(per * layer).enumerate() {
            s.spawn(move || {
                for (n, v) in chunk.iter_mut().enumerate() {
                    let k = c * per + n / layer;
                    let j = (n % layer) / nx;
                    let i = n % nx;
                    let f = field(grid.point(i, j, k));
                    // A value of exactly zero counts as outside the solid,
                    // so every edge vertex lies strictly inside its edge or
                    // on its outside end.
                    *v = if f.is_nan() { 1.0 } else { f };
                }
            });
        }
    });
    values
}

/// The six Kuhn tetrahedra of a cube, as corner numbers `x + 2y + 4z`:
/// each walks from corner 0 to corner 7 adding one axis at a time.
const KUHN: [[usize; 4]; 6] = [
    [0, 1, 3, 7], // x, y, z
    [0, 1, 5, 7], // x, z, y
    [0, 2, 3, 7], // y, x, z
    [0, 2, 6, 7], // y, z, x
    [0, 4, 5, 7], // z, x, y
    [0, 4, 6, 7], // z, y, x
];

struct Builder<'a> {
    grid: &'a Grid,
    values: &'a [f64],
    vertices: Vec<[f64; 3]>,
    /// Per vertex the place it would have if every crossing were at the
    /// middle of its edge: triangles are turned by these, which are never
    /// degenerate, so a crossing that sits on a grid node (a zero-area
    /// triangle) still gets the orientation of its neighbours.
    combinatorial: Vec<[f64; 3]>,
    edge_vertex: HashMap<(usize, usize), u32>,
    node_vertex: HashMap<usize, u32>,
    triangles: Vec<[u32; 3]>,
}

impl Builder<'_> {
    fn nxyz(&self) -> [usize; 3] {
        [
            self.grid.cubes[0] + 1,
            self.grid.cubes[1] + 1,
            self.grid.cubes[2] + 1,
        ]
    }

    fn ijk(&self, n: usize) -> (usize, usize, usize) {
        let [nx, ny, _] = self.nxyz();
        (n % nx, (n / nx) % ny, n / (nx * ny))
    }

    fn pos(&self, n: usize) -> [f64; 3] {
        let (i, j, k) = self.ijk(n);
        self.grid.point(i, j, k)
    }

    fn inside(&self, n: usize) -> bool {
        self.values[n] < 0.0
    }

    /// The vertex where the field crosses zero on the grid edge `a`–`b`.
    fn edge(&mut self, a: usize, b: usize) -> u32 {
        let key = (a.min(b), a.max(b));
        if let Some(&v) = self.edge_vertex.get(&key) {
            return v;
        }
        let (fa, fb) = (self.values[key.0], self.values[key.1]);
        let t = (fa / (fa - fb)).clamp(0.0, 1.0);
        let (pa, pb) = (self.pos(key.0), self.pos(key.1));
        let p = [
            pa[0] + t * (pb[0] - pa[0]),
            pa[1] + t * (pb[1] - pa[1]),
            pa[2] + t * (pb[2] - pa[2]),
        ];
        let v = self.vertices.len() as u32;
        self.vertices.push(p);
        self.combinatorial.push([
            0.5 * (pa[0] + pb[0]),
            0.5 * (pa[1] + pb[1]),
            0.5 * (pa[2] + pb[2]),
        ]);
        self.edge_vertex.insert(key, v);
        v
    }

    fn node(&mut self, n: usize) -> u32 {
        if let Some(&v) = self.node_vertex.get(&n) {
            return v;
        }
        let v = self.vertices.len() as u32;
        let p = self.pos(n);
        self.vertices.push(p);
        self.combinatorial.push(p);
        self.node_vertex.insert(n, v);
        v
    }

    /// Push a triangle turned so its (combinatorial) normal points along
    /// `out`.
    fn push(&mut self, t: [u32; 3], out: [f64; 3]) {
        let [a, b, c] = t.map(|v| self.combinatorial[v as usize]);
        let n = cross(sub(b, a), sub(c, a));
        if dot(n, out) < 0.0 {
            self.triangles.push([t[0], t[2], t[1]]);
        } else {
            self.triangles.push(t);
        }
    }

    /// The zero set inside one tetrahedron, normals out of the solid.
    fn tet(&mut self, t: [usize; 4]) {
        let (ins, outs): (Vec<usize>, Vec<usize>) = t.iter().partition(|&&n| self.inside(n));
        if ins.is_empty() || outs.is_empty() {
            return;
        }
        // Out of the solid = from the inside corners towards the outside
        // ones: the field is linear in the tetrahedron and grows that way.
        let centre = |s: &Self, set: &[usize]| {
            let mut c = [0.0; 3];
            for &n in set {
                let p = s.pos(n);
                for a in 0..3 {
                    c[a] += p[a] / set.len() as f64;
                }
            }
            c
        };
        let out = sub(centre(self, &outs), centre(self, &ins));
        match (ins.len(), outs.len()) {
            (1, 3) => {
                let a = ins[0];
                let tri = [
                    self.edge(a, outs[0]),
                    self.edge(a, outs[1]),
                    self.edge(a, outs[2]),
                ];
                self.push(tri, out);
            }
            (3, 1) => {
                let a = outs[0];
                let tri = [
                    self.edge(a, ins[0]),
                    self.edge(a, ins[1]),
                    self.edge(a, ins[2]),
                ];
                self.push(tri, out);
            }
            _ => {
                let (a, b, c, d) = (ins[0], ins[1], outs[0], outs[1]);
                let q = [
                    self.edge(a, c),
                    self.edge(a, d),
                    self.edge(b, d),
                    self.edge(b, c),
                ];
                self.push([q[0], q[1], q[2]], out);
                self.push([q[0], q[2], q[3]], out);
            }
        }
    }

    /// One triangle of a box face clipped to the solid, normal `out`.
    fn cap(&mut self, t: [usize; 3], out: [f64; 3]) {
        let inside = t.map(|n| self.inside(n));
        let count = inside.iter().filter(|&&b| b).count();
        // Walk the triangle's corners and edges in order, keeping the solid
        // part: corners inside, and edge crossings.
        let mut poly = Vec::with_capacity(4);
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            if inside[i] {
                poly.push(self.node(a));
            }
            if inside[i] != inside[(i + 1) % 3] {
                poly.push(self.edge(a, b));
            }
        }
        match count {
            0 => {}
            _ if poly.len() == 3 => self.push([poly[0], poly[1], poly[2]], out),
            _ if poly.len() == 4 => {
                self.push([poly[0], poly[1], poly[2]], out);
                self.push([poly[0], poly[2], poly[3]], out);
            }
            _ => {}
        }
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Extract the solid (field below zero) in the grid's box. With `close`
/// the box faces are capped and the surface is closed; without, only the
/// zero set is returned (an open shell, for the surface-only form).
pub fn extract(grid: &Grid, values: &[f64], close: bool) -> Surface {
    let mut b = Builder {
        grid,
        values,
        vertices: Vec::new(),
        combinatorial: Vec::new(),
        edge_vertex: HashMap::new(),
        node_vertex: HashMap::new(),
        triangles: Vec::new(),
    };
    let [nx, ny, _] = b.nxyz();
    let id = |i: usize, j: usize, k: usize| i + nx * (j + ny * k);
    let [cx, cy, cz] = grid.cubes;
    for k in 0..cz {
        for j in 0..cy {
            for i in 0..cx {
                let corner = |c: usize| id(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1));
                for tet in KUHN {
                    b.tet(tet.map(corner));
                }
            }
        }
    }
    let wall_triangles = b.triangles.len();
    if close {
        // Each box face: its grid squares split from the lowest to the
        // highest corner, as the Kuhn tetrahedra split them.
        for axis in 0..3 {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let (lu, lv) = (u.min(v), u.max(v));
            for side in [0, grid.cubes[axis]] {
                let mut out = [0.0; 3];
                out[axis] = if side == 0 { -1.0 } else { 1.0 };
                for a in 0..grid.cubes[lu] {
                    for c in 0..grid.cubes[lv] {
                        let at = |da: usize, dc: usize| {
                            let mut ijk = [0; 3];
                            ijk[axis] = side;
                            ijk[lu] = a + da;
                            ijk[lv] = c + dc;
                            id(ijk[0], ijk[1], ijk[2])
                        };
                        b.cap([at(0, 0), at(1, 0), at(1, 1)], out);
                        b.cap([at(0, 0), at(0, 1), at(1, 1)], out);
                    }
                }
            }
        }
    }
    Surface {
        vertices: b.vertices,
        triangles: b.triangles,
        wall_triangles,
    }
}

impl Surface {
    fn tri(&self, t: &[u32; 3]) -> [[f64; 3]; 3] {
        t.map(|v| self.vertices[v as usize])
    }

    /// The enclosed volume (divergence theorem); meaningful when closed.
    pub fn volume(&self) -> f64 {
        self.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = self.tri(t);
                dot(a, cross(b, c)) / 6.0
            })
            .sum()
    }

    /// The area of the wall triangles (the wetted surface).
    pub fn wall_area(&self) -> f64 {
        self.over_walls(&|_| 1.0)
    }

    /// The mean of `f` over the walls.
    pub fn wall_mean(&self, f: &dyn Fn([f64; 3]) -> f64) -> f64 {
        self.over_walls(f) / self.wall_area()
    }

    /// The integral of `f`, taken at the triangles' middles.
    fn over_walls(&self, f: &dyn Fn([f64; 3]) -> f64) -> f64 {
        self.triangles[..self.wall_triangles]
            .iter()
            .map(|t| {
                let [a, b, c] = self.tri(t);
                let n = cross(sub(b, a), sub(c, a));
                let middle = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0);
                0.5 * dot(n, n).sqrt() * f(middle)
            })
            .sum()
    }

    /// Edges used other than exactly twice in opposite directions: zero
    /// for a closed, consistently oriented surface.
    pub fn open_edges(&self) -> usize {
        // Every use as one number: the edge's two vertices, lower first,
        // and the way it is used in the last bit; sorted, the uses of an
        // edge stand side by side.
        let mut uses: Vec<u128> = Vec::with_capacity(3 * self.triangles.len());
        for t in &self.triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                let edge = u128::from(a.min(b)) << 33 | u128::from(a.max(b)) << 1;
                uses.push(edge | u128::from(a < b));
            }
        }
        uses.sort_unstable();
        uses.chunk_by(|a, b| a >> 1 == b >> 1)
            .filter(|e| e.len() != 2 || e[0] == e[1])
            .count()
    }

    /// Binary STL, in the given scale (file units to STL units).
    pub fn stl(&self, header: &str, scale: f64) -> Vec<u8> {
        let mut out = Vec::with_capacity(84 + 50 * self.triangles.len());
        let mut h = [0u8; 80];
        for (d, s) in h.iter_mut().zip(header.bytes()) {
            *d = s;
        }
        out.extend_from_slice(&h);
        out.extend_from_slice(&(self.triangles.len() as u32).to_le_bytes());
        for t in &self.triangles {
            let [a, b, c] = self.tri(t);
            let n = cross(sub(b, a), sub(c, a));
            let len = dot(n, n).sqrt();
            let n = if len > 0.0 {
                n.map(|x| x / len)
            } else {
                [0.0; 3]
            };
            for x in n {
                out.extend_from_slice(&(x as f32).to_le_bytes());
            }
            for p in [a, b, c] {
                for x in p {
                    out.extend_from_slice(&((x * scale) as f32).to_le_bytes());
                }
            }
            out.extend_from_slice(&0u16.to_le_bytes());
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the extracted solid of a ball cut by the box is closed
    /// and consistently oriented, and its volume converges to the exact
    /// one. A cap split along the other diagonal of a box face (or an
    /// edge vertex not shared) leaves open edges here; only this test
    /// looks at a solid that the box cuts on every face.
    #[test]
    fn a_cut_ball_is_closed_and_has_the_right_volume() {
        let grid = Grid {
            lo: [0.0; 3],
            hi: [1.0; 3],
            cubes: [40, 36, 44],
        };
        // A ball of radius 0.62 near the box centre, cut by all six faces.
        let field = |p: [f64; 3]| {
            ((p[0] - 0.5).powi(2) + (p[1] - 0.45).powi(2) + (p[2] - 0.55).powi(2)).sqrt() - 0.62
        };
        let s = extract(&grid, &sample(&grid, &field), true);
        assert_eq!(s.open_edges(), 0);
        // The reference volume by the midpoint rule on a finer grid.
        let n = 150;
        let mut inside = 0usize;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    let p = [i, j, k].map(|c| (c as f64 + 0.5) / n as f64);
                    if field(p) < 0.0 {
                        inside += 1;
                    }
                }
            }
        }
        let exact = inside as f64 / (n * n * n) as f64;
        let v = s.volume();
        assert!((v - exact).abs() < 5e-3, "volume {v} vs {exact}");
        // The open shell alone has boundary edges on the box.
        let open = extract(&grid, &sample(&grid, &field), false);
        assert!(open.open_edges() > 0);
        let stl = s.stl("test", 1.0);
        assert_eq!(stl.len(), 84 + 50 * s.triangles.len());
    }
}
