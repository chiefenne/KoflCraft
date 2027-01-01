//! Builds a [`Mesh`] face by face, in any order; the builder sorts them.

use crate::mesh::{Boundary, Mesh};

const NONE: u32 = u32::MAX;

/// Builds a mesh face by face.
#[derive(Debug, Default)]
pub struct MeshBuilder {
    points: Vec<[f64; 3]>,
    n_cells: usize,
    ptr: Vec<u32>,
    nodes: Vec<u32>,
    a: Vec<u32>,
    b: Vec<u32>,
    boundary: Vec<u32>,
    boundary_names: Vec<String>,
    cell_zone: Vec<u32>,
    zones: Vec<String>,
    shared_pairs: bool,
}

impl MeshBuilder {
    /// A builder for `n_cells` cells on the given nodes.
    pub fn new(points: Vec<[f64; 3]>, n_cells: usize) -> Self {
        Self {
            points,
            n_cells,
            ptr: vec![0],
            cell_zone: vec![0; n_cells],
            zones: vec!["fluid".to_string()],
            ..Default::default()
        }
    }

    /// Declares a boundary, so that boundaries appear in the order of declaration
    /// (also when empty). Returns its index.
    pub fn declare_boundary(&mut self, name: &str) -> u32 {
        if let Some(i) = self.boundary_names.iter().position(|p| p == name) {
            return i as u32;
        }
        self.boundary_names.push(name.to_string());
        (self.boundary_names.len() - 1) as u32
    }

    /// Sets the cell zones (names and one zone index per cell).
    pub fn set_zones(&mut self, zones: Vec<String>, cell_zone: Vec<u32>) {
        assert_eq!(cell_zone.len(), self.n_cells);
        self.zones = zones;
        self.cell_zone = cell_zone;
    }

    /// Lets two cells share more than one face (the pieces of a cut cell
    /// merged with its neighbours: joining them into one face
    /// could fold). Without it, [`Self::finish`] refuses such a pair, which
    /// in a mesh read from a file is a broken mesh.
    pub fn allow_shared_pairs(&mut self) {
        self.shared_pairs = true;
    }

    /// Interior face between cells `from` and `to`; the normal of `nodes`
    /// (right-hand rule) points from `from` to `to`.
    pub fn add_interior(&mut self, nodes: &[u32], from: u32, to: u32) {
        debug_assert!(from != to);
        self.nodes.extend_from_slice(nodes);
        self.ptr.push(self.nodes.len() as u32);
        self.a.push(from);
        self.b.push(to);
        self.boundary.push(NONE);
    }

    /// Boundary face of `cell` in boundary `name`; the normal points out of the
    /// domain.
    pub fn add_boundary(&mut self, nodes: &[u32], cell: u32, name: &str) {
        let p = self.declare_boundary(name);
        self.nodes.extend_from_slice(nodes);
        self.ptr.push(self.nodes.len() as u32);
        self.a.push(cell);
        self.b.push(NONE);
        self.boundary.push(p);
    }

    /// Orders the faces and builds the mesh. Identities are the positions
    /// in the new mesh.
    pub fn finish(self) -> Result<Mesh, String> {
        self.finish_with_order().map(|x| x.0)
    }

    /// As [`Self::finish`], also returning the insertion index of each face
    /// of the mesh.
    pub fn finish_with_order(self) -> Result<(Mesh, Vec<u32>), String> {
        let MeshBuilder {
            points,
            n_cells,
            ptr,
            nodes,
            a,
            b,
            boundary,
            boundary_names,
            cell_zone,
            zones,
            shared_pairs,
        } = self;
        let nf = a.len();
        // sort key: interior faces by (owner, neighbour), then boundary
        // faces by (boundary, owner); ties keep insertion order
        let mut order: Vec<u32> = (0..nf as u32).collect();
        let key = |f: usize| -> (u32, u32, u32) {
            if boundary[f] == NONE {
                let (p, n) = (a[f].min(b[f]), a[f].max(b[f]));
                (0, p, n)
            } else {
                (1 + boundary[f], a[f], 0)
            }
        };
        order.sort_by_key(|&f| (key(f as usize), f));
        let mut mesh = Mesh {
            points,
            n_cells,
            cell_zone,
            zones,
            ..Default::default()
        };
        mesh.face_ptr.reserve(nf + 1);
        mesh.face_ptr.push(0);
        mesh.face_nodes.reserve(nodes.len());
        mesh.owner.reserve(nf);
        let mut boundary_count = vec![0usize; boundary_names.len()];
        for &f in &order {
            let f = f as usize;
            let fnodes = &nodes[ptr[f] as usize..ptr[f + 1] as usize];
            let (fa, fb) = (a[f], b[f]);
            if fa as usize >= n_cells || (fb != NONE && fb as usize >= n_cells) {
                return Err(format!("face with cell index out of range ({fa}, {fb})"));
            }
            if fb == NONE {
                boundary_count[boundary[f] as usize] += 1;
                mesh.face_nodes.extend_from_slice(fnodes);
                mesh.owner.push(fa);
            } else if fa < fb {
                mesh.face_nodes.extend_from_slice(fnodes);
                mesh.owner.push(fa);
                mesh.neighbour.push(fb);
            } else {
                // normal must point from the owner (smaller index): reverse
                mesh.face_nodes.push(fnodes[0]);
                mesh.face_nodes.extend(fnodes[1..].iter().rev());
                mesh.owner.push(fb);
                mesh.neighbour.push(fa);
            }
            mesh.face_ptr.push(mesh.face_nodes.len() as u32);
        }
        // the faces as given are no longer needed: a large mesh peaks here
        drop((ptr, nodes, a, b, boundary));
        let mut start = mesh.neighbour.len();
        for (name, len) in boundary_names.into_iter().zip(boundary_count) {
            mesh.boundaries.push(Boundary { name, start, len });
            start += len;
        }
        for f in 1..mesh.n_interior_faces() {
            let (p, n) = (mesh.owner[f], mesh.neighbour[f]);
            if !shared_pairs && p == mesh.owner[f - 1] && n == mesh.neighbour[f - 1] {
                return Err(format!("cells {p} and {n} share more than one face"));
            }
        }
        mesh.build_cell_faces();
        Ok((mesh, order))
    }
}

/// A box of equal cubes: `n` cells along x, y and z from the corner `lower`,
/// edge length `h`. Its sides are the boundaries `xmin`, `xmax`, `ymin` and
/// so on. A background to cut for tests and simple shapes.
pub fn cubes(n: [usize; 3], lower: [f64; 3], h: f64) -> Mesh {
    let mut points = Vec::with_capacity((n[0] + 1) * (n[1] + 1) * (n[2] + 1));
    for k in 0..=n[2] {
        for j in 0..=n[1] {
            for i in 0..=n[0] {
                let x = [i, j, k];
                points.push([0, 1, 2].map(|d| lower[d] + h * x[d] as f64));
            }
        }
    }
    let p = |x: [usize; 3]| (x[0] + (n[0] + 1) * (x[1] + (n[1] + 1) * x[2])) as u32;
    let c = |x: [usize; 3]| (x[0] + n[0] * (x[1] + n[1] * x[2])) as u32;
    let mut b = MeshBuilder::new(points, n[0] * n[1] * n[2]);
    for k in 0..=n[2] {
        for j in 0..=n[1] {
            for i in 0..=n[0] {
                // the face at the lower end of this cell in each direction
                let x = [i, j, k];
                for d in 0..3 {
                    let (u, v) = ((d + 1) % 3, (d + 2) % 3);
                    if x[u] == n[u] || x[v] == n[v] {
                        continue;
                    }
                    let mut ring = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(a, e)| {
                        let mut y = x;
                        y[u] += a;
                        y[v] += e;
                        p(y)
                    });
                    let below = || {
                        let mut y = x;
                        y[d] -= 1;
                        c(y)
                    };
                    let name = ["x", "y", "z"][d];
                    if x[d] == 0 {
                        ring.reverse();
                        b.add_boundary(&ring, c(x), &format!("{name}min"));
                    } else if x[d] == n[d] {
                        b.add_boundary(&ring, below(), &format!("{name}max"));
                    } else {
                        b.add_interior(&ring, below(), c(x));
                    }
                }
            }
        }
    }
    b.finish().expect("a box of cubes is a mesh")
}
