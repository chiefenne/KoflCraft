//! The mesh the cut works on: cells of any shape, held by their faces.
//!
//! Each face has an `owner` and, inside, a `neighbour` cell; its nodes are
//! ordered so that the normal (right-hand rule) points out of the owner.
//! Interior faces come first, sorted by owner and then neighbour, and the
//! boundary faces follow, boundary after boundary. Two cells may share
//! several faces.

/// The bit of an entry of [`Mesh::cell_faces`] that says that the cell is
/// the neighbour of the face.
const FLAG: u32 = 1 << 31;

/// A named set of boundary faces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Boundary {
    /// Name, from the file (Gmsh physical group, SU2 marker) or the generator.
    pub name: String,
    /// First face of the boundary.
    pub start: usize,
    /// Number of faces.
    pub len: usize,
}

impl Boundary {
    /// Face range of the boundary.
    pub fn range(&self) -> std::ops::Range<usize> {
        self.start..self.start + self.len
    }
}

/// A polyhedral mesh in face-based form.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Mesh {
    /// Node coordinates.
    pub points: Vec<[f64; 3]>,
    /// Start of the node list of each face in `face_nodes` (length
    /// `n_faces + 1`).
    pub face_ptr: Vec<u32>,
    /// Nodes of each face, ordered so that the normal points out of the
    /// owner.
    pub face_nodes: Vec<u32>,
    /// Owner cell of each face.
    pub owner: Vec<u32>,
    /// Neighbour cell of each interior face.
    pub neighbour: Vec<u32>,
    /// Number of cells.
    pub n_cells: usize,
    /// Boundaries, in face order.
    pub boundaries: Vec<Boundary>,
    /// Start of the face list of each cell (length `n_cells + 1`).
    pub cell_ptr: Vec<u32>,
    /// Faces of each cell in ascending order; the highest bit is set where
    /// the cell is the neighbour.
    pub cell_faces: Vec<u32>,
    /// Zone of each cell (index into `zones`).
    pub cell_zone: Vec<u32>,
    /// Names of the cell zones (at least one).
    pub zones: Vec<String>,
}

/// An edge of a cell that is not closed: each edge of its faces (turned out
/// of the cell) must run as often one way as the other. More than once each
/// way is a cell pinched along the edge, such as two cut cells merged that
/// touch there.
pub(crate) fn open_edge(edges: &mut [(u32, u32)]) -> Option<(u32, u32)> {
    edges.sort_unstable();
    let count =
        |e: (u32, u32)| edges.partition_point(|&x| x <= e) - edges.partition_point(|&x| x < e);
    edges
        .iter()
        .find(|&&(a, b)| count((a, b)) != count((b, a)))
        .copied()
}

impl Mesh {
    /// Number of faces.
    pub fn n_faces(&self) -> usize {
        self.owner.len()
    }

    /// Number of interior faces (inner and processor).
    pub fn n_interior_faces(&self) -> usize {
        self.neighbour.len()
    }

    /// Number of nodes.
    pub fn n_points(&self) -> usize {
        self.points.len()
    }

    /// Nodes of face `f`.
    #[inline]
    pub fn face(&self, f: usize) -> &[u32] {
        &self.face_nodes[self.face_ptr[f] as usize..self.face_ptr[f + 1] as usize]
    }

    /// Faces of cell `c` with the flag `true` where the cell is the
    /// neighbour (the stored normal points into the cell).
    pub fn cell_face_iter(&self, c: usize) -> impl Iterator<Item = (usize, bool)> + '_ {
        let (a, b) = (self.cell_ptr[c] as usize, self.cell_ptr[c + 1] as usize);
        self.cell_faces[a..b]
            .iter()
            .map(|&e| ((e & !FLAG) as usize, e & FLAG != 0))
    }

    /// Boundary index of boundary face `f`.
    pub fn boundary_of(&self, f: usize) -> Option<usize> {
        self.boundaries.iter().position(|p| p.range().contains(&f))
    }

    /// Boundary by name.
    pub fn boundary(&self, name: &str) -> Option<&Boundary> {
        self.boundaries.iter().find(|p| p.name == name)
    }

    /// Checks the connectivity: index ranges, the order of the faces, and
    /// that every cell is closed (each edge of its faces runs as often one
    /// way as the other).
    pub fn validate(&self) -> Result<(), String> {
        let (nf, ni) = (self.n_faces(), self.n_interior_faces());
        if self.face_ptr.len() != nf + 1
            || self.face_ptr[0] != 0
            || self.face_ptr[nf] as usize != self.face_nodes.len()
        {
            return Err("face_ptr does not describe face_nodes".into());
        }
        if nf >= FLAG as usize || ni > nf {
            return Err("more faces than the mesh can hold".into());
        }
        for f in 0..nf {
            if self.face_ptr[f + 1] < self.face_ptr[f] + 3 {
                return Err(format!("face {f} has fewer than 3 nodes"));
            }
            if self
                .face(f)
                .iter()
                .any(|&n| n as usize >= self.points.len())
            {
                return Err(format!("face {f}: node out of range"));
            }
            let p = self.owner[f] as usize;
            if p >= self.n_cells {
                return Err(format!("face {f}: owner {p} is not a cell"));
            }
            if f < ni {
                let n = self.neighbour[f] as usize;
                if n >= self.n_cells || n <= p {
                    return Err(format!("inner face {f}: cells {p}, {n} not ordered"));
                }
            }
        }
        let mut next = ni;
        for b in &self.boundaries {
            if b.start != next {
                return Err(format!(
                    "boundary {} does not follow the previous one",
                    b.name
                ));
            }
            next += b.len;
        }
        if next != nf {
            return Err("boundaries do not cover all boundary faces".into());
        }
        if self.cell_zone.len() != self.n_cells
            || self
                .cell_zone
                .iter()
                .any(|&z| z as usize >= self.zones.len())
        {
            return Err("cell zones missing or out of range".into());
        }
        if self.cell_ptr.len() != self.n_cells + 1 || self.cell_faces.len() != nf + ni {
            return Err("the face lists of the cells do not match the faces".into());
        }
        let mut edges: Vec<(u32, u32)> = Vec::new();
        for c in 0..self.n_cells {
            edges.clear();
            for (f, is_nb) in self.cell_face_iter(c) {
                let nodes = self.face(f);
                for i in 0..nodes.len() {
                    let (a, b) = (nodes[i], nodes[(i + 1) % nodes.len()]);
                    edges.push(if is_nb { (b, a) } else { (a, b) });
                }
            }
            if let Some((a, b)) = open_edge(&mut edges) {
                return Err(format!(
                    "cell {c} is not closed: edge ({a}, {b}) has no partner"
                ));
            }
        }
        Ok(())
    }

    /// Builds the face lists of the cells from `owner` and `neighbour`.
    pub fn build_cell_faces(&mut self) {
        let nc = self.n_cells;
        let mut count = vec![0u32; nc + 1];
        for &c in self.owner.iter().chain(&self.neighbour) {
            count[c as usize + 1] += 1;
        }
        for c in 0..nc {
            count[c + 1] += count[c];
        }
        let mut next = count.clone();
        let mut cell_faces = vec![0u32; count[nc] as usize];
        // the faces are visited in ascending order, so each list is sorted
        for f in 0..self.n_faces() {
            let mut list = |c: u32, flag: u32| {
                let at = &mut next[c as usize];
                cell_faces[*at as usize] = f as u32 | flag;
                *at += 1;
            };
            list(self.owner[f], 0);
            if let Some(&n) = self.neighbour.get(f) {
                list(n, FLAG);
            }
        }
        self.cell_ptr = count;
        self.cell_faces = cell_faces;
    }
}
