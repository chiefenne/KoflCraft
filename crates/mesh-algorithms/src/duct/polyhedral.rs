//! The polyhedral cell of a duct mesh: its faces, a kernel point and, for a
//! layer piece, its decomposition into wedges.
use mesh_core::geometry::Vec3;

/// The faces of a cell in one block of memory: the rings of vertex numbers
/// one after the other, as 32 bit numbers, and where each ring ends.
///
/// A cell of the dual has some seventy quadrilaterals. As a list of lists
/// each of them was a block of memory of its own with a header, 72 bytes
/// for the 16 its four numbers take here (see `research/mesher-memory.md`).
#[derive(Clone, Default, PartialEq, Eq, Debug)]
pub struct Faces {
    ids: Vec<u32>,
    ends: Vec<u32>,
}

/// The largest number of points a mesh with [`Faces`] can have.
pub const MOST_POINTS: usize = u32::MAX as usize;

/// A number beyond [`MOST_POINTS`] becomes the largest one: the builders
/// refuse a mesh with that many points before a cell of it is made.
pub(super) fn short(id: usize) -> u32 {
    u32::try_from(id).unwrap_or(u32::MAX)
}

impl Faces {
    /// The faces with these rings, in their order.
    pub fn new<R: AsRef<[usize]>>(rings: &[R]) -> Self {
        let mut faces = Self {
            ids: Vec::with_capacity(rings.iter().map(|r| r.as_ref().len()).sum()),
            ends: Vec::with_capacity(rings.len()),
        };
        for ring in rings {
            faces.push(ring.as_ref());
        }
        faces
    }

    /// One more face, after the others.
    pub fn push(&mut self, ring: &[usize]) {
        self.ids.extend(ring.iter().map(|&id| short(id)));
        self.ends.push(short(self.ids.len()));
    }

    pub fn len(&self) -> usize {
        self.ends.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    /// Face `index`, counted from 0 in the order the faces were given.
    pub fn get(&self, index: usize) -> Option<Face<'_>> {
        let end = *self.ends.get(index)? as usize;
        let start = match index {
            0 => 0,
            _ => self.ends[index - 1] as usize,
        };
        self.ids.get(start..end).map(Face)
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = Face<'_>> + Clone + '_ {
        let mut start = 0;
        self.ends.iter().map(move |&end| {
            let ring = &self.ids[start..end as usize];
            start = end as usize;
            Face(ring)
        })
    }

    /// The vertices of all faces, each as often as faces have it.
    pub fn corners(&self) -> impl ExactSizeIterator<Item = usize> + Clone + '_ {
        self.ids.iter().map(|&id| id as usize)
    }

    /// Every face as a list of its own.
    pub fn to_vecs(&self) -> Vec<Vec<usize>> {
        self.iter().map(|f| f.to_vec()).collect()
    }

    /// Every vertex number replaced by what `renumber` gives for it.
    pub fn renumber(&mut self, mut renumber: impl FnMut(usize) -> usize) {
        for id in &mut self.ids {
            *id = short(renumber(*id as usize));
        }
    }
}

impl<'a> FromIterator<&'a [usize]> for Faces {
    fn from_iter<I: IntoIterator<Item = &'a [usize]>>(rings: I) -> Self {
        let mut faces = Self::default();
        for ring in rings {
            faces.push(ring);
        }
        faces.ids.shrink_to_fit();
        faces.ends.shrink_to_fit();
        faces
    }
}

/// One face of [`Faces`]: its ring of vertices.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Face<'a>(&'a [u32]);

impl<'a> Face<'a> {
    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Vertex `k` of the ring; `k` must be below [`Face::len`].
    pub fn at(&self, k: usize) -> usize {
        self.0[k] as usize
    }

    pub fn iter(&self) -> impl DoubleEndedIterator<Item = usize> + ExactSizeIterator + Clone + 'a {
        self.0.iter().map(|&id| id as usize)
    }

    pub fn to_vec(&self) -> Vec<usize> {
        self.iter().collect()
    }

    /// The ring in `buffer`, in place of what that held: a reader of many
    /// faces has one buffer for them all.
    pub fn read_into<'b>(&self, buffer: &'b mut Vec<usize>) -> &'b [usize] {
        buffer.clear();
        buffer.extend(self.iter());
        buffer
    }
}

pub struct Polyhedron {
    pub nodes: Vec<usize>,
    pub faces: Faces,
    /// Strict kernel point used for geometric integration.
    pub interior: Vec3,
    /// A dual cone can be exported to Gmsh as one pyramid per base quad.
    pub cone_apex: Option<usize>,
    /// A poly-prism layer piece: its exact decomposition into linear wedges
    /// (a fan of its cap polygon), each as `Element::Wedge` nodes. Such a
    /// cell is checked by the wedge Jacobians instead of a kernel point.
    pub prism: Option<Vec<[usize; 6]>>,
    pub(super) expected_volume: f64,
}

impl Polyhedron {
    pub(super) fn new(
        faces: Vec<Vec<usize>>,
        interior: Vec3,
        cone_apex: Option<usize>,
        expected_volume: f64,
    ) -> Self {
        Self::with_faces(Faces::new(&faces), interior, cone_apex, expected_volume)
    }

    /// [`Polyhedron::new`] of faces that are in one block already: a cell
    /// made from lists of its faces first had some seventy blocks of
    /// memory to make and to give back.
    pub(super) fn with_faces(
        faces: Faces,
        interior: Vec3,
        cone_apex: Option<usize>,
        expected_volume: f64,
    ) -> Self {
        let mut nodes: Vec<_> = faces.corners().collect();
        nodes.sort_unstable();
        nodes.dedup();
        nodes.shrink_to_fit();
        Self {
            nodes,
            faces,
            interior,
            cone_apex,
            prism: None,
            expected_volume,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the faces of a cell kept in one block come back as the
    /// rings they were given as, in their order and winding, whatever way
    /// they are read (one by one, by number, all corners, as lists), and a
    /// renumbering reaches every corner.
    ///
    /// Broken by: an end of a ring stored one off, `get` starting a face at
    /// the end of the wrong face, a renumbering that skips the last ring.
    ///
    /// Not caught elsewhere: the mesh tests would fail far from the cause,
    /// as open cells in the check of a whole mesh.
    #[test]
    fn the_faces_of_a_cell_come_back_as_the_rings_they_were_given_as() {
        let rings: Vec<Vec<usize>> = vec![
            vec![7, 3, 5],
            vec![3, 7, 9, 11],
            vec![2, 4, 6, 8, 10],
            vec![1_000_000, 0, 4_000_000_000],
        ];
        let mut faces = Faces::new(&rings);
        assert_eq!((faces.len(), faces.is_empty()), (4, false));
        assert_eq!(faces.to_vecs(), rings);
        let read: Vec<Vec<usize>> = faces.iter().map(|f| f.to_vec()).collect();
        assert_eq!(read, rings);
        for (at, ring) in rings.iter().enumerate() {
            let face = faces.get(at).expect("a face of the cell");
            assert_eq!((face.len(), face.is_empty()), (ring.len(), false));
            assert_eq!(face.at(ring.len() - 1), ring[ring.len() - 1]);
            assert!(face.iter().rev().eq(ring.iter().rev().copied()));
            let mut buffer = vec![99; 9];
            assert_eq!(face.read_into(&mut buffer), &ring[..]);
        }
        assert!(faces.get(4).is_none());
        assert!(
            faces
                .corners()
                .eq(rings.iter().flatten().copied())
        );
        // one more face, and every corner renumbered
        faces.push(&[12, 13, 14]);
        faces.renumber(|v| v + 1);
        assert_eq!(faces.len(), 5);
        assert_eq!(faces.get(0).map(|f| f.to_vec()), Some(vec![8, 4, 6]));
        assert_eq!(faces.get(4).map(|f| f.to_vec()), Some(vec![13, 14, 15]));
        assert_eq!(Faces::default().len(), 0);
        assert!(Faces::new::<Vec<usize>>(&[]).is_empty());
        // a number no mesh has stays the largest one, it does not wrap to
        // the number of another point
        assert_eq!(short(MOST_POINTS + 7), u32::MAX);
        // a quadrilateral takes its four numbers and one end
        let quads = Faces::new(&vec![[0usize, 1, 2, 3]; 70]);
        assert_eq!(quads.ids.len() * 4 + quads.ends.len() * 4, 70 * 20);
    }
}
