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
        let mut nodes: Vec<_> = faces.iter().flatten().copied().collect();
        nodes.sort_unstable();
        nodes.dedup();
        nodes.shrink_to_fit();
        Self {
            nodes,
            faces: Faces::new(&faces),
            interior,
            cone_apex,
            prism: None,
            expected_volume,
        }
    }
}
