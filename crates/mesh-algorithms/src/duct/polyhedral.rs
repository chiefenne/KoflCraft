//! The polyhedral cell of a duct mesh: its faces, a kernel point and, for a
//! layer piece, its decomposition into wedges.
use mesh_core::geometry::Vec3;

pub struct Polyhedron {
    pub nodes: Vec<usize>,
    pub faces: Vec<Vec<usize>>,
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
