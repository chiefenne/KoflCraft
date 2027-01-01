//! Cubes cut at the top of the wall layers (ALG-08,
//! `research/hex-core-cut.md`).
//!
//! 1. an octree of cubes that reaches the walls ([`octree`]);
//! 2. the cubes are cut exactly at every flat patch without wall layers:
//!    openings, symmetry planes, walls that take none ([`part`]);
//! 3. the shared crate `mesh-cut` cuts them at the top of the wall layers
//!    and grows the layers from the cut faces to the wall.

pub mod octree;
pub mod part;

use mesh_algorithms::sizing::SizeField;
use mesh_algorithms::sizing::surface::{
    Primitive, SurfaceGeometry, Weighted, WeightedSet, normal_cycle_curvature,
};
use mesh_algorithms::sizing::thickness::{ThicknessOptions, thickness_primitives};
use mesh_core::geometry::Vec3;
use mesh_cut::cut::{CutOptions, cut};
pub use mesh_cut::layers::LayerOptions as Layers;
use mesh_cut::layers::{LayerOptions, LayerReport, cut_layered};
use mesh_cut::{Boundary, Mesh};
pub use part::Input;
use part::{InFront, Part};

/// Cube edge over the radius of a curved wall: 14 cubes round a circle.
const TURN: f64 = 0.45;
/// Cubes of the size a wall asks for, counted from the top of its layers.
const ROWS: f64 = 2.0;

/// The sizes of the cubes.
#[derive(Clone, Copy)]
pub struct Options<'a> {
    /// Largest and smallest edge.
    pub max_size: f64,
    pub min_size: f64,
    /// Growth of the edge per length away from a fine place.
    pub rate: f64,
    /// Largest distance between a curved wall and the chord of a cube.
    pub tolerance: f64,
    /// Edges sharper than this (radians) are edges, not curvature.
    pub feature_angle: f64,
    /// Cubes across gaps.
    pub gaps: Option<ThicknessOptions>,
    /// Sizes the user asks for at places.
    pub field: Option<&'a SizeField>,
    /// Most cubes.
    pub most: usize,
    pub layers: LayerOptions,
}

/// What the build did.
#[derive(Debug, Clone, Default)]
pub struct Report {
    /// Cubes of the octree per edge length, largest first.
    pub cubes: Vec<(f64, usize)>,
    /// Flat patches without layers that were cut first.
    pub planes: usize,
    /// Places that asked for cubes below the smallest edge.
    pub held: usize,
    /// Borders of patches inside a wall the layers are not split along.
    pub open_rims: usize,
    pub layers: LayerReport,
    /// Seconds: octree, first cut, layers.
    pub seconds: [f64; 3],
}

/// The finished mesh.
pub struct HexCut {
    /// Its boundaries have the names of the patches.
    pub mesh: Mesh,
    /// Layer of every cell counted from the wall, 0 in the core.
    pub layer: Vec<u16>,
    /// Cells of the core come first.
    pub n_core: usize,
    pub report: Report,
}

struct Target<'a> {
    part: &'a Part,
    walls: WeightedSet,
    options: &'a Options<'a>,
}

impl octree::Sizes for Target<'_> {
    fn reaches(&self, x: [f64; 3], radius: f64) -> bool {
        self.part.reaches(x, radius)
    }

    fn edge(&self, x: [f64; 3], radius: f64) -> f64 {
        let (x, o) = (Vec3::new(x[0], x[1], x[2]), self.options);
        let h = self.walls.envelope(x, o.rate, radius, o.max_size);
        o.field.map_or(h, |f| h.min(f.size(x)))
    }
}

/// The edges the walls ask for, and how many of them are held at the
/// smallest one.
fn wall_sizes(input: &Input<'_>, o: &Options<'_>) -> (WeightedSet, usize) {
    let geometry = SurfaceGeometry::from_triangles(
        (input.vertices.iter())
            .map(|p| Vec3::new(p[0], p[1], p[2]))
            .collect(),
        input.triangles.to_vec(),
    );
    let bare = |f: usize| input.bare[input.patch[f]];
    let stack = o.layers.thickness();
    let (mut items, mut held) = (Vec::new(), 0);
    let mut ask = |primitive: Primitive, size: f64| {
        if size < o.max_size {
            held += usize::from(size < o.min_size);
            let size = size.max(o.min_size);
            items.push(Weighted {
                primitive,
                size,
                reach: stack + ROWS * size,
            });
        }
    };
    let curvature = normal_cycle_curvature(&geometry, o.feature_angle);
    for (f, &k) in curvature.iter().enumerate() {
        if k > 0.0 && !bare(f) {
            let size = (TURN / k).min((8.0 * o.tolerance / k).sqrt());
            ask(Primitive::Triangle(geometry.corners(f)), size);
        }
    }
    // a stack thinner than half a cube cuts off the edges that stand into
    // the fluid
    for e in &geometry.edges {
        let [f, g] = e.facets;
        if e.angle <= o.feature_angle || bare(f) || bare(g) {
            continue;
        }
        let into = geometry.centroid(g) - geometry.centroid(f);
        if into.dot(geometry.normals[f]) > 0.0 {
            ask(
                Primitive::Segment(e.vertices.map(|v| geometry.vertices[v])),
                // (the octree takes up to a √2 more than asked for)
                std::f64::consts::SQRT_2 * stack,
            );
        }
    }
    if let Some(gaps) = o.gaps {
        let skip: Vec<bool> = (0..input.triangles.len()).map(bare).collect();
        items.extend(thickness_primitives(&geometry, &skip, gaps).0);
    }
    (WeightedSet::new(items), held)
}

/// Meshes the part.
pub fn build(input: &Input<'_>, o: &Options<'_>) -> Result<HexCut, String> {
    let mut report = Report::default();
    let mut clock = std::time::Instant::now();
    let mut lap = |k: usize, report: &mut Report| {
        report.seconds[k] = clock.elapsed().as_secs_f64();
        clock = std::time::Instant::now();
    };
    // (beyond the part the background has no point further away than this)
    let ahead = 2.1 * 3f64.sqrt() * o.max_size;
    let part = Part::new(input, ahead)?;
    let (walls, held) = wall_sizes(input, o);
    let smallest = (walls.smallest().unwrap_or(o.max_size))
        .min(o.field.map_or(f64::INFINITY, SizeField::lower_bound));
    let depth = (o.max_size / smallest).log2().ceil().clamp(0.0, 20.0) as u32;
    let bounds = mesh_query::Aabb::of(input.vertices.iter().copied());
    let lattice = octree::Lattice::about(bounds.lo, bounds.hi, o.max_size, depth);
    let target = Target {
        part: &part,
        walls,
        options: o,
    };
    let tree = octree::Octree::build(&lattice, &target, o.most)?;
    let mut mesh = tree.mesh()?;
    (report.cubes, report.held) = (tree.counts(), held);
    (report.planes, report.open_rims) = (part.planes.len(), part.open_rims);
    lap(0, &mut report);
    // (each flat piece is a boundary of its own until the end, those of one
    // patch one after the other)
    let mut order: Vec<usize> = (0..part.planes.len()).collect();
    order.sort_by_key(|&i| part.planes[i].patch);
    for &i in &order {
        let plane = &part.planes[i];
        let options = CutOptions {
            min_fraction: o.layers.min_fraction,
            ..CutOptions::default()
        };
        let front = InFront { plane, part: &part };
        let name = vec![format!("{} {i}", input.names[plane.patch])];
        mesh = cut(&mesh, &front, &name, &options)?.mesh;
    }
    lap(1, &mut report);
    let names: Vec<String> = (part.layered.iter())
        .map(|&p| input.names[p].clone())
        .collect();
    // (a mesh with a tangled cell is refused)
    let layers = LayerOptions {
        untangle: true,
        ..o.layers
    };
    let mut l = cut_layered(&mesh, &part, &names, &layers)?;
    lap(2, &mut report);
    if l.report.bad_faces + l.report.bad_cells > 0 {
        return Err(format!(
            "{} faces and {} cells at the wall layers came out folded; a finer level, smaller cubes at the walls (size.max) or thinner layers help",
            l.report.bad_faces, l.report.bad_cells
        ));
    }
    if let Some(b) = l.mesh.boundary(octree::OUTSIDE).filter(|b| b.len > 0) {
        return Err(format!(
            "{} faces outside the part were left by the cut; take a finer level, or mesher.core median_dual",
            b.len
        ));
    }
    let patches = (order.iter().map(|&i| part.planes[i].patch)).chain(part.layered.iter().copied());
    let mut boundaries: Vec<Boundary> = Vec::new();
    // (after the empty one of the background)
    for (b, patch) in l.mesh.boundaries.iter().skip(1).zip(patches) {
        let name = &input.names[patch];
        match boundaries.last_mut().filter(|last| last.name == *name) {
            Some(last) => last.len += b.len,
            None => boundaries.push(Boundary {
                name: name.clone(),
                ..b.clone()
            }),
        }
    }
    l.mesh.boundaries = boundaries;
    report.layers = l.report;
    Ok(HexCut {
        mesh: l.mesh,
        layer: l.layer,
        n_core: l.n_background,
        report,
    })
}
