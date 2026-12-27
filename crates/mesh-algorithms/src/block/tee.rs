//! The junction template of a round T (BS-03, BS-28): a main pipe and a
//! branch that meets it at a right angle, whole or cut in half by the
//! plane through both axes.
//!
//! The half is the unit: an O-grid with an H-core in every arm, both cut
//! by the symmetry plane. The core of the branch stands on the core of the
//! main pipe, and the ring of the branch goes over into the rings of the
//! two arms beside it, so that the block edges at the wall follow the
//! curve where the two pipes meet. A whole T is the half and its mirror
//! image, welded in the plane. No block is degenerate and every cell is a
//! hexahedron. The corners at the wall lie on the two cylinders and on the
//! curve where they meet; the caller moves them onto the part's own wall,
//! which may round that curve off.

use std::collections::HashMap;
use std::f64::consts::{FRAC_1_SQRT_2, TAU};

use mesh_core::block::{
    BlockSpec, BlockTopology, Curve, Distribution, EdgeEnd, EdgeSpec, PatchSpec,
};
use mesh_core::geometry::Vec3;

use super::templates::positive;

/// The patches of the topology.
pub const UPSTREAM: &str = "main_start";
pub const DOWNSTREAM: &str = "main_end";
pub const BRANCH: &str = "branch_end";
pub const SYMMETRY: &str = "symmetry";
pub const WALL: &str = "wall";
/// The name of the layout.
pub const LAYOUT: &str = "tee_ogrid";

/// The core corners of the branch, as a share of its radius.
const BRANCH_CORE: f64 = 0.4;

/// A round T and its cells.
#[derive(Clone, Debug, PartialEq)]
pub struct Tee {
    /// Where the two axes meet.
    pub origin: Vec3,
    /// Unit vector along the main pipe, from its start to its end.
    pub along: Vec3,
    /// Unit vector along the branch, away from the main pipe.
    pub up: Vec3,
    /// The unit vector into the half that is there, square to both axes;
    /// `None` for a whole T.
    pub half: Option<Vec3>,
    pub main_radius: f64,
    pub branch_radius: f64,
    /// From the origin to the start and the end of the main pipe and to
    /// the end of the branch.
    pub upstream: f64,
    pub downstream: f64,
    pub branch: f64,
    /// Cells around a whole section of the main pipe, a multiple of 4.
    pub cells_around: usize,
    /// Height of the first cell at the wall; `None`: even cells.
    pub first_height: Option<f64>,
    /// Largest growth from the wall cell to the core.
    pub max_growth: f64,
    /// The core corners of the main pipe, as a share of its radius.
    pub core_fraction: f64,
}

/// The blocks of a [`Tee`].
pub struct TeeBlocks {
    pub topology: BlockTopology,
    /// The cell size along the wall of the main pipe.
    pub cell_size: f64,
    /// Cells from the core to the wall.
    pub radial_cells: usize,
}

/// A corner of the half: the part of the T it belongs to, its station
/// there, and its place in the section (0 to 3 from the branch side of the
/// symmetry plane round to the other side of it).
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Node {
    /// The main pipe at a station, on the core.
    Core(usize, usize),
    /// The main pipe at a station, on the wall.
    Wall(usize, usize),
    /// The branch at a station (1 and 2), on its core.
    BranchCore(usize, usize),
    BranchWall(usize, usize),
}

struct Builder {
    vertices: Vec<Vec3>,
    /// The vertex of each corner.
    nodes: HashMap<Node, usize>,
    blocks: Vec<([Node; 8], [usize; 3])>,
    walls: Vec<[Node; 4]>,
    symmetry: Vec<[Node; 4]>,
    ends: [Vec<[Node; 4]>; 3],
}

impl Builder {
    fn put(&mut self, n: Node, p: Vec3) {
        self.nodes.insert(n, self.vertices.len());
        self.vertices.push(p);
    }
}

/// The number of cells from the core to the wall over `gap`: even cells of
/// about `size`, or growing from the wall cell by at most `growth`.
fn radial_cells(gap: f64, size: f64, first: Option<f64>, growth: f64) -> usize {
    let even = (gap / size).round().max(2.0) as usize;
    let Some(h) = first.filter(|h| *h < gap) else {
        return even;
    };
    let (mut n, mut reach, mut cell) = (0, 0.0, h);
    while reach < gap && n < 500 {
        reach += cell;
        cell *= growth;
        n += 1;
    }
    n.max(2)
}

/// The block topology of a round T.
pub fn tee(t: &Tee) -> Result<TeeBlocks, String> {
    let r = positive(t.main_radius, "the radius of the main pipe")?;
    let rb = positive(t.branch_radius, "the radius of the branch")?;
    if rb > r * (1.0 + 1e-6) {
        return Err("the branch is wider than the main pipe".into());
    }
    if t.cells_around < 8 || !t.cells_around.is_multiple_of(4) {
        return Err("cells_around must be a multiple of 4 and at least 8".into());
    }
    if !(t.core_fraction > 0.1 && t.core_fraction < 0.9) {
        return Err("core_fraction must lie between 0.1 and 0.9".into());
    }
    if t.max_growth.is_nan() || t.max_growth <= 1.0 {
        return Err("the growth must be above 1".into());
    }
    if let Some(h) = t.first_height {
        positive(h, "the first height")?;
    }
    for (length, from, what) in [
        (t.upstream, rb, "the start of the main pipe"),
        (t.downstream, rb, "the end of the main pipe"),
        (t.branch, r, "the end of the branch"),
    ] {
        if !(length.is_finite() && length > from + 0.25 * rb) {
            return Err(format!("{what} is too close to the junction"));
        }
    }
    let side = t.half.unwrap_or_else(|| t.along.cross(t.up));
    let at = |x: f64, y: f64, z: f64| t.origin + t.along * x + t.up * y + side * z;
    let c = t.core_fraction * r * FRAC_1_SQRT_2;
    let cb = BRANCH_CORE * rb * FRAC_1_SQRT_2;
    let (q, qb) = (r * FRAC_1_SQRT_2, rb * FRAC_1_SQRT_2);
    // the stations beside the junction: a main radius off the branch, or
    // halfway to the end of a short arm
    let beside = |length: f64| (rb + r).min(0.5 * (rb + length));
    let above = (r + rb).min(0.5 * (r + t.branch));
    let mut b = Builder {
        vertices: Vec::new(),
        nodes: HashMap::new(),
        blocks: Vec::new(),
        walls: Vec::new(),
        symmetry: Vec::new(),
        ends: Default::default(),
    };
    for (k, x) in [
        (0, -t.upstream),
        (1, -beside(t.upstream)),
        (4, beside(t.downstream)),
        (5, t.downstream),
    ] {
        for (i, (y, z)) in [(1.0, 0.0), (1.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)]
            .into_iter()
            .enumerate()
        {
            b.put(Node::Core(k, i), at(x, c * y, c * z));
            let wall = if z == 0.0 { r } else { q };
            b.put(Node::Wall(k, i), at(x, wall * y, wall * z));
        }
    }
    // the two stations of the junction: the upper corners on the core of
    // the branch and on the curve where the pipes meet
    for (k, s) in [(2, -1.0), (3, 1.0)] {
        b.put(Node::Core(k, 0), at(s * cb, c, 0.0));
        b.put(Node::Core(k, 1), at(s * cb, c, cb));
        b.put(Node::Core(k, 2), at(s * cb, -c, c));
        b.put(Node::Core(k, 3), at(s * cb, -c, 0.0));
        b.put(Node::Wall(k, 0), at(s * rb, r, 0.0));
        b.put(Node::Wall(k, 1), at(s * qb, (r * r - qb * qb).sqrt(), qb));
        b.put(Node::Wall(k, 2), at(s * cb, -q, q));
        b.put(Node::Wall(k, 3), at(s * cb, -r, 0.0));
    }
    // the branch, round from the upstream side of the plane
    let round = [(-1.0, 0.0), (-1.0, 1.0), (1.0, 1.0), (1.0, 0.0)];
    for (k, y) in [(1, above), (2, t.branch)] {
        for (i, (x, z)) in round.into_iter().enumerate() {
            b.put(Node::BranchCore(k, i), at(cb * x, y, cb * z));
            let wall = if z == 0.0 { rb } else { qb };
            b.put(Node::BranchWall(k, i), at(wall * x, y, wall * z));
        }
    }

    // the cells: a quarter of a section, half of that, along the arms
    let size = TAU * r / t.cells_around as f64;
    let quarter = t.cells_around / 4;
    let eighth = quarter.div_ceil(2);
    let quarter = 2 * eighth;
    let radial = radial_cells(
        r * (1.0 - t.core_fraction),
        size,
        t.first_height,
        t.max_growth,
    );
    let along = |l: f64, s: f64| (l / s).round().max(2.0) as usize;
    // the cells over the mouth of the branch are smaller; those beside it
    // go over to the size of the arms
    let between = 0.5 * (size + 2.0 * cb / quarter as f64);

    let core = |k: usize| [0, 1, 2, 3].map(|i| Node::Core(k, i));
    let join = |a: [Node; 4], z: [Node; 4]| [a[0], a[1], a[2], a[3], z[0], z[1], z[2], z[3]];
    for (k, n) in [
        (0, along(t.upstream - beside(t.upstream), size)),
        (1, along(beside(t.upstream) - 0.5 * (cb + rb), between)),
        (2, quarter),
        (3, along(beside(t.downstream) - 0.5 * (cb + rb), between)),
        (4, along(t.downstream - beside(t.downstream), size)),
    ] {
        let next = k + 1;
        b.blocks
            .push((join(core(k), core(next)), [eighth, quarter, n]));
        b.symmetry.push([
            Node::Core(k, 0),
            Node::Core(k, 3),
            Node::Core(next, 3),
            Node::Core(next, 0),
        ]);
        for (i, m) in [(0, eighth), (1, quarter), (2, eighth)] {
            // the mouth of the branch
            if k == 2 && i == 0 {
                continue;
            }
            let face = |k: usize| {
                [
                    Node::Core(k, i),
                    Node::Wall(k, i),
                    Node::Wall(k, i + 1),
                    Node::Core(k, i + 1),
                ]
            };
            b.blocks.push((join(face(k), face(next)), [radial, m, n]));
            b.walls.push([
                Node::Wall(k, i),
                Node::Wall(k, i + 1),
                Node::Wall(next, i + 1),
                Node::Wall(next, i),
            ]);
        }
        for i in [0, 3] {
            if !(k == 2 && i == 0) {
                b.symmetry.push([
                    Node::Core(k, i),
                    Node::Wall(k, i),
                    Node::Wall(next, i),
                    Node::Core(next, i),
                ]);
            }
        }
    }
    // the branch stands on the upper corners of the junction's stations
    let foot = [(2, 0), (2, 1), (3, 1), (3, 0)];
    let inner = |k: usize, i: usize| match k {
        0 => Node::Core(foot[i].0, foot[i].1),
        _ => Node::BranchCore(k, i),
    };
    let outer = |k: usize, i: usize| match k {
        0 => Node::Wall(foot[i].0, foot[i].1),
        _ => Node::BranchWall(k, i),
    };
    for (k, n) in [
        (0, along(above - r, between)),
        (1, along(t.branch - above, size)),
    ] {
        let next = k + 1;
        b.blocks.push((
            join(
                [0, 1, 2, 3].map(|i| inner(k, i)),
                [0, 1, 2, 3].map(|i| inner(next, i)),
            ),
            [eighth, quarter, n],
        ));
        b.symmetry
            .push([inner(k, 0), inner(k, 3), inner(next, 3), inner(next, 0)]);
        for (i, m) in [(0, eighth), (1, quarter), (2, eighth)] {
            let face = |k: usize| [inner(k, i), outer(k, i), outer(k, i + 1), inner(k, i + 1)];
            b.blocks.push((join(face(k), face(next)), [radial, m, n]));
            b.walls.push([
                outer(k, i),
                outer(k, i + 1),
                outer(next, i + 1),
                outer(next, i),
            ]);
        }
        for i in [0, 3] {
            b.symmetry
                .push([inner(k, i), outer(k, i), outer(next, i), inner(next, i)]);
        }
    }
    let cap = |core: &dyn Fn(usize) -> Node, wall: &dyn Fn(usize) -> Node| {
        let mut f = vec![[core(0), core(1), core(2), core(3)]];
        f.extend((0..3).map(|i| [core(i), wall(i), wall(i + 1), core(i + 1)]));
        f
    };
    b.ends = [
        cap(&|i| Node::Core(0, i), &|i| Node::Wall(0, i)),
        cap(&|i| Node::Core(5, i), &|i| Node::Wall(5, i)),
        cap(&|i| Node::BranchCore(2, i), &|i| Node::BranchWall(2, i)),
    ];
    Ok(TeeBlocks {
        topology: assemble(t, b, side)?,
        cell_size: size,
        radial_cells: radial,
    })
}

/// The topology of the half, or of the half and its mirror image.
fn assemble(t: &Tee, b: Builder, side: Vec3) -> Result<BlockTopology, String> {
    let Builder {
        mut vertices,
        nodes,
        blocks,
        walls,
        symmetry,
        ends,
    } = b;
    // per half: the vertex of a corner; corners in the plane are shared
    let flat = 1e-9 * t.main_radius;
    let mut images: Vec<Vec<usize>> = vec![(0..vertices.len()).collect()];
    if t.half.is_none() {
        let mirrored = (0..vertices.len())
            .map(|i| {
                let off = (vertices[i] - t.origin).dot(side);
                if off.abs() <= flat {
                    return i;
                }
                vertices.push(vertices[i] - side * (2.0 * off));
                vertices.len() - 1
            })
            .collect();
        images.push(mirrored);
    }
    let mut out = BlockTopology {
        junctions: Vec::new(),
        vertices,
        edges: Vec::new(),
        blocks: Vec::new(),
        patches: Vec::new(),
        surfaces: Vec::new(),
        meshes: Vec::new(),
    };
    let faces = |list: &[[Node; 4]]| -> Vec<[usize; 4]> {
        images
            .iter()
            .flat_map(|m| list.iter().map(|f| f.map(|n| m[nodes[&n]])))
            .collect()
    };
    let mut patches = vec![
        (UPSTREAM, faces(&ends[0])),
        (DOWNSTREAM, faces(&ends[1])),
        (BRANCH, faces(&ends[2])),
        (WALL, faces(&walls)),
    ];
    if t.half.is_some() {
        patches.push((SYMMETRY, faces(&symmetry)));
    }
    out.patches = patches
        .into_iter()
        .map(|(name, faces)| PatchSpec {
            name: name.into(),
            faces,
        })
        .collect();
    for m in &images {
        for (corners, cells) in &blocks {
            let mut v = corners.map(|n| m[nodes[&n]]);
            let mut cells = *cells;
            let p = v.map(|i| out.vertices[i]);
            // right-handed: turn the section the other way round
            if (p[1] - p[0]).cross(p[3] - p[0]).dot(p[4] - p[0]) < 0.0 {
                v = [v[0], v[3], v[2], v[1], v[4], v[7], v[6], v[5]];
                cells.swap(0, 1);
            }
            out.blocks.push(BlockSpec {
                vertices: v,
                cells,
                domain: "fluid".into(),
            });
        }
        if let Some(h) = t.first_height {
            let mut lines: Vec<[usize; 2]> = nodes
                .iter()
                .filter_map(|(n, &i)| {
                    let wall = match *n {
                        Node::Core(k, i) => Node::Wall(k, i),
                        Node::BranchCore(k, i) => Node::BranchWall(k, i),
                        _ => return None,
                    };
                    Some([m[i], m[nodes[&wall]]])
                })
                .collect();
            lines.sort_unstable();
            for vertices in lines {
                // those in the plane belong to both halves
                if out.edges.iter().any(|e| e.vertices == vertices) {
                    continue;
                }
                out.edges.push(EdgeSpec {
                    vertices,
                    curve: Curve::Line,
                    distribution: Distribution::Geometric {
                        spacing: h,
                        at: EdgeEnd::End,
                    },
                });
            }
        }
    }
    super::check(&out).map_err(|issues| {
        issues
            .iter()
            .map(|i| i.message.clone())
            .collect::<Vec<_>>()
            .join("; ")
    })?;
    Ok(out)
}
