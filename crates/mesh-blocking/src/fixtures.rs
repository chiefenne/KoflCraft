//! Made-up block topologies for the tests of this crate and of the crates
//! that build on it (feature `fixtures`): a wedge whose first block is a
//! triangle, the wedge in two layers and turned in space, and a
//! tetrahedron as one block, alone, on a slab and on a box. Each passes
//! the check.

use mesh_core::block::{BLOCK_FACES, face_key};

use crate::edit::face_vertices;
use crate::triangle::rotated;
use crate::{BlockFile, PatchFile, TOPOLOGY_FORMAT, TOPOLOGY_FORMAT_VERSION, TopologyFile, check};

/// Two blocks extruded along z: a triangle with a flat corner at
/// vertex 1 (171°) and a neighbour across its side 2–3.
pub fn wedge() -> TopologyFile {
    let plane = [
        [0.0, 0.0],
        [1.0, -0.08],
        [2.0, 0.0],
        [1.0, 1.7],
        [3.2, 0.0],
        [2.4, 1.8],
    ];
    let mut vertices = Vec::new();
    for z in [0.0, 0.1] {
        for p in plane {
            vertices.push([p[0], p[1], z]);
        }
    }
    let b = |q: [usize; 4]| {
        [
            q[0],
            q[1],
            q[2],
            q[3],
            q[0] + 6,
            q[1] + 6,
            q[2] + 6,
            q[3] + 6,
        ]
    };
    let blocks = vec![
        BlockFile {
            vertices: b([0, 1, 2, 3]),
            cells: [4, 4, 1],
            domain: "fluid".into(),
            name: None,
        },
        BlockFile {
            vertices: b([2, 4, 5, 3]),
            cells: [5, 4, 1],
            domain: "fluid".into(),
            name: None,
        },
    ];
    let side = |p: usize, q: usize| [p, q, q + 6, p + 6];
    let patches = vec![
        PatchFile {
            name: "wall".into(),
            role: None,
            periodic: None,
            faces: vec![side(0, 1), side(1, 2), side(3, 0)],
        },
        PatchFile {
            name: "outlet".into(),
            role: None,
            periodic: None,
            faces: vec![side(2, 4), side(4, 5), side(5, 3)],
        },
        PatchFile {
            name: "symmetry".into(),
            role: None,
            periodic: None,
            faces: blocks
                .iter()
                .flat_map(|x| {
                    let v = x.vertices;
                    [[v[0], v[1], v[2], v[3]], [v[4], v[5], v[6], v[7]]]
                })
                .collect(),
        },
    ];
    TopologyFile {
        revolutions: Vec::new(),
        zones: Vec::new(),
        ties: Default::default(),
        format: TOPOLOGY_FORMAT.into(),
        format_version: TOPOLOGY_FORMAT_VERSION.into(),
        vertices,
        edges: Vec::new(),
        blocks,
        patches,
        surfaces: Vec::new(),
        junctions: Vec::new(),
        interfaces: Vec::new(),
        reference: None,
        meshes: Vec::new(),
        exact: Vec::new(),
        proposal: None,
        units: None,
    }
}

/// The wedge with a second layer of blocks on top (z 0.1 to 0.2).
pub fn two_layers() -> TopologyFile {
    let mut g = wedge();
    let top: Vec<[f64; 3]> = (6..12)
        .map(|v| [g.vertices[v][0], g.vertices[v][1], 0.2])
        .collect();
    g.vertices.extend(top);
    for b in 0..2 {
        let mut upper = g.blocks[b].clone();
        let v = upper.vertices;
        upper.vertices = [
            v[4],
            v[5],
            v[6],
            v[7],
            v[4] + 6,
            v[5] + 6,
            v[6] + 6,
            v[7] + 6,
        ];
        g.blocks.push(upper);
    }
    // the old top faces are interior now; the new top faces are symmetry
    let sym = g.patches.iter_mut().find(|p| p.name == "symmetry").unwrap();
    sym.faces.retain(|f| f.iter().all(|&v| v < 6));
    for b in &g.blocks[2..4] {
        let v = b.vertices;
        sym.faces.push([v[4], v[5], v[6], v[7]]);
    }
    let side = |p: usize, q: usize| [p + 6, q + 6, q + 12, p + 12];
    for (name, sides) in [
        ("wall", vec![side(0, 1), side(1, 2), side(3, 0)]),
        ("outlet", vec![side(2, 4), side(4, 5), side(5, 3)]),
    ] {
        g.patches
            .iter_mut()
            .find(|p| p.name == name)
            .unwrap()
            .faces
            .extend(sides);
    }
    check(&g).unwrap();
    g
}

/// The wedge turned so that its flat edge runs along x, with the
/// blocks' local frames turned too (k is no longer the edge).
pub fn turned(f: &TopologyFile) -> TopologyFile {
    let mut g = f.clone();
    for v in &mut g.vertices {
        *v = [v[2], v[0], v[1]];
    }
    for b in &mut g.blocks {
        *b = rotated(b, [2, 0, 1], [false; 3]);
    }
    check(&g).unwrap();
    g
}

/// A tetrahedron P0 = origin, P1 = x, P2 = y, P3 = z as one hex block;
/// the flat vertices and v6 are pushed 0.04 outward in their faces.
pub fn tet() -> TopologyFile {
    let s = 0.04 / 2f64.sqrt();
    let t = 0.04 / 3f64.sqrt();
    let vertices = vec![
        [0.0, 0.0, 0.0],                               // 0 P0
        [1.0, 0.0, 0.0],                               // 1 P1
        [0.5 + s, 0.5 + s, 0.0],                       // 2 m12
        [0.0, 1.0, 0.0],                               // 3 P2
        [0.0, 0.0, 1.0],                               // 4 P3
        [0.5 + s, 0.0, 0.5 + s],                       // 5 m13
        [1.0 / 3.0 + t, 1.0 / 3.0 + t, 1.0 / 3.0 + t], // 6 F0
        [0.0, 0.5 + s, 0.5 + s],                       // 7 m23
    ];
    let block = BlockFile {
        vertices: [0, 1, 2, 3, 4, 5, 6, 7],
        cells: [4, 5, 6],
        domain: "fluid".into(),
        name: None,
    };
    let faces: Vec<[usize; 4]> = (0..6).map(|f| face_vertices(&block.vertices, f)).collect();
    TopologyFile {
        revolutions: Vec::new(),
        zones: Vec::new(),
        ties: Default::default(),
        format: TOPOLOGY_FORMAT.into(),
        format_version: TOPOLOGY_FORMAT_VERSION.into(),
        vertices,
        edges: Vec::new(),
        blocks: vec![block],
        patches: vec![
            PatchFile {
                name: "wall".into(),
                role: None,
                periodic: None,
                faces: (0..6)
                    .filter(|&g| BLOCK_FACES[g].1 == 0)
                    .map(|g| faces[g])
                    .collect(),
            },
            PatchFile {
                name: "outlet".into(),
                role: None,
                periodic: None,
                faces: (0..6)
                    .filter(|&g| BLOCK_FACES[g].1 == 1)
                    .map(|g| faces[g])
                    .collect(),
            },
        ],
        surfaces: Vec::new(),
        junctions: Vec::new(),
        interfaces: Vec::new(),
        reference: None,
        meshes: Vec::new(),
        exact: Vec::new(),
        proposal: None,
        units: None,
    }
}

/// The tet with a slab under its triangle P0 P1 m12 P2 (z = 0), the
/// slab a prism along z.
pub fn tet_on_slab() -> TopologyFile {
    let mut f = tet();
    let base = f.vertices.len();
    for i in [0, 1, 2, 3] {
        let p = f.vertices[i];
        f.vertices.push([p[0], p[1], -0.5]);
    }
    f.blocks.push(BlockFile {
        vertices: [base, base + 1, base + 2, base + 3, 0, 1, 2, 3],
        cells: [4, 5, 6],
        domain: "fluid".into(),
        name: None,
    });
    let k0 = face_key([0, 1, 2, 3]);
    for p in &mut f.patches {
        p.faces.retain(|x| face_key(*x) != k0);
    }
    let slab: Vec<[usize; 4]> = (0..6)
        .map(|g| face_vertices(&f.blocks[1].vertices, g))
        .filter(|x| face_key(*x) != k0)
        .collect();
    f.patches[1].faces.extend(slab);
    check(&f).unwrap();
    f
}

/// The tet on a box whose bottom is a real quadrilateral (no flat
/// corner), so the box cannot take a prism column.
pub fn tet_on_box() -> TopologyFile {
    let mut f = tet_on_slab();
    let base = f.vertices.len() - 4;
    for (i, p) in [[-0.2, -0.2], [1.2, -0.2], [1.2, 1.2], [-0.2, 1.2]]
        .iter()
        .enumerate()
    {
        f.vertices[base + i] = [p[0], p[1], -0.5];
    }
    check(&f).unwrap();
    f
}
