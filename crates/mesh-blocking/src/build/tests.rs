use serde_json::json;

use super::*;
use crate::edit::apply;
use crate::file::{EdgeChoices, SurfaceFile, SurfaceShape};
use crate::{PatchRole, TOPOLOGY_FORMAT, check};

const R: f64 = 0.05;
const L: f64 = 0.4;

/// A tube along x of `rings` rings of `around` points each, open at both
/// ends; `ring(j, a)` is the point of ring j at angle a.
fn tube(
    around: usize,
    rings: usize,
    ring: impl Fn(usize, f64) -> Vec3,
) -> (Vec<Vec3>, Vec<[usize; 3]>) {
    let mut v = Vec::new();
    for j in 0..rings {
        for i in 0..around {
            v.push(ring(j, std::f64::consts::TAU * i as f64 / around as f64));
        }
    }
    let id = |i: usize, j: usize| j * around + i % around;
    let mut t = Vec::new();
    for j in 0..rings - 1 {
        for i in 0..around {
            t.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
            t.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
        }
    }
    (v, t)
}

/// A wall: its name, points and triangles.
type Facets<'a> = (&'a str, Vec<Vec3>, Vec<[usize; 3]>);

/// An empty blocking file, on a wall `name` of these facets when given.
fn empty(wall: Option<Facets>) -> TopologyFile {
    let mut f: TopologyFile = serde_json::from_value(json!({
        "format": TOPOLOGY_FORMAT, "format_version": "1.0",
        "vertices": [], "blocks": [], "patches": [],
    }))
    .unwrap();
    if let Some((name, v, t)) = wall {
        f.surfaces.push(SurfaceFile {
            name: name.into(),
            shape: SurfaceShape::Stl {
                file: format!("{name}.stl"),
                patch_map: None,
                patches: Vec::new(),
            },
            faces: Vec::new(),
            edges: EdgeChoices::default(),
        });
        f.meshes.push((name.into(), v, t));
    }
    f
}

/// A round pipe of radius R and length L along x.
fn pipe() -> TopologyFile {
    let (v, t) = tube(64, 41, |j, a| {
        Vec3::new(L * j as f64 / 40.0, R * a.cos(), R * a.sin())
    });
    empty(Some(("pipe", v, t)))
}

/// A square duct, side 2R, length L along x: four sharp creases along it.
fn duct() -> TopologyFile {
    let (v, t) = tube(16, 21, |j, a| {
        let k = (a / std::f64::consts::TAU * 16.0).round() as usize;
        let (side, step) = (k / 4, (k % 4) as f64 / 4.0);
        let (y, z) = match side {
            0 => (R, -R + 2.0 * R * step),
            1 => (R - 2.0 * R * step, R),
            2 => (-R, R - 2.0 * R * step),
            _ => (-R + 2.0 * R * step, -R),
        };
        Vec3::new(L * j as f64 / 20.0, y, z)
    });
    empty(Some(("duct", v, t)))
}

/// The built file with the walls' facets back, as the check reads it.
fn walled(built: &Built, from: &TopologyFile) -> TopologyFile {
    let mut f = built.file.clone();
    f.meshes = from.meshes.clone();
    f.exact = from.exact.clone();
    f
}

fn new(p: [f64; 3]) -> Corner {
    Corner::New { at: p, tie: None }
}

fn old(corner: usize) -> Corner {
    Corner::Old { corner }
}

fn cube(x: f64) -> [[f64; 3]; 8] {
    [
        [x, 0.0, 0.0],
        [x + 1.0, 0.0, 0.0],
        [x + 1.0, 1.0, 0.0],
        [x, 1.0, 0.0],
        [x, 0.0, 1.0],
        [x + 1.0, 0.0, 1.0],
        [x + 1.0, 1.0, 1.0],
        [x, 1.0, 1.0],
    ]
}

/// The signed volume of block `b`'s corner tetrahedron at corner 0.
fn handed(f: &TopologyFile, b: usize) -> f64 {
    let p = f.blocks[b].vertices.map(|v| v3(f.vertices[v]));
    (p[1] - p[0]).cross(p[3] - p[0]).dot(p[4] - p[0])
}

/// Invariant: eight corners clicked in any order (four of one face, then
/// four of the face across, each four in any order) make one
/// right-handed block in an empty file, its faces on the patch `open`;
/// the next block takes the counts of the chains it joins, and where two
/// joined chains disagree the first one's count wins, so the whole check
/// passes. Breaks if the ring order or the pairing of the two faces goes
/// wrong (a twisted or folded block), the block is left-handed, or counts
/// are not taken from the neighbours (the check refuses mismatched
/// chains). No other test builds a block from corners.
#[test]
fn a_block_of_eight_corners_in_any_order() {
    let f = empty(None);
    let walls = Walls::of(&f);
    let c = cube(0.0);
    // clicked crosswise, the second face turned and mirrored
    let clicks = [c[0], c[2], c[1], c[3], c[6], c[4], c[7], c[5]].map(new);
    let built = block_of_corners(&f, &walls, &clicks, 4).unwrap();
    assert_eq!(built.blocks, [0]);
    assert_eq!(built.corners, (0..8).collect::<Vec<_>>());
    assert!(handed(&built.file, 0) > 0.0);
    let ck = check(&built.file).unwrap();
    assert_eq!(ck["cells"], 64);
    assert_eq!(built.file.patches.len(), 1);
    assert_eq!(built.file.patches[0].name, OPEN_PATCH);
    assert_eq!(built.file.patches[0].faces.len(), 6);
    // the edits alone make the same file
    let (again, _) = run(&f, &built.edits).unwrap();
    assert_eq!(again.blocks, built.file.blocks);

    // a second block on four of its corners takes their counts
    let mut g = built.file;
    let d = cube(1.0);
    let corners = [
        old(1),
        old(2),
        old(5),
        old(6),
        new(d[1]),
        new(d[2]),
        new(d[5]),
        new(d[6]),
    ];
    let two = block_of_corners(&g, &walls, &corners, 7).unwrap();
    assert_eq!(
        two.file.blocks[1].cells.iter().filter(|&&n| n == 4).count(),
        2
    );
    assert!(two.file.blocks[1].cells.contains(&7));
    assert!(handed(&two.file, 1) > 0.0);
    check(&two.file).unwrap();

    // a block between two blocks of different counts: the first wins
    let e = cube(3.0);
    let three = block_of_corners(&two.file, &walls, &e.map(new), 6).unwrap();
    g = three.file;
    // block 1's face at x = 2 (corners 8..12) and block 2's at x = 3
    let gap = [
        old(8),
        old(9),
        old(10),
        old(11),
        old(12),
        old(15),
        old(16),
        old(19),
    ];
    let joined = block_of_corners(&g, &walls, &gap, 2).unwrap();
    assert!(
        joined
            .edits
            .iter()
            .any(|e| matches!(e, Edit::SetCount { .. }))
    );
    let ck = check(&joined.file).unwrap();
    assert_eq!(ck["blocks"], 4);
    // refusals
    let same = block_of_corners(&joined.file, &walls, &gap, 2).unwrap_err();
    assert!(same.message.contains("already"), "{}", same.message);
    let twice = [
        old(0),
        old(0),
        old(2),
        old(3),
        old(4),
        old(5),
        old(6),
        old(7),
    ];
    assert!(block_of_corners(&joined.file, &walls, &twice, 2).is_err());
    let flat = [c[0], c[1], c[2], c[3], c[0], c[1], c[2], c[3]].map(new);
    assert!(block_of_corners(&f, &walls, &flat, 2).is_err());
    assert!(
        block_of_corners(
            &f,
            &walls,
            &[
                old(99),
                old(1),
                old(2),
                old(3),
                old(4),
                old(5),
                old(6),
                old(7)
            ],
            2
        )
        .is_err()
    );
}

/// Invariant: four corners tied to the wall of a duct's floor make a face
/// that is pulled off the wall into a block: its far corners move along
/// the wall's normal into the duct, free; its face on the floor goes on
/// the duct's surface and on a patch of its name with the role wall, the
/// other five on `open`; the whole check (which measures wall corners
/// against the curved wall) passes. Breaks if the way of growing is not
/// a pull, the normal points out of the duct, or the floor face is not
/// sorted onto the wall (kofl would not lay its grid there). No other
/// test pulls a face.
#[test]
fn a_wall_quad_is_pulled_off_the_wall() {
    let f = duct();
    let walls = Walls::of(&f);
    let floor = |x: f64, y: f64| Corner::New {
        at: [x, y, -R],
        tie: Some(Tie::Wall {
            surface: "duct".into(),
        }),
    };
    // seen from inside the duct (from +z) counter-clockwise: normal +z
    let ring = [
        floor(0.1, -0.5 * R),
        floor(0.2, -0.5 * R),
        floor(0.2, 0.5 * R),
        floor(0.1, 0.5 * R),
    ];
    let built = block_on_face(&f, &walls, &ring, 0.5 * R, false, 3).unwrap();
    assert_eq!(built.way, Some(GrowWay::Pull));
    let b = &built.file;
    for v in 4..8 {
        let p = b.vertices[v];
        assert!(
            (p[2] - (-0.5 * R)).abs() < 1e-6,
            "pulled straight up off the flat floor: {p:?}"
        );
        assert!(!b.ties.contains_key(&v), "far corners inside are free");
    }
    let wall = b.patches.iter().find(|p| p.name == "duct").unwrap();
    assert_eq!(wall.role, Some(PatchRole::Wall));
    assert_eq!(wall.faces.len(), 1);
    assert_eq!(b.surfaces[0].faces.len(), 1);
    assert_eq!(
        b.patches
            .iter()
            .find(|p| p.name == OPEN_PATCH)
            .unwrap()
            .faces
            .len(),
        5
    );
    check(&walled(&built, &f)).unwrap();
    // pulled the other way it leaves the duct: straight out, still a block
    let out = block_on_face(&f, &walls, &ring, -0.5 * R, false, 3).unwrap();
    assert!(out.file.vertices[4][2] < -R);
}

/// Invariant: the section under a point of a pipe's wall is a face of
/// four wall-tied corners round the pipe; swept along the pipe it makes a
/// block whose far corners are on the wall a sweep's length on and tied
/// there; its four sides lie on the wall and are sorted onto it, its two
/// ends stay open; the whole check passes. A sweep past the pipe's end
/// stops there and says so. On a square duct the section's corners are
/// the creases', tied to those lines, and stay on them in the sweep.
/// Breaks if the section, the march or the tie of a swept corner goes
/// wrong, or if side faces of a duct block are not taken for wall faces
/// (or the end faces are). No other test sweeps.
#[test]
fn a_section_is_swept_along_the_duct() {
    let f = pipe();
    let walls = Walls::of(&f);
    let s = section_under(&walls, Vec3::new(0.1, 0.0, R)).unwrap();
    assert_eq!(s.surface, "pipe");
    assert!(
        (s.section.centre.x - 0.1).abs() < 1e-3,
        "{:?}",
        s.section.centre
    );
    for (p, t) in &s.corners {
        assert!(((p.y * p.y + p.z * p.z).sqrt() - R).abs() < 1e-4 * R);
        assert!(matches!(t, Tie::Wall { .. }));
    }
    let ring: [Corner; 4] = s.corners.clone().map(|(p, t)| Corner::New {
        at: a3(p),
        tie: Some(t),
    });
    // the ring's normal points one way along the pipe; grow along +x
    let n = newell(&s.corners.map(|c| c.0));
    let along = if n.x > 0.0 { 0.1 } else { -0.1 };
    let built = block_on_face(&f, &walls, &ring, along, false, 4).unwrap();
    assert_eq!(built.way, Some(GrowWay::Sweep));
    assert_eq!(built.stop, Some(MarchStop::Reached));
    for v in 4..8 {
        let p = built.file.vertices[v];
        assert!((p[0] - 0.2).abs() < 2e-3, "{p:?}");
        assert!(((p[1] * p[1] + p[2] * p[2]).sqrt() - R).abs() < 1e-4 * R);
        assert!(matches!(built.file.ties.get(&v), Some(Tie::Wall { .. })));
    }
    let wall = built
        .file
        .patches
        .iter()
        .find(|p| p.name == "pipe")
        .unwrap();
    assert_eq!(wall.faces.len(), 4);
    assert_eq!(
        built
            .file
            .patches
            .iter()
            .find(|p| p.name == OPEN_PATCH)
            .unwrap()
            .faces
            .len(),
        2
    );
    check(&walled(&built, &f)).unwrap();
    // past the end it stops there
    let far = block_on_face(&f, &walls, &ring, 10.0 * along, false, 4).unwrap();
    assert_eq!(far.stop, Some(MarchStop::End));
    assert!(far.file.vertices[4][0] > L - 0.25 * R);

    // the square duct: corners on the creases, kept on them
    let f = duct();
    let walls = Walls::of(&f);
    let s = section_under(&walls, Vec3::new(0.1, 0.0, -R)).unwrap();
    assert!(
        s.corners.iter().all(|c| matches!(c.1, Tie::Line { .. })),
        "{:?}",
        s.corners
    );
    let ring = s.corners.clone().map(|(p, t)| Corner::New {
        at: a3(p),
        tie: Some(t),
    });
    let n = newell(&s.corners.map(|c| c.0));
    let built = block_on_face(
        &f,
        &walls,
        &ring,
        if n.x > 0.0 { 0.1 } else { -0.1 },
        false,
        4,
    )
    .unwrap();
    for v in 4..8 {
        let p = built.file.vertices[v];
        assert!(
            (p[1].abs() - R).abs() < 1e-6 && (p[2].abs() - R).abs() < 1e-6,
            "{p:?}"
        );
        assert!(matches!(built.file.ties.get(&v), Some(Tie::Line { .. })));
    }
    // every corner is on a crease, where the wall has two normals: the
    // sides still go to the wall by their middles, the ends stay open
    let count = |name: &str| {
        built
            .file
            .patches
            .iter()
            .find(|p| p.name == name)
            .map_or(0, |p| p.faces.len())
    };
    assert_eq!((count("duct"), count(OPEN_PATCH)), (4, 2));
    check(&walled(&built, &f)).unwrap();
}

/// Invariant: an outside face of a block is extruded into a block that
/// shares the face's corners and counts; across a duct it is swept, with
/// Alt moved straight; a front of faces that face the same way is found
/// edge by edge and extruded together, the faces' shared corners shared
/// by the new blocks too; a face shared by two blocks is refused. Breaks
/// if extrude grows the wrong way (into its own block), loses the shared
/// corners (the front's blocks would not touch) or the counts. No other
/// test extrudes.
#[test]
fn an_outside_face_and_a_front_are_extruded() {
    let f = pipe();
    let walls = Walls::of(&f);
    let s = section_under(&walls, Vec3::new(0.1, 0.0, R)).unwrap();
    let ring = s.corners.clone().map(|(p, t)| Corner::New {
        at: a3(p),
        tie: Some(t),
    });
    let n = newell(&s.corners.map(|c| c.0));
    let first = block_on_face(
        &f,
        &walls,
        &ring,
        if n.x > 0.0 { 0.1 } else { -0.1 },
        false,
        4,
    )
    .unwrap();
    let g = walled(&first, &f);
    // the open end at x = 0.2
    let end = outside_faces(&g, 0)
        .into_iter()
        .find(|q| q.iter().all(|&v| g.vertices[v][0] > 0.15))
        .unwrap();
    let ext = extrude(&g, &walls, &[end], 0.05, false, 9).unwrap();
    assert_eq!(ext.way, Some(GrowWay::Sweep));
    assert_eq!(ext.corners.len(), 4);
    assert!(
        ext.corners
            .iter()
            .all(|&v| (ext.file.vertices[v][0] - 0.25).abs() < 2e-3)
    );
    assert_eq!(
        ext.file.blocks[1].cells.iter().filter(|&&n| n == 4).count(),
        2
    );
    assert!(ext.file.blocks[1].cells.contains(&9));
    check(&walled(&ext, &f)).unwrap();
    let straight = extrude(&g, &walls, &[end], 0.05, true, 9).unwrap();
    assert_eq!(straight.way, Some(GrowWay::Straight));

    // a front: two cubes side by side, their top faces together
    let h = empty(None);
    let none = Walls::of(&h);
    let one = block_of_corners(&h, &none, &cube(0.0).map(new), 2).unwrap();
    let d = cube(1.0);
    let two = block_of_corners(
        &one.file,
        &none,
        &[
            old(1),
            old(2),
            old(5),
            old(6),
            new(d[1]),
            new(d[2]),
            new(d[5]),
            new(d[6]),
        ],
        2,
    )
    .unwrap();
    let top = outside_faces(&two.file, 0)
        .into_iter()
        .find(|q| q.iter().all(|&v| two.file.vertices[v][2] > 0.5))
        .unwrap();
    let front = front_of(&two.file, &none, top);
    assert_eq!(front.len(), 2);
    let up = extrude(&two.file, &none, &front, 0.5, false, 2).unwrap();
    assert_eq!(up.blocks.len(), 2);
    assert_eq!(
        up.corners.len(),
        6,
        "the shared edge's corners are made once"
    );
    assert!(
        up.corners
            .iter()
            .all(|&v| (up.file.vertices[v][2] - 1.5).abs() < 1e-12)
    );
    let ck = check(&up.file).unwrap();
    assert_eq!(ck["blocks"], 4);
    let shared = [1, 2, 5, 6];
    let inner = extrude(&two.file, &none, &[shared], 0.5, false, 2);
    assert!(inner.is_err());
}

/// Invariant: a split cuts the whole chain at the cell border nearest
/// the point asked for, read from the edge's first corner; a new corner
/// on an edge of a wall face is put on the wall and tied there, one on a
/// crease stays on the crease; a chain of one cell is refused. Breaks if
/// the share is read from the wrong end, the cut is not at a cell border
/// or new wall corners are left on the chord (kofl would refuse the
/// wall face). No other test splits through the editor's way.
#[test]
fn a_chain_is_split_and_new_wall_corners_stay_on_the_wall() {
    let f = pipe();
    let walls = Walls::of(&f);
    let s = section_under(&walls, Vec3::new(0.1, 0.0, R)).unwrap();
    let ring = s.corners.clone().map(|(p, t)| Corner::New {
        at: a3(p),
        tie: Some(t),
    });
    let n = newell(&s.corners.map(|c| c.0));
    let built = block_on_face(
        &f,
        &walls,
        &ring,
        if n.x > 0.0 { 0.1 } else { -0.1 },
        false,
        4,
    )
    .unwrap();
    let g = walled(&built, &f);
    // an edge across the pipe at its start: from corner 0 to corner 1
    let cut = split(&g, &walls, [0, 1], 0.3).unwrap();
    let Edit::SplitBlock { at, .. } = cut.edits[0] else {
        panic!("{:?}", cut.edits[0]);
    };
    assert!(
        at == 1 || at == 3,
        "nearest border to 0.3 of 4 cells, from the right end: {at}"
    );
    assert_eq!(cut.file.blocks.len(), 2);
    for &v in &cut.corners {
        let p = cut.file.vertices[v];
        assert!(
            ((p[1] * p[1] + p[2] * p[2]).sqrt() - R).abs() < 1e-4 * R,
            "{p:?}"
        );
        assert!(matches!(cut.file.ties.get(&v), Some(Tie::Wall { .. })));
    }
    check(&walled(&cut, &f)).unwrap();
    // along the pipe: an edge from corner 0 to its far corner
    let along = (4..8)
        .find(|&v| {
            (built.file.vertices[v][1] - built.file.vertices[0][1]).abs() < 1e-3
                && (built.file.vertices[v][2] - built.file.vertices[0][2]).abs() < 1e-3
        })
        .unwrap();
    let mid = split(&g, &walls, [0, along], 0.5).unwrap();
    assert!(
        mid.corners
            .iter()
            .all(|&v| (mid.file.vertices[v][0] - 0.15).abs() < 1e-3)
    );
    check(&walled(&mid, &f)).unwrap();
    // the preview shows the same cut, as one quad across the pipe
    let quads = split_preview(&g, [0, along], 0.5).unwrap();
    assert_eq!(quads.len(), 1);
    assert!(
        quads[0].iter().all(|p| (p[0] - 0.15).abs() < 1e-3),
        "{quads:?}"
    );
    // one cell
    let thin = run(
        &without_walls(&g),
        &[Edit::SetCount {
            edge: [0, 1],
            cells: 1,
        }],
    )
    .unwrap()
    .0;
    let mut thin = thin;
    thin.meshes = f.meshes.clone();
    assert!(
        split(&thin, &walls, [0, 1], 0.5)
            .unwrap_err()
            .message
            .contains("one cell")
    );
}

/// Invariant: blocks are removed with the editor's gate down to an empty
/// file, their corners kept; the whole-check gate (kofl's tools) still
/// refuses to remove the last block. Breaks if the editor cannot go back
/// to an empty blocking, or kofl's tools start writing files without
/// blocks. No other test removes the last block.
#[test]
fn the_last_block_goes_only_in_the_editor() {
    let f = empty(None);
    let walls = Walls::of(&f);
    let one = block_of_corners(&f, &walls, &cube(0.0).map(new), 2).unwrap();
    let gone = remove_blocks(&one.file, &[0]).unwrap();
    assert!(gone.file.blocks.is_empty() && gone.file.patches.is_empty());
    assert_eq!(gone.file.vertices.len(), 8);
    let e = apply(
        &one.file,
        &Edit::RemoveBlock {
            block: 0,
            patch: None,
            role: None,
        },
    )
    .unwrap_err();
    assert!(e.message.contains("last block"), "{}", e.message);
    assert!(remove_blocks(&one.file, &[]).is_err());
}

/// Invariant: SetFaces moves boundary faces, in any winding, to a patch
/// (made with its role) and onto a surface or off every surface; a patch
/// left without faces goes; a shared face, an unknown face or surface,
/// a face named twice and an empty patch name are refused. Breaks if
/// faces are listed twice, kept in their old patch or surface, or wound
/// differently from their block. No other test moves faces between
/// patches.
#[test]
fn faces_are_set_on_a_patch_and_a_surface() {
    let f = empty(None);
    let walls = Walls::of(&f);
    let one = block_of_corners(&f, &walls, &cube(0.0).map(new), 2).unwrap();
    let d = cube(1.0);
    let two = block_of_corners(
        &one.file,
        &walls,
        &[
            old(1),
            old(2),
            old(5),
            old(6),
            new(d[1]),
            new(d[2]),
            new(d[5]),
            new(d[6]),
        ],
        2,
    )
    .unwrap()
    .file;
    let left = outside_faces(&two, 0)
        .into_iter()
        .find(|q| q.iter().all(|&v| two.vertices[v][0] < 0.5))
        .unwrap();
    let mut turned = left;
    turned.reverse();
    let (g, c) = apply(
        &two,
        &Edit::SetFaces {
            faces: vec![turned],
            patch: "inlet".into(),
            role: Some(PatchRole::Inlet),
            surface: None,
        },
    )
    .unwrap();
    let inlet = g.patches.iter().find(|p| p.name == "inlet").unwrap();
    assert_eq!(inlet.faces, vec![left], "wound as the block has it");
    assert_eq!(inlet.role, Some(PatchRole::Inlet));
    assert!(c.patches.contains(&"inlet".to_string()));
    let open = g.patches.iter().find(|p| p.name == OPEN_PATCH).unwrap();
    assert!(!open.faces.iter().any(|q| face_key(*q) == face_key(left)));
    // every open face to one patch: `open` goes
    let all: Vec<[usize; 4]> = boundary_faces(&g).into_iter().map(|x| x.1).collect();
    let (h, c) = apply(
        &g,
        &Edit::SetFaces {
            faces: all,
            patch: "walls".into(),
            role: Some(PatchRole::Wall),
            surface: None,
        },
    )
    .unwrap();
    assert_eq!(h.patches.len(), 1);
    assert!(c.removed_patches.contains(&OPEN_PATCH.to_string()));
    let refuse = |faces: Vec<[usize; 4]>, patch: &str, surface: Option<&str>| {
        apply(
            &two,
            &Edit::SetFaces {
                faces,
                patch: patch.into(),
                role: None,
                surface: surface.map(Into::into),
            },
        )
        .unwrap_err()
        .message
    };
    assert!(refuse(vec![[1, 2, 6, 5]], "x", None).contains("shared"));
    assert!(refuse(vec![[0, 1, 2, 9]], "x", None).contains("no face"));
    assert!(refuse(vec![left, turned], "x", None).contains("twice"));
    assert!(refuse(vec![left], "", None).contains("name"));
    assert!(refuse(vec![left], "x", Some("nope")).contains("no surface"));
}

/// Invariant: the duct line through a face across a pipe runs along the
/// pipe's axis, ordered by distance, and ends at the pipe's ends; away
/// from any duct it is the straight normal. Breaks if the window's drag
/// of a sweep were read against a wrong line. No other test reads it.
#[test]
fn the_duct_line_follows_the_pipe() {
    let f = pipe();
    let walls = Walls::of(&f);
    let line = duct_line(
        &walls,
        Vec3::new(0.2, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        1.0,
        1.0,
    );
    assert!(line.len() > 10);
    assert!(line.windows(2).all(|w| w[0].0 < w[1].0));
    assert!(
        line.iter()
            .all(|(_, p)| p.y.abs() < 1e-3 && p.z.abs() < 1e-3)
    );
    let (lo, hi) = (line[0], line[line.len() - 1]);
    assert!(lo.1.x < 0.2 * R && hi.1.x > L - 0.2 * R, "{lo:?} {hi:?}");
    let away = duct_line(
        &walls,
        Vec3::new(0.2, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        0.5,
        0.5,
    );
    assert_eq!(away.len(), 3);
    assert!((away[2].1.z - 0.5).abs() < 1e-12);
}

/// Unit cubes at integer places `(i, j, k)` with their cell counts, the
/// corners they share shared, every outside face on the patch `open`.
fn of_cubes(cubes: &[([usize; 3], usize)]) -> TopologyFile {
    let mut vertices: Vec<[f64; 3]> = Vec::new();
    let mut id = BTreeMap::new();
    let mut blocks = Vec::new();
    for &([i, j, k], cells) in cubes {
        let mut corner = |di: usize, dj: usize, dk: usize| {
            let at = (i + di, j + dj, k + dk);
            *id.entry(at).or_insert_with(|| {
                vertices.push([at.0 as f64, at.1 as f64, at.2 as f64]);
                vertices.len() - 1
            })
        };
        let v = [
            corner(0, 0, 0),
            corner(1, 0, 0),
            corner(1, 1, 0),
            corner(0, 1, 0),
            corner(0, 0, 1),
            corner(1, 0, 1),
            corner(1, 1, 1),
            corner(0, 1, 1),
        ];
        blocks.push(json!({"vertices": v, "cells": [cells, cells, cells]}));
    }
    let mut f: TopologyFile = serde_json::from_value(json!({
        "format": TOPOLOGY_FORMAT, "format_version": "1.0",
        "vertices": vertices, "blocks": blocks, "patches": [],
    }))
    .unwrap();
    let faces: Vec<[usize; 4]> = boundary_faces(&f).into_iter().map(|(_, q)| q).collect();
    let (f2, _) = run(
        &f,
        &[Edit::SetFaces {
            faces,
            patch: OPEN_PATCH.into(),
            role: Some(PatchRole::Unspecified),
            surface: None,
        }],
    )
    .unwrap();
    f = f2;
    f
}

/// The corner of `f` at `p`.
fn at(f: &TopologyFile, p: [f64; 3]) -> usize {
    f.vertices
        .iter()
        .position(|q| (0..3).all(|k| (q[k] - p[k]).abs() < 1e-9))
        .unwrap_or_else(|| panic!("no corner at {p:?}"))
}

/// The face of `f` on the four corners at these points, in this order.
fn face_at(f: &TopologyFile, p: [[f64; 3]; 4]) -> [usize; 4] {
    p.map(|q| at(f, q))
}

/// Invariant: two outside faces apart get a bridge on their eight old
/// corners, whatever order the second face is given in: each corner of
/// the second goes over the corner of the first across from it (no
/// twist), the block is right-handed, the chains it joins take the first
/// face's counts, and the whole check passes; the block's six quads face
/// out of it. Breaks if the pairing turns one ring against the other the
/// wrong way (a twisted or folded bridge), counts are not harmonised (the
/// check refuses), or the block is left-handed. No other test bridges.
#[test]
fn two_faces_apart_are_bridged_without_a_twist() {
    let f = of_cubes(&[([0, 0, 0], 4), ([3, 0, 0], 6)]);
    let walls = Walls::of(&f);
    let a = face_at(
        &f,
        [
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [1.0, 0.0, 1.0],
        ],
    );
    // the second face given turned and mirrored
    let b = face_at(
        &f,
        [
            [3.0, 1.0, 1.0],
            [3.0, 1.0, 0.0],
            [3.0, 0.0, 0.0],
            [3.0, 0.0, 1.0],
        ],
    );
    let (built, joint) = connect(&f, &walls, a, b, 5).unwrap();
    assert_eq!(joint, Joint::Bridge);
    assert_eq!(built.blocks, [2]);
    assert!(built.corners.is_empty(), "a bridge adds no corner");
    let g = &built.file;
    assert!(handed(g, 2) > 0.0);
    let v = g.blocks[2].vertices.map(|c| g.vertices[c]);
    // every edge along x runs straight from x = 1 to x = 3
    for (axis, c) in mesh_core::block::block_edges() {
        let mut e = c;
        e[axis] = 1;
        let (p, q) = (
            v[mesh_core::block::corner_slot(c[0], c[1], c[2])],
            v[mesh_core::block::corner_slot(e[0], e[1], e[2])],
        );
        let differ = (0..3).filter(|&k| (p[k] - q[k]).abs() > 1e-12).count();
        assert_eq!(differ, 1, "edge {p:?} to {q:?} is twisted");
    }
    let ck = check(g).unwrap();
    assert_eq!(ck["blocks"], 3);
    // the first face's counts won across the joined chains
    assert!(g.blocks[1].cells.iter().filter(|&&n| n == 4).count() >= 2);
    // the preview's quads face out of the block
    let quads = block_quads(g, 2);
    assert_eq!(quads.len(), 6);
    let middle = mean(&v.map(v3));
    for q in &quads {
        let p = q.map(v3);
        assert!(newell(&p).dot(mean(&p) - middle) > 0.0, "{q:?} faces in");
    }
    // refusals: one face twice, a face two blocks share, a missing corner
    assert!(
        connect(&f, &walls, a, a, 5)
            .unwrap_err()
            .message
            .contains("same face")
    );
    let shared = connect(g, &walls, a, b, 5).unwrap_err();
    assert!(
        shared.message.contains("shared by two blocks"),
        "{}",
        shared.message
    );
    assert!(connect(&f, &walls, [0, 1, 2, 99], b, 5).is_err());
}

/// Invariant: in a plate of eight cubes round a hole, the face of a cube
/// at the hole has a closed gap behind it (its twelve edges are block
/// edges): gap_behind names its four far corners across from the face's,
/// fill_gap fills it with one block whose four sides become shared, and
/// connecting the two faces across the hole is reported as the gap; a
/// face on the plate's rim has no gap behind it, and a filled gap is no
/// gap any more. Breaks if the far ring is searched on the wrong side,
/// not paired with the face, or found where an edge is missing (the
/// Connect tool would offer a block where none fits). No other test
/// fills a gap.
#[test]
fn a_closed_gap_is_filled_from_one_face() {
    let cubes: Vec<([usize; 3], usize)> = (0..3)
        .flat_map(|i| (0..3).map(move |j| ([i, j, 0], 3)))
        .filter(|(c, _)| *c != [1, 1, 0])
        .collect();
    let f = of_cubes(&cubes);
    let walls = Walls::of(&f);
    check(&f).unwrap();
    let face = face_at(
        &f,
        [
            [1.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [1.0, 2.0, 1.0],
            [1.0, 1.0, 1.0],
        ],
    );
    let far = face_at(
        &f,
        [
            [2.0, 1.0, 0.0],
            [2.0, 2.0, 0.0],
            [2.0, 2.0, 1.0],
            [2.0, 1.0, 1.0],
        ],
    );
    assert_eq!(gap_behind(&f, face), Some(far));
    let open_before = f.patches[0].faces.len();
    let built = fill_gap(&f, &walls, face, 7).unwrap();
    assert_eq!(built.blocks, [8]);
    assert!(built.corners.is_empty());
    let g = &built.file;
    assert!(handed(g, 8) > 0.0);
    assert_eq!(g.blocks[8].cells, [3, 3, 3], "counts from the neighbours");
    check(g).unwrap();
    let open = g.patches.iter().find(|p| p.name == OPEN_PATCH).unwrap();
    assert_eq!(open.faces.len(), open_before - 4 + 2, "four sides shared");
    assert_eq!(gap_behind(g, far), None, "filled");
    // the two faces across the hole make the same block, named a gap
    let across = face_at(
        &f,
        [
            [2.0, 1.0, 0.0],
            [2.0, 1.0, 1.0],
            [2.0, 2.0, 1.0],
            [2.0, 2.0, 0.0],
        ],
    );
    let (bridged, joint) = connect(&f, &walls, face, across, 7).unwrap();
    assert_eq!(joint, Joint::Gap);
    assert_eq!(bridged.file.blocks[8].vertices, g.blocks[8].vertices);
    // no gap behind a face on the rim
    let rim = face_at(
        &f,
        [
            [0.0, 1.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 2.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
    );
    assert_eq!(gap_behind(&f, rim), None);
    let none = fill_gap(&f, &walls, rim, 3).unwrap_err();
    assert!(none.message.contains("no closed gap"), "{}", none.message);
}

/// Invariant: two faces that share an edge and look into one corner get
/// a block there; its far corners complete the parallelograms and settle
/// on a corner of the blocking within reach (no new corner then), else
/// on a sharp line of the wall, tied to it. Faces that share one corner,
/// or share an edge but lie in one plane, are refused. Breaks if the far
/// corners are put on the wrong side of the shared edge, do not settle
/// (a corner a hair off a block corner, a corner off the duct's crease),
/// or the facing test lets a flat block through. No other test fills a
/// corner.
#[test]
fn a_corner_is_filled_and_its_far_corners_settle() {
    // two cubes on a diagonal, a third beside the corner between them
    let f = of_cubes(&[([0, 0, 0], 4), ([1, 1, 0], 4), ([2, 0, 0], 4)]);
    let walls = Walls::of(&f);
    let a = face_at(
        &f,
        [
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [1.0, 0.0, 1.0],
        ],
    );
    let b = face_at(
        &f,
        [
            [1.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
        ],
    );
    let (built, joint) = connect(&f, &walls, a, b, 4).unwrap();
    assert_eq!(joint, Joint::Corner);
    assert!(built.corners.is_empty(), "both far corners were there");
    let g = &built.file;
    assert!(handed(g, 3) > 0.0);
    let mut x: Vec<usize> = g.blocks[3].vertices.to_vec();
    x.sort_unstable();
    let mut want = vec![
        at(&f, [1.0, 0.0, 0.0]),
        at(&f, [2.0, 0.0, 0.0]),
        at(&f, [2.0, 1.0, 0.0]),
        at(&f, [1.0, 1.0, 0.0]),
        at(&f, [1.0, 0.0, 1.0]),
        at(&f, [2.0, 0.0, 1.0]),
        at(&f, [2.0, 1.0, 1.0]),
        at(&f, [1.0, 1.0, 1.0]),
    ];
    want.sort_unstable();
    assert_eq!(x, want);
    check(g).unwrap();
    // refusals: one corner shared (two top faces), an edge in one plane
    let top = |i: f64, j: f64| {
        face_at(
            &f,
            [
                [i, j, 1.0],
                [i + 1.0, j, 1.0],
                [i + 1.0, j + 1.0, 1.0],
                [i, j + 1.0, 1.0],
            ],
        )
    };
    let one = connect(&f, &walls, top(0.0, 0.0), top(1.0, 1.0), 4).unwrap_err();
    assert!(
        one.message.contains("one corner or three"),
        "{}",
        one.message
    );
    let flat = face_at(
        &f,
        [
            [1.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [1.0, 2.0, 1.0],
            [1.0, 1.0, 1.0],
        ],
    );
    let plane = connect(&f, &walls, a, flat, 4).unwrap_err();
    assert!(plane.message.contains("one corner"), "{}", plane.message);

    // in a square duct: two blocks on a diagonal of its section; the
    // corner between them reaches the duct's crease
    let d = duct();
    let walls = Walls::of(&d);
    // as the editor does: the wall's surface stays in the file while no
    // face is on it yet (an edit drops a surface left without faces)
    let walled = |b: &Built| {
        let mut g = walled(b, &d);
        if g.surfaces.is_empty() {
            g.surfaces = d.surfaces.clone();
        }
        g
    };
    let low = [
        [0.1, -R, -R],
        [0.2, -R, -R],
        [0.2, 0.0, -R],
        [0.1, 0.0, -R],
        [0.1, -R, 0.0],
        [0.2, -R, 0.0],
        [0.2, 0.0, 0.0],
        [0.1, 0.0, 0.0],
    ];
    let one = block_of_corners(&d, &walls, &low.map(new), 3).unwrap();
    let g = walled(&one);
    let s0 = at(&g, [0.1, 0.0, 0.0]);
    let s1 = at(&g, [0.2, 0.0, 0.0]);
    let up = [
        old(s0),
        old(s1),
        new([0.2, R, 0.0]),
        new([0.1, R, 0.0]),
        new([0.1, 0.0, R]),
        new([0.2, 0.0, R]),
        new([0.2, R, R]),
        new([0.1, R, R]),
    ];
    let two = block_of_corners(&g, &walls, &up, 3).unwrap();
    let g = walled(&two);
    let a = face_at(
        &g,
        [
            [0.1, -R, 0.0],
            [0.2, -R, 0.0],
            [0.2, 0.0, 0.0],
            [0.1, 0.0, 0.0],
        ],
    );
    let b = face_at(
        &g,
        [
            [0.1, 0.0, 0.0],
            [0.2, 0.0, 0.0],
            [0.2, 0.0, R],
            [0.1, 0.0, R],
        ],
    );
    let (built, joint) = connect(&g, &walls, a, b, 3).unwrap();
    assert_eq!(joint, Joint::Corner);
    assert_eq!(built.corners.len(), 2);
    for &c in &built.corners {
        let p = built.file.vertices[c];
        assert!((p[1] + R).abs() < 1e-6 && (p[2] - R).abs() < 1e-6, "{p:?}");
        assert!(
            matches!(built.file.ties.get(&c), Some(Tie::Line { .. })),
            "settled on the crease: {:?}",
            built.file.ties.get(&c)
        );
    }
    assert!(handed(&built.file, 2) > 0.0);
    check(&walled(&built)).unwrap();
}

/// Invariant: a face welded onto another is one WeldVertices edit of its
/// four corners onto the corners across (with the least twist, whatever
/// order the faces are given in): the two blocks share the face, the
/// face welded onto keeps its place and its counts win, both blocks stay
/// right-handed and the whole check passes. A face onto itself, two faces
/// of one block and a face already shared are refused. Breaks if the
/// weld is split into single welds (corners renumbered in between), the
/// pairing folds the moved block, or counts are left to disagree. No
/// other test welds faces.
#[test]
fn a_face_is_welded_onto_another_in_one_edit() {
    let f = of_cubes(&[([0, 0, 0], 4), ([2, 0, 0], 6)]);
    let from = face_at(
        &f,
        [
            [2.0, 0.0, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 1.0, 1.0],
        ],
    );
    let onto = face_at(
        &f,
        [
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ],
    );
    let built = weld_faces(&f, from, onto).unwrap();
    assert!(
        matches!(&built.edits[0], Edit::WeldVertices { pairs } if pairs.len() == 4),
        "{:?}",
        built.edits
    );
    assert_eq!(
        built.edits.len(),
        3,
        "the weld and a count for each direction of the face"
    );
    let g = &built.file;
    assert_eq!(g.vertices.len(), 12);
    assert!(handed(g, 0) > 0.0 && handed(g, 1) > 0.0);
    // block 1 now starts at x = 1, on block 0's corners
    let x: Vec<f64> = g.blocks[1]
        .vertices
        .iter()
        .map(|&v| g.vertices[v][0])
        .collect();
    assert_eq!(x.iter().filter(|&&p| p == 1.0).count(), 4, "{x:?}");
    assert_eq!(x.iter().filter(|&&p| p == 3.0).count(), 4, "{x:?}");
    let ck = check(g).unwrap();
    assert_eq!(ck["blocks"], 2);
    assert_eq!(g.blocks[1].cells.iter().filter(|&&n| n == 4).count(), 2);
    // refusals
    let same = weld_faces(&f, onto, onto).unwrap_err();
    assert!(same.message.contains("itself"), "{}", same.message);
    let own = face_at(
        &f,
        [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 1.0],
        ],
    );
    let flat = weld_faces(&f, own, onto).unwrap_err();
    assert!(flat.message.contains("flatten"), "{}", flat.message);
    let welded = weld_faces(g, [1, 2, 6, 5], [1, 2, 6, 5]).unwrap_err();
    assert!(welded.message.contains("shared") || welded.message.contains("itself"));
    let again = weld_faces(g, onto, own).unwrap_err();
    assert!(
        again.message.contains("shared by two blocks"),
        "{}",
        again.message
    );
}
