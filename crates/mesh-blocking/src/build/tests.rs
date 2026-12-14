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
