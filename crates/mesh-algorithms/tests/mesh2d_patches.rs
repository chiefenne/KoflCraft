//! The patches of the cross field of a 2D part: its lines and walls as
//! one graph whose faces have four corners, the first half of a second
//! way to lay the blocks (requirements section 4h, PL-19;
//! research/mesher-2d.md, step 2 part 3e).

use mesh_algorithms::block::cross_field::{Field, Hole, Options};
use mesh_algorithms::mesh2d::patches::{self, Kind, On, Patches};
use mesh_algorithms::mesh2d::{P2, block_quads, field};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::cases;

fn area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum::<f64>()
}

/// The area of the patches over the area of the section, and whether
/// every half-edge that has the section on its left lies on exactly one
/// patch and no other half-edge on any (a line has a patch on either
/// side, a wall on the side of the section only).
fn tiling(found: &Patches, field: &Field) -> (f64, bool) {
    let o = field.outline();
    let section: f64 = (0..=field.holes()).map(|k| area(o.lap(k))).sum();
    let mut used = vec![0usize; 2 * found.edges.len()];
    let mut covered = 0.0;
    for patch in &found.patches {
        let mut ring: Vec<P2> = Vec::new();
        for &h in patch.sides.iter().flatten() {
            used[h] += 1;
            let path = found.path(h);
            ring.extend(&path[..path.len() - 1]);
        }
        covered += area(&ring);
    }
    let once = (0..used.len()).all(|h| {
        let inside = h % 2 == 0 || matches!(found.edges[h / 2].on, On::Line(_));
        used[h] == usize::from(inside)
    });
    (covered / section, once)
}

/// Whether a patch has these four points for its corners.
fn has_patch(found: &Patches, corners: [P2; 4]) -> bool {
    found.patches.iter().any(|patch| {
        let at = found.corners(patch).map(|n| found.nodes[n].at);
        corners
            .iter()
            .all(|c| at.iter().any(|p| (p[0] - c[0]).hypot(p[1] - c[1]) < 1e-6))
    })
}

/// A section of two channels 1 high, joined over a height of `overlap`,
/// whose two inner corners almost face each other: the upper one lies
/// `offset` to the right of the lower one.
fn two_corners(offset: f64, overlap: f64) -> Field {
    let outline = [
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 1.0],
        [6.0, 1.0],
        [6.0, 2.0 + overlap],
        [3.0 + offset, 2.0 + overlap],
        [3.0 + offset, 1.0 + overlap],
        [0.0, 1.0 + overlap],
    ];
    Field::new(&outline, &[0, 1, 2, 3, 4, 5, 6, 7], &Options::default()).expect("the field")
}

/// Keeps: a line stops where it meets a line that was there first, all
/// lines growing at the same speed, and the line that was there first
/// runs on (rule 2, the motorcycle graph). On a staircase of two steps
/// the line that runs west from the lower step has come 2 when it meets
/// the line that runs south from the upper step, which has come 1: it
/// stops there. The section has five patches where lines that all run
/// to the wall give six, the node where the line stopped lies on a side
/// of the patch beyond the line that ran on (the square of 2 by 2 in
/// the lower left corner) and is a corner of the two patches beside the
/// line that stopped.
/// Breaks when: lines run on through each other (six patches, no node
/// on a side) or the switch for the classical layout does nothing (five
/// patches with it), the line that was there first stops in place of the
/// later one (the patch in the lower left corner is 4 long and 1 high),
/// a node on a side counts as a corner of the patch it lies on the side
/// of (a face of five corners), or the faces are walked the wrong way
/// round at a node.
/// With `Options::stop` off, the classical layout of the benchmark,
/// both lines run on: six patches and a crossing.
/// No other test sees it: on the test outlines lines stop too, but
/// there the test only counts the nodes; which of two lines stops is
/// fixed by hand only here.
#[test]
fn a_line_stops_where_it_meets_one_that_was_there_first() {
    let stairs = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 1.0],
        [4.0, 1.0],
        [4.0, 2.0],
        [2.0, 2.0],
        [2.0, 3.0],
        [0.0, 3.0],
    ];
    let field =
        Field::new(&stairs, &[0, 1, 2, 3, 4, 5, 6, 7], &Options::default()).expect("the field");
    let found = Patches::of(&field, &|_| 0.5, &patches::Options::default()).expect("patches");
    assert_eq!((found.traced, found.lines), (4, 4), "two lines a step");
    assert_eq!((found.joined, found.stopped), (0, 1));
    assert!(
        found.complete(),
        "faces that are no patches: {:?}",
        found.odd
    );
    assert_eq!(found.patches.len(), 5);
    let tees: Vec<P2> = found
        .nodes
        .iter()
        .filter(|n| n.kind == Kind::Tee)
        .map(|n| n.at)
        .collect();
    assert_eq!(tees.len(), 1);
    assert!(
        (tees[0][0] - 2.0).hypot(tees[0][1] - 1.0) < 1e-6,
        "the line stopped at {:?}",
        tees[0]
    );
    for corners in [
        [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]],
        [[2.0, 0.0], [4.0, 0.0], [4.0, 1.0], [2.0, 1.0]],
        [[2.0, 1.0], [4.0, 1.0], [4.0, 2.0], [2.0, 2.0]],
        [[4.0, 0.0], [6.0, 0.0], [6.0, 1.0], [4.0, 1.0]],
        [[0.0, 2.0], [2.0, 2.0], [2.0, 3.0], [0.0, 3.0]],
    ] {
        assert!(
            has_patch(&found, corners),
            "no patch with the corners {corners:?}"
        );
    }
    // the node lies on a side of the square only
    let with_node: Vec<[f64; 4]> = found
        .patches
        .iter()
        .filter(|p| p.sides.iter().any(|s| s.len() > 1))
        .map(|p| found.sides(p))
        .collect();
    assert_eq!(with_node.len(), 1, "{with_node:?}");
    assert!(with_node[0].iter().all(|l| (l - 2.0).abs() < 1e-6));
    let (share, once) = tiling(&found, &field);
    assert!((share - 1.0).abs() < 1e-9 && once, "{share} {once}");

    // the classical layout the rule is measured against: every line
    // runs on to the wall
    let through = patches::Options {
        stop: false,
        ..patches::Options::default()
    };
    let all = Patches::of(&field, &|_| 0.5, &through).expect("patches");
    assert_eq!((all.stopped, all.tees(), all.patches.len()), (0, 0, 6));
    assert!(all.complete());
    let crossings = all
        .nodes
        .iter()
        .filter(|n| n.kind == Kind::Crossing)
        .count();
    assert_eq!(crossings, 1, "the two lines cross and both run on");
    let (share, once) = tiling(&all, &field);
    assert!((share - 1.0).abs() < 1e-9 && once, "{share} {once}");
}

/// Keeps: a line that passes a corner closer than half a cell ends
/// there and stands for the line that leaves that corner the other way
/// (rule 1); the block between the two lines would have no room for a
/// cell. Two inner corners 0.3 apart sideways: with cells of 1 the two
/// lines between them are one line from corner to corner, 4 patches and
/// none thinner than half a cell; with cells of 0.2 a block of 0.3 has
/// room, both lines run on and the section has 5 patches, one 0.3 wide.
/// The line is bent to its new end, so it may not be bent much: where
/// the corners are 0.6 apart along the lines in place of 1 (a third of
/// that is less than 0.3), both lines stay even with cells of 1.
/// Breaks when: lines are never ended at a place they pass or the reach
/// does not follow the cell size (5 patches with cells of 1), the reach
/// is not capped by the cell size (4 patches with cells of 0.2), the
/// line that is stood for is kept (a face of no width), the line is not
/// bent to the corner (its last piece leaves the corner sideways and
/// the patches do not cover the section), or the limit of the bend is
/// dropped (4 patches with a line that turns by 27°).
/// No other test sees it: on the test outlines ten lines end at places
/// they pass, but there only the count is held; when a line may end at
/// a place is fixed by hand only here.
#[test]
fn a_line_that_passes_a_corner_within_half_a_cell_ends_there() {
    let o = patches::Options::default();
    assert_eq!((o.reach, o.bend, o.stop), (0.5, 1.0 / 3.0, true));

    let field = two_corners(0.3, 1.0);
    let coarse = Patches::of(&field, &|_| 1.0, &o).expect("patches");
    assert_eq!((coarse.traced, coarse.lines, coarse.joined), (4, 3, 1));
    assert!(coarse.complete(), "{:?}", coarse.odd);
    assert_eq!(coarse.patches.len(), 4);
    assert!(
        has_patch(&coarse, [[0.0, 1.0], [3.0, 1.0], [3.3, 2.0], [0.0, 2.0]]),
        "the line does not run from corner to corner"
    );
    assert!(coarse.patches.iter().all(|p| coarse.width(p) > 0.99));
    let (share, once) = tiling(&coarse, &field);
    assert!((share - 1.0).abs() < 1e-9 && once, "{share} {once}");
    // the line is bent as a whole: no point of it is further from the
    // straight line between the corners than a tenth of the offset
    let line = coarse
        .edges
        .iter()
        .find(|e| {
            let ends = e.nodes.map(|n| coarse.nodes[n].at);
            matches!(e.on, On::Line(_))
                && ends.iter().any(|p| (p[0] - 3.0).hypot(p[1] - 1.0) < 1e-6)
                && ends.iter().any(|p| (p[0] - 3.3).hypot(p[1] - 2.0) < 1e-6)
        })
        .expect("the line between the two corners");
    for p in &line.points {
        let off = (p[0] - (3.0 + 0.3 * (p[1] - 1.0))).abs();
        assert!(off < 0.03, "the line has a kink: {p:?} is {off} off");
    }

    let fine = Patches::of(&field, &|_| 0.2, &o).expect("patches");
    assert_eq!((fine.lines, fine.joined), (4, 0));
    assert_eq!(fine.patches.len(), 5);
    let thin = fine.patches.iter().filter(|p| fine.width(p) < 0.31).count();
    assert_eq!(thin, 1, "one block of 0.3 between the two lines");

    let close = two_corners(0.3, 0.6);
    let kept = Patches::of(&close, &|_| 1.0, &o).expect("patches");
    assert_eq!(
        (kept.lines, kept.joined),
        (4, 0),
        "a bend of 0.3 on a way of 0.6"
    );
    assert_eq!(kept.patches.len(), 5);

    // no bend allowed: the rule is off, as in the classical layout
    let off = patches::Options { bend: 0.0, ..o };
    let all = Patches::of(&field, &|_| 1.0, &off).expect("patches");
    assert_eq!((all.lines, all.joined, all.patches.len()), (4, 0, 5));
}

/// What the lines of the field of a test outline come to, at 400 wall
/// points: the patches, the nodes on their sides, the lines that ended
/// at a place they passed, and the patches with a side on each body.
const LAYOUTS: [(&str, usize, usize, usize, &[usize]); 5] = [
    ("channel", 40, 12, 2, &[5, 6, 6, 6, 5]),
    ("cylinder in a duct", 8, 0, 0, &[4]),
    ("backward step", 3, 0, 0, &[]),
    ("airfoil", 8, 0, 0, &[4]),
    ("plate with holes", 56, 16, 8, &[5, 6, 6, 6, 8, 7, 5, 7, 6]),
];

/// The outline whose lines are no layout yet: the field's even mesh is
/// coarser than the gaps between the elements of the wing.
const NOT_YET: [&str; 1] = ["three-element wing"];

/// Keeps: the lines of the field of a part and its walls are one graph
/// whose faces are patches of four corners that cover the section once:
/// their areas add up to the area inside the loops, every piece of a
/// line has a patch on either side and every piece of a wall one on the
/// side of the flow. The counts are the ones measured (the cylinder in
/// the duct is the blocking drawn by hand: four patches on the ring,
/// four in the corners, no node on a side), every node where a line
/// stopped lies on the side of one patch, and no corner of a patch is
/// sharper than 45° or wider than 165°.
/// Breaks when: the lines are traced with the field's own catching (a
/// line that leaves a corner into the wall ends at its own corner, and
/// the channel has six faces that are no patches), a line that stands
/// for two is cut by a later one or its partner is a line that only
/// starts beside it (two such faces on the channel), crossings of two
/// lines are mixed up (one on the plate), a face outside the section or
/// inside a body is taken for a patch (more area than the section has),
/// or the cell size is not handed on from the mesh (other lines end at
/// places they pass).
/// No other test sees it: the two tests of the rules have sections of
/// straight walls laid by hand, with one loop and no point in the flow;
/// bodies, rounded walls put as corners, a point where three blocks
/// meet and the sizes of a real mesh come together only here.
#[test]
fn the_lines_of_a_part_close_into_patches_that_cover_it_once() {
    let o = Options {
        wall_points: 400,
        ..Options::default()
    };
    let mut seen = 0;
    for (name, outline, mesh_options) in cases() {
        let (inside, size) =
            block_quads::inside_with_size(&outline, &mesh_options).expect("the inside");
        let field = field::of(&inside, &o).expect("the field");
        let found = Patches::of(&field, &|p| size.at(p), &patches::Options::default())
            .expect("the patches");
        if NOT_YET.contains(&name) {
            assert!(
                !found.complete(),
                "{name} closes into patches now: move it to the list of layouts"
            );
            continue;
        }
        let &(_, patches, on_sides, joined, at_bodies) = LAYOUTS
            .iter()
            .find(|l| l.0 == name)
            .unwrap_or_else(|| panic!("{name} is in neither list"));
        seen += 1;
        assert!(
            found.complete(),
            "{name}: faces that are no patches: {:?}",
            found.odd
        );
        assert_eq!(found.patches.len(), patches, "{name}: patches");
        assert_eq!(found.tees(), on_sides, "{name}: nodes on sides");
        assert_eq!(found.stopped, on_sides, "{name}: lines that stopped");
        assert_eq!(found.joined, joined, "{name}: lines ended at a place");
        assert_eq!(found.lines, found.traced - joined, "{name}: lines kept");
        let inner: usize = found
            .patches
            .iter()
            .flat_map(|p| &p.sides)
            .map(|side| side.len() - 1)
            .sum();
        assert_eq!(
            inner, on_sides,
            "{name}: each node on the side of one patch"
        );
        let bodies: Vec<usize> = (1..=field.holes())
            .map(|k| {
                found
                    .patches
                    .iter()
                    .filter(|p| {
                        p.sides
                            .iter()
                            .flatten()
                            .any(|&h| found.edges[h / 2].on == On::Wall(k))
                    })
                    .count()
            })
            .collect();
        assert_eq!(bodies, at_bodies, "{name}: patches on each body");
        let (share, once) = tiling(&found, &field);
        assert!(
            (share - 1.0).abs() < 1e-9,
            "{name}: the patches cover {share} of the section"
        );
        assert!(
            once,
            "{name}: a piece of a line or a wall without its patch"
        );
        let clear = 2.0 * field.mesh_size();
        for patch in &found.patches {
            for angle in found.angles(patch, clear) {
                let angle = angle.to_degrees();
                assert!(
                    (45.0..165.0).contains(&angle),
                    "{name}: a corner of {angle:.0}°"
                );
            }
        }
    }
    assert_eq!(seen, LAYOUTS.len());
}

/// Keeps: a section whose field has no line is refused in words. A ring
/// between two circles has no corner and its field no singular point (4
/// less 4 for the body), so there is nothing to lay patches from: one
/// block would go all the way round.
/// Breaks when: `Patches::of` returns an empty layout for it, which
/// `complete` or a later step would have to tell from a real one, or
/// goes on and says that no line reaches the outline, as if lines that
/// miss it were the fault.
/// No other test sees it: every other section here has corners.
#[test]
fn a_ring_without_a_line_is_refused_in_words() {
    let circle = |r: f64, n: usize, turn: f64| -> Vec<P2> {
        (0..n)
            .map(|i| {
                let a = turn * std::f64::consts::TAU * i as f64 / n as f64;
                [r * a.cos(), r * a.sin()]
            })
            .collect()
    };
    let (outer, inner) = (circle(2.0, 96, 1.0), circle(1.0, 48, -1.0));
    let body = Hole {
        points: &inner,
        corners: &[],
        rounded: &[],
    };
    let field = Field::with_holes(&outer, &[], &[], &[body], &Options::default())
        .expect("the field of a ring");
    assert!(field.singular.is_empty());
    let refused = Patches::of(&field, &|_| 0.5, &patches::Options::default())
        .expect_err("a ring has no patches");
    assert!(refused.contains("has no line"), "{refused}");
}
