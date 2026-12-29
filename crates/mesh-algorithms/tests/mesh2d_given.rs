//! Blocks given back to the mesher (requirements section 4h, PL-23), on
//! made-up outlines.

use mesh_algorithms::mesh2d::given::{self, Given};
use mesh_algorithms::mesh2d::proposal::Proposal;
use mesh_algorithms::mesh2d::quads::Report;
use mesh_algorithms::mesh2d::{Mesh2, Options, Outline, block_quads, quality};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::cases;

fn given_of(outline: &Outline, options: &Options, m: &Mesh2, report: &Report) -> Given {
    let (_, size) = block_quads::inside_with_size(outline, options).expect("inside");
    Given::of(m, report, &Proposal::of(m, report), &|p| size.at(p))
}

fn least(m: &Mesh2) -> f64 {
    quality::measure(m).quad.least
}

/// One of the outlines meshed in blocks, along its centre lines or between
/// the lines of its cross field.
fn made(name: &str, field: bool) -> (Outline, Options, Mesh2, Report) {
    let (_, outline, options) = cases()
        .into_iter()
        .find(|c| c.0 == name)
        .unwrap_or_else(|| panic!("no outline {name}"));
    let (m, report) = if field {
        block_quads::mesh_from_patches(&outline, &options)
    } else {
        block_quads::mesh_from_blocks(&outline, &options)
    }
    .unwrap_or_else(|e| panic!("{name}: {e}"));
    (outline, options, m, report)
}

/// Mesh with given blocks, every one of them kept, and the blocks of the
/// mesh.
fn again(outline: &Outline, options: &Options, g: &Given) -> (Mesh2, Given) {
    let (m, report) = block_quads::mesh_from_given(outline, options, g).expect("a mesh");
    quality::check(&m).expect("a covering");
    let blocks = report.blocks.as_ref().expect("blocks");
    assert!(blocks.given);
    let numbers: Vec<usize> = blocks.laid.iter().map(|b| b.stretch).collect();
    assert_eq!(numbers, (0..g.blocks.len()).collect::<Vec<_>>());
    let back = given_of(outline, options, &m, &report);
    (m, back)
}

/// Keep: blocks given back with the same sizes give the mesh they were
/// read from (PL-23): the same cells in every block and in the mesh, and
/// a worst cell as good. The cylinder has bodies, the step T corners and a
/// fan, the airfoil a block whose side lies over the fan of its trailing
/// edge (cells that are none of the wall layers), the wing places with
/// free quads between its blocks.
/// Breaks when: the blocks are read from the smoothed mesh and not from
/// where they were laid (the step's worst cell between the lines of the
/// field falls from 0.56 to 0.47), the corners over a fan are not on the
/// wall (refused), or a corner of the wall pulls a block corner that has
/// another node there already.
#[test]
fn blocks_given_back_give_the_same_mesh() {
    for (name, field) in [
        ("cylinder in a duct", false),
        ("cylinder in a duct", true),
        ("backward step", false),
        ("backward step", true),
        ("airfoil", true),
        ("three-element wing", false),
    ] {
        let (outline, options, m, report) = made(name, field);
        let g = given_of(&outline, &options, &m, &report);
        let (n, back) = again(&outline, &options, &g);
        assert_eq!(m.cells.len(), n.cells.len(), "{name}, field {field}");
        for b in 0..g.blocks.len() {
            assert_eq!(g.cells(b), back.cells(b), "{name}, block {b}");
        }
        assert!(
            (least(&m) - least(&n)).abs() < 0.01,
            "{name}, field {field}: {} and {}",
            least(&m),
            least(&n)
        );
    }
}

/// Keep: the cells set for a block hold and run through its row, and on
/// every block the two sides that face each other still fit, also where a
/// block ends on the side of another (the step along its centre lines);
/// blocks of other rows keep theirs.
/// Breaks when: a number set by hand weighs no more than the others, the
/// balance of a side with two edges is dropped (the grid is refused), or
/// the counts are found anew from the sizes for all blocks.
#[test]
fn cells_set_by_hand_hold_and_run_through_the_row() {
    let (outline, options, m, report) = made("backward step", false);
    let g = given_of(&outline, &options, &m, &report);
    assert!(
        g.blocks.iter().any(|b| b.sides.iter().any(|s| s.len() > 1)),
        "the case has a T corner"
    );
    for (b, d) in [(0, 0), (0, 1), (5, 0), (11, 1)] {
        let mut changed = g.clone();
        let cells = g.cells(b)[d] + 4;
        changed.blocks[b].by_hand[d] = Some(cells);
        let (_, back) = again(&outline, &options, &changed);
        assert_eq!(back.cells(b)[d], cells);
        let others = (0..g.blocks.len())
            .filter(|&k| g.cells(k) != back.cells(k))
            .count();
        assert!(others < g.blocks.len(), "block {b}: {others} changed");
    }
}

/// Keep: of two numbers for one row the one asked for now holds and the
/// one from before is let go and named, while one of another row stays;
/// a number that cannot hold by itself is refused.
/// Breaks when: the numbers from before are not taken back first (their
/// block is written later and wins), or are all forgotten.
#[test]
fn the_later_of_two_numbers_for_one_row_holds() {
    let (outline, options, m, report) = made("cylinder in a duct", true);
    let g = given_of(&outline, &options, &m, &report);
    let (inside, size) = block_quads::inside_with_size(&outline, &options).unwrap();
    let cell = |p| size.at(p);
    // a side of block 0 that is a side of another block too: its cells
    // are those of direction `d` of the one and `e` of the other
    let (d, b, e) = (0..4)
        .flat_map(|k| (1..g.blocks.len()).flat_map(move |b| (0..4).map(move |s| (k, b, s))))
        .find(|&(k, b, s)| {
            let (ours, theirs) = (&g.blocks[0].sides[k], &g.blocks[b].sides[s]);
            ours.len() == 1 && theirs.len() == 1 && ours[0].0 == theirs[0].0
        })
        .map(|(k, b, s)| (k % 2, b, s % 2))
        .expect("a neighbour");
    let has = g.cells(0);
    let mut changed = g.clone();
    changed.blocks[0].by_hand[1 - d] = Some(has[1 - d] + 2);
    changed.blocks[b].by_hand[e] = Some(has[d] + 8);
    changed.blocks[0].by_hand[d] = Some(has[d] + 4);
    let gone = given::settle(&mut changed, &[(0, d)], &inside, &cell).unwrap();
    assert_eq!(gone, vec![(b, e)]);
    assert_eq!(changed.blocks[0].by_hand[1 - d], Some(has[1 - d] + 2));
    assert_eq!(changed.blocks[b].by_hand[e], None);
    let (_, back) = again(&outline, &options, &changed);
    assert_eq!(back.cells(0)[d], has[d] + 4);
    assert_eq!(back.cells(0)[1 - d], has[1 - d] + 2);
}

/// Keep: with smaller cells the blocks stay and get more cells, and a
/// number set by hand stays.
/// Breaks when: the counts of the file are taken as they are, or the
/// numbers set by hand follow the sizes too.
#[test]
fn other_sizes_change_the_cells_and_not_the_blocks() {
    let (outline, options, m, report) = made("cylinder in a duct", false);
    let mut g = given_of(&outline, &options, &m, &report);
    let kept = g.cells(0)[0] + 2;
    g.blocks[0].by_hand[0] = Some(kept);
    let mut finer = options.clone();
    finer.size.max *= 0.6;
    finer.size.min *= 0.6;
    let (n, back) = again(&outline, &finer, &g);
    assert!(n.cells.len() > m.cells.len() * 3 / 2, "{}", n.cells.len());
    assert_eq!(back.cells(0)[0], kept);
}

/// Keep: blocks that do not fit together are refused before anything is
/// laid (a file can be edited by any hand): a corner or an edge that is
/// not there, sides that do not close, an odd number of cells, nodes that
/// are no grid.
/// Breaks when: one of the checks goes; the first two then index out of
/// range.
#[test]
fn blocks_that_do_not_fit_together_are_refused() {
    let (outline, options, m, report) = made("cylinder in a duct", true);
    let g = given_of(&outline, &options, &m, &report);
    assert_eq!(g.check(), Ok(()));
    let broken = |change: &dyn Fn(&mut Given), says: &str| {
        let mut g = g.clone();
        change(&mut g);
        let why = g.check().unwrap_err();
        assert!(why.contains(says), "{why}");
        assert!(block_quads::mesh_from_given(&outline, &options, &g).is_err());
    };
    broken(&|g| g.edges[0].corners[1] = 999, "names a corner");
    broken(&|g| g.blocks[0].sides[1][0].0 = 999, "names an edge");
    broken(&|g| g.blocks[0].sides.swap(0, 1), "do not close");
    broken(&|g| g.blocks[1].by_hand[0] = Some(7), "even");
    broken(
        &|g| {
            g.blocks[0].rows[0].pop();
        },
        "no grid",
    );
    broken(&|g| g.corners[0].at[0] = f64::NAN, "no place");
    broken(&|g| g.edges[0].asked = 0.0, "a number that is none");
}

/// Keep: an inner corner moved by hand lies in the finished mesh exactly
/// where it was put, is marked so that the next edit keeps it, and all
/// blocks keep their cells; blocks laid again from that mesh hold it too.
/// Breaks when: the smoothing takes it along (it ends somewhere else), or
/// the mark is lost on the way to the file.
#[test]
fn an_inner_corner_stays_where_it_is_put() {
    for (name, field) in [("cylinder in a duct", false), ("backward step", false)] {
        let (outline, options, m, report) = made(name, field);
        let g = given_of(&outline, &options, &m, &report);
        let (inside, size) = block_quads::inside_with_size(&outline, &options).unwrap();
        let c = g.corners.iter().position(|c| !c.on_wall).expect("inner");
        let seen = g.corners[c].seen;
        let step = 0.8 * size.at(seen);
        let to = [seen[0] + step, seen[1] - 0.5 * step];
        let mut moved = g.clone();
        let cell = |p| size.at(p);
        let got = given::move_corners(&mut moved, &[(c, to)], &inside, &cell).unwrap();
        assert_eq!(got, [to]);
        let (_, back) = again(&outline, &options, &moved);
        assert_eq!((back.corners[c].seen, back.corners[c].held), (to, true));
        assert_eq!(back.corners.iter().filter(|c| c.held).count(), 1);
        for b in 0..g.blocks.len() {
            assert_eq!(g.cells(b), back.cells(b), "{name}, block {b}");
        }
        let (_, twice) = again(&outline, &options, &back);
        assert_eq!((twice.corners[c].seen, twice.corners[c].held), (to, true));
    }
}

/// Keep: a corner on a wall slides along the wall and is held by nothing
/// else; past the next corner, out of a corner of the wall, or an inner
/// one into a body is refused, and so is a number that is not there.
/// Breaks when: the place asked for is taken as it is and not the nearest
/// one of the wall, or one of the checks goes.
#[test]
fn a_corner_on_a_wall_slides_along_it() {
    let (outline, options, m, report) = made("cylinder in a duct", false);
    let g = given_of(&outline, &options, &m, &report);
    let (inside, size) = block_quads::inside_with_size(&outline, &options).unwrap();
    let cell = |p| size.at(p);
    let go = |c: usize, to: [f64; 2]| {
        let mut moved = g.clone();
        given::move_corners(&mut moved, &[(c, to)], &inside, &cell).map(|got| (moved, got[0]))
    };
    // on the lower wall of the duct, which runs along x, away from its ends
    let low = g.corners.iter().map(|c| c.at[1]).fold(f64::MAX, f64::min);
    let mut on_low: Vec<usize> = (0..g.corners.len())
        .filter(|&c| g.corners[c].at[1] < low + 1e-9)
        .collect();
    on_low.sort_by(|&a, &b| g.corners[a].at[0].total_cmp(&g.corners[b].at[0]));
    assert!(on_low.len() >= 4, "{on_low:?}");
    let (c, next) = (on_low[1], on_low[2]);
    let at = g.corners[c].at;
    let step = 0.8 * size.at(at);
    let (moved, got) = go(c, [at[0] + step, at[1] + 0.3 * step]).unwrap();
    assert!((got[0] - at[0] - step).abs() < 1e-9 && (got[1] - at[1]).abs() < 1e-9);
    let (_, back) = again(&outline, &options, &moved);
    let seen = back.corners[c].seen;
    assert!((seen[0] - got[0]).hypot(seen[1] - got[1]) < 0.05 * step);
    assert!(!back.corners[c].held);

    let beyond = [g.corners[next].at[0] + step, low];
    assert!(go(c, beyond).unwrap_err().contains("would pass corner"));
    let end = g.corners[on_low[0]].at;
    let why = go(on_low[0], [end[0] + step, end[1]]).unwrap_err();
    assert!(why.contains("lies in a corner of the wall"), "{why}");
    let inner = g.corners.iter().position(|c| !c.on_wall).unwrap();
    let body = &inside.loops[1];
    let middle = [0, 1].map(|k| body.iter().map(|p| p[k]).sum::<f64>() / body.len() as f64);
    assert!(
        go(inner, middle)
            .unwrap_err()
            .contains("outside the section")
    );
    assert!(go(999, middle).unwrap_err().contains("no corner 1000"));
}

/// Keep: a block cut in two gives the mesh it gave whole: the first part
/// keeps its number, the second is the last block, their cells add up, and
/// the blocks beside them stay whole with a corner more; the parts then
/// get cells of their own.
/// Breaks when: the cut runs from the wrong node on the side across (the
/// block folds), the edge is cut in one of its two blocks only (the sides
/// do not close), or the cells by hand are not shared out.
#[test]
fn a_split_block_gives_the_same_mesh() {
    for (name, field) in [("backward step", false), ("cylinder in a duct", true)] {
        let (outline, options, m, report) = made(name, field);
        let g = given_of(&outline, &options, &m, &report);
        let (_, size) = block_quads::inside_with_size(&outline, &options).unwrap();
        let cell = |p| size.at(p);
        let count = g.blocks.len();
        for b in 0..count {
            for d in 0..2 {
                let has = g.cells(b);
                let mut cut = g.clone();
                if has[d] < 4 {
                    let why = cut.split(b, d, 0.5, &cell).unwrap_err();
                    assert!(why.contains("set 4 or more"), "{why}");
                    continue;
                }
                cut.blocks[b].by_hand[d] = Some(has[d]);
                cut.split(b, d, 0.3, &cell).unwrap();
                let (first, second) = (cut.cells(b), cut.cells(count));
                assert_eq!(first[d] + second[d], has[d], "{name}, {b}, {d}");
                assert_eq!([first[1 - d], second[1 - d]], [has[1 - d]; 2]);
                assert!(first[d] <= second[d]);
                assert_eq!(cut.blocks[b].by_hand[d], Some(first[d]));
                assert_eq!(cut.blocks[count].by_hand[d], Some(second[d]));
                // every block of the smaller case, some of the other
                if count > 10 && b % 5 != 0 {
                    continue;
                }
                let (n, back) = again(&outline, &options, &cut);
                assert_eq!(m.cells.len(), n.cells.len(), "{name}, {b}, {d}");
                assert!((least(&m) - least(&n)).abs() < 0.01, "{name}, {b}, {d}");
                assert_eq!([back.cells(b), back.cells(count)], [first, second]);
            }
        }
    }
}

/// Keep: a cut through the row leaves no T corner of its own: every new
/// corner lies on a wall or ends the sides of all blocks round it, the
/// cut blocks are pairs, also round a body where the row closes to a ring,
/// and the mesh stays the same.
/// Breaks when: the cut goes on at the wrong node of the next block (it
/// folds), stops after the first neighbour, or runs one way only.
#[test]
fn a_split_row_runs_to_the_walls() {
    let (outline, options, m, report) = made("cylinder in a duct", true);
    let g = given_of(&outline, &options, &m, &report);
    let (_, size) = block_quads::inside_with_size(&outline, &options).unwrap();
    let cell = |p| size.at(p);
    let inside_a_side = |g: &Given, c: usize| {
        g.blocks.iter().flat_map(|b| &b.sides).any(|side| {
            side[..side.len() - 1]
                .iter()
                .any(|&(e, forward)| g.edges[e].corners[usize::from(forward)] == c)
        })
    };
    let mut longest = 0;
    for b in 0..g.blocks.len() {
        for d in 0..2 {
            if g.cells(b)[d] < 4 {
                continue;
            }
            let mut cut = g.clone();
            let from = cut.split_row(b, d, 0.5, &cell).unwrap();
            assert_eq!(from[0], b);
            assert_eq!(cut.blocks.len(), g.blocks.len() + from.len());
            for c in g.corners.len()..cut.corners.len() {
                assert!(
                    cut.corners[c].on_wall || !inside_a_side(&cut, c),
                    "corner {c}"
                );
            }
            let (n, _) = again(&outline, &options, &cut);
            assert_eq!(m.cells.len(), n.cells.len(), "block {b}, {d}");
            assert!((least(&m) - least(&n)).abs() < 0.01, "block {b}, {d}");
            longest = longest.max(from.len());
        }
    }
    assert!(longest >= 3, "{longest}");
}

/// Keep: a deleted block leaves free quads in its place and nothing else:
/// the other blocks keep their order and their cells, and no edge or
/// corner stays that no block has.
/// Breaks when: the numbers of the edges or corners are not moved up with
/// those taken out (sides do not close), or a leftover edge on a wall asks
/// for nodes there.
#[test]
fn a_deleted_block_leaves_free_quads() {
    for name in ["backward step", "cylinder in a duct"] {
        let (outline, options, m, report) = made(name, false);
        assert!(report.regions.is_empty());
        let g = given_of(&outline, &options, &m, &report);
        for b in [0, 5, g.blocks.len() - 1] {
            let mut less = g.clone();
            less.delete(&[b]);
            assert_eq!(less.check(), Ok(()));
            for c in 0..less.corners.len() {
                assert!(less.edges.iter().any(|e| e.corners.contains(&c)));
            }
            for e in 0..less.edges.len() {
                assert!(
                    less.blocks
                        .iter()
                        .any(|b| b.sides.iter().flatten().any(|s| s.0 == e))
                );
            }
            let (n, made) = block_quads::mesh_from_given(&outline, &options, &less).unwrap();
            quality::check(&n).expect("a covering");
            assert_eq!(made.regions.len(), 1, "{name}, block {b}");
            let back = given_of(&outline, &options, &n, &made);
            let cells = |g: &Given| -> Vec<[usize; 2]> {
                (0..g.blocks.len()).map(|b| g.cells(b)).collect()
            };
            let mut kept = cells(&g);
            kept.remove(b);
            assert_eq!(cells(&back), kept, "{name}, block {b}");
        }
    }
}
