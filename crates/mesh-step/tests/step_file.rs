//! The small STEP assemblies of `test-fixtures/step-assemblies`: boxes and
//! flat caps written by [`mesh_step::solids::step_file`], read back by the
//! STEP reader as a CAD export is.

use mesh_step::assembly::assemble;
use mesh_step::solids::{Slab, step_file};
use mesh_step::step::read_step;
use mesh_step::tessellate::{TessOptions, tessellate};

type Case = (&'static str, Vec<Slab<'static>>, Vec<Slab<'static>>);

/// The fixtures: two blocks side by side, a block on a larger one, six
/// plates round a room, four plates round a duct with a cap on each
/// end, and the same duct without caps whose roof lies 2 mm above its
/// two side walls (two gaps to close).
fn cases() -> Vec<Case> {
    vec![
        (
            "two_blocks",
            vec![
                ("left", [0.0; 3], [1.0; 3]),
                ("right", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]),
            ],
            vec![],
        ),
        (
            "blocks_apart",
            vec![
                ("left", [0.0; 3], [1.0; 3]),
                ("right", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]),
                ("far", [2.5, 0.0, 0.0], [3.5, 1.0, 1.0]),
            ],
            vec![],
        ),
        (
            "block_on_block",
            vec![
                ("base", [0.0; 3], [2.0, 2.0, 1.0]),
                ("post", [0.5, 0.5, 1.0], [1.5, 1.5, 2.0]),
            ],
            vec![],
        ),
        (
            "room",
            vec![
                ("floor", [-0.2, -0.2, -0.2], [1.2, 1.2, 0.0]),
                ("roof", [-0.2, -0.2, 1.0], [1.2, 1.2, 1.2]),
                ("west", [-0.2, -0.2, 0.0], [0.0, 1.2, 1.0]),
                ("east", [1.0, -0.2, 0.0], [1.2, 1.2, 1.0]),
                ("south", [0.0, -0.2, 0.0], [1.0, 0.0, 1.0]),
                ("north", [0.0, 1.0, 0.0], [1.0, 1.2, 1.0]),
            ],
            vec![],
        ),
        (
            "duct",
            vec![
                ("floor", [0.0, -0.2, -0.2], [2.0, 1.2, 0.0]),
                ("roof", [0.0, -0.2, 1.0], [2.0, 1.2, 1.2]),
                ("south", [0.0, -0.2, 0.0], [2.0, 0.0, 1.0]),
                ("north", [0.0, 1.0, 0.0], [2.0, 1.2, 1.0]),
            ],
            vec![
                ("water_inlet", [0.0, 0.0, 0.0], [0.0, 1.0, 1.0]),
                ("water_outlet", [2.0, 0.0, 0.0], [2.0, 1.0, 1.0]),
            ],
        ),
        (
            "duct_gap",
            vec![
                ("floor", [0.0, -0.2, -0.2], [2.0, 1.2, 0.0]),
                ("roof", [0.0, -0.2, 1.002], [2.0, 1.2, 1.202]),
                ("south", [0.0, -0.2, 0.0], [2.0, 0.0, 1.0]),
                ("north", [0.0, 1.0, 0.0], [2.0, 1.2, 1.0]),
            ],
            vec![],
        ),
    ]
}

fn path(name: &str) -> String {
    format!(
        "{}/../../test-fixtures/step-assemblies/{name}.step",
        env!("CARGO_MANIFEST_DIR")
    )
}

/// Invariant: the fixture files are what `step_file` writes for the cases
/// above, so the meshing tests of `mesh-cli` (which read the files) and
/// this description of them cannot drift apart. Breaks when the writer
/// changes and the files are not written again
/// (`KOFL_WRITE_FIXTURES=1 cargo test -p mesh-step --test step_file`).
#[test]
fn the_fixture_files_are_what_the_writer_writes() {
    for (name, blocks, sheets) in cases() {
        let text = step_file(&blocks, &sheets);
        if std::env::var_os("KOFL_WRITE_FIXTURES").is_some() {
            std::fs::write(path(name), &text).unwrap();
        }
        let file = std::fs::read_to_string(path(name)).unwrap();
        assert_eq!(file, text, "{name}.step is not what step_file writes");
    }
}

/// Invariant: a written file is read as a CAD export is: every box a solid
/// with its name, six faces and its exact volume, every sheet a surface
/// body with one face, lengths in metres, and bodies that touch join
/// without a problem. Breaks when the writer turns a face inside out, drops
/// the unit or shares entities between bodies; no other test reads the
/// text itself.
#[test]
fn the_reader_takes_the_written_files_as_solids_and_caps() {
    for (name, blocks, sheets) in cases() {
        let brep = read_step(step_file(&blocks, &sheets).as_bytes()).unwrap();
        assert_eq!(brep.to_metre, 1.0, "{name}");
        let solids: Vec<&str> = brep
            .bodies
            .iter()
            .filter(|b| b.solid)
            .map(|b| b.name.as_str())
            .collect();
        let wanted: Vec<&str> = blocks.iter().map(|b| b.0).collect();
        assert_eq!(solids, wanted, "{name}");
        let caps: Vec<&str> = brep
            .bodies
            .iter()
            .filter(|b| !b.solid)
            .map(|b| b.name.as_str())
            .collect();
        let wanted: Vec<&str> = sheets.iter().map(|b| b.0).collect();
        assert_eq!(caps, wanted, "{name}");
        assert!(
            brep.bodies
                .iter()
                .all(|b| b.faces.len() == if b.solid { 6 } else { 1 }),
            "{name}"
        );
        let joined = assemble(&brep);
        assert!(joined.problems.is_empty(), "{name}: {:?}", joined.problems);
        let mesh = tessellate(&joined.brep, &[], &TessOptions::coarse(3.0));
        let sides = joined.sides(&mesh);
        assert!(sides.problems.is_empty(), "{name}: {:?}", sides.problems);
        for (b, block) in blocks.iter().enumerate() {
            let exact: f64 = (0..3).map(|k| block.2[k] - block.1[k]).product();
            assert!(
                (sides.body_volume[b] - exact).abs() < 1e-9,
                "{name}: body {b} has the volume {}, not {exact}",
                sides.body_volume[b]
            );
        }
        let spaces: Vec<f64> = sides.spaces.iter().map(|s| s.volume).collect();
        let wanted: &[f64] = match name {
            "room" => &[1.0],
            "duct" => &[2.0],
            _ => &[],
        };
        assert_eq!(spaces.len(), wanted.len(), "{name}: {spaces:?}");
        for (s, w) in spaces.iter().zip(wanted) {
            assert!((s - w).abs() < 1e-9, "{name}: {spaces:?}");
        }
    }
}
