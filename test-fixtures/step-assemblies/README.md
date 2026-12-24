# Small STEP assemblies

Assemblies of a few bodies for the join of STEP bodies
(`mesh_step::assembly`) and for `kofl mesh part.step` on an assembly
(MD-06, MD-10, MD-21, MD-24). Each is small enough for the fast tests.

## Boxes and flat caps (metres)

Written by `mesh_step::solids::step_file` from the list in
`crates/mesh-step/tests/step_file.rs`, which also checks that the files
are what the writer writes
(`KOFL_WRITE_FIXTURES=1 cargo test -p mesh-step --test step_file` writes
them again).

| File | What it tests |
|---|---|
| `two_blocks.step` | two solids with one whole face in contact |
| `block_on_block.step` | a contact whose rim lies inside the larger face |
| `blocks_apart.step` | two blocks that touch and a third half a block away: groups of regions that touch nowhere, in one mesh |
| `room.step` | six plates round a closed space: a fluid without caps |
| `duct.step` | four plates and two caps: a fluid with an inlet and an outlet |

## Round parts (millimetres)

Written by a CAD kernel with [`make.py`](make.py), as an export from a
CAD system is: cylinders with a seam, circles, bodies that share no
entity.

| File | What it tests | Parts, mm³ | Fluids, mm³ |
|---|---|---|---|
| `shaft_in_sleeve.step` | a contact on a whole cylinder, no fluid | `sleeve` 8042.477193, `shaft` 4523.893421 | |
| `collar_on_shaft.step` | a contact on a band of a cylinder: its two rims lie inside the shaft's face | `shaft` 4523.893421, `collar` 3216.990877 | |
| `l_bracket.step` | a contact on two planes that meet in an edge | `bracket` 10000, `block` 8000 | |
| `pipe.step` | one solid with a cap on each end: one fluid in a round bore | `pipe` 6785.840132 | water 12063.715790 |
| `two_pipes.step` | two pipes end to end: a contact on a ring, one fluid that wets two solids along one cylinder | `pipe_a`, `pipe_b` 3392.920066 each | water 12063.715790 |
| `tube_in_block.step` | block, tube wall and water nested on two cylinders | `block` 64292.036732, `tube` 5654.866776 | water 10053.096491 |
| `tube_through_plate.step` | a thin tube (1 mm wall) through a thin plate, as a tube in a baffle: both can be swept | `plate` 5595.752281, `tube` 1884.955592 | water 6157.521601 |
| `two_tubes_in_block.step` | two tubes with their own fluids through one block: two fluids that never meet | `block` 55915.045614, `tube_hot`, `tube_cold` 3518.583772 each | hot, cold 4523.893421 each |

The volumes are the CAD kernel's (`occ.getMass`), printed by `make.py`.
The caps are named `<fluid>_inlet` and `<fluid>_outlet`. Tests:
`crates/mesh-step/tests/assembly.rs` (the join) and
`crates/mesh-cli/tests/assembly.rs` (the meshes).

### What these files show today (2026-12-24)

Found by running `kofl mesh FILE out` on every file, with the default
settings, with swept prisms (`mesher: thin_prisms`) and with the
`settings` that `kofl call domain.propose` suggests for the file. All
seven files that have more than one mesher to choose from are meshed
with the suggested settings.

| Run | Result |
|---|---|
| `shaft_in_sleeve`, `collar_on_shaft`, `l_bracket`, `two_pipes`, `tube_in_block`, default settings | meshed, no inverted face, no tangled cell |
| `pipe`, default settings | meshed as the pipe and its water (one solid with caps is an assembly too), 19,617 cells |
| `tube_through_plate`, `two_tubes_in_block`, default settings | meshed. The wall is refined once until the caps (radius 7 and 6 mm) meet the default 0.2 % on their exact CAD area |
| `l_bracket` | meshed, exact: contact 800 mm², block 8,000 mm³. The cell of the bracket round the edge where the two planes of the contact meet is split, one part per plane |
| `two_pipes`, both pipes swept | meshed; `pipe_a` is swept, `pipe_b` is given back ("one of its side faces is an end of a part that was swept before it") |
| `tube_through_plate`, tube or plate swept | meshed |
| `tube_through_plate`, tube and plate swept (what `domain.propose` suggests) | meshed, 17,507 cells |
| `shaft_in_sleeve`, sleeve swept (suggested) | meshed, 13,380 cells |
| `collar_on_shaft`, collar swept (suggested) | meshed, 8,732 cells |
| `tube_in_block`, tube swept (suggested) | meshed, 33,434 cells, no tangled cell: columns of prisms over a polygon with a corner turned in are cut into sectors |
| `two_tubes_in_block`, tubes swept | meshed, 68,388 cells |
| `two_tubes_in_block`, block and tubes swept (suggested) | meshed, 80,187 cells, 107 s |

## Provenance (LIC-10)

Written for KoflCraft by its contributors, MIT like the repository; no
third-party data. `make.py` was run with Gmsh 5.0.0 and the Open CASCADE
8.0 in it as a separate program that writes the files; no code of either
is part of KoflCraft. Rebuild with
`python3 test-fixtures/step-assemblies/make.py OUT_DIR` (Python package
`gmsh`).
