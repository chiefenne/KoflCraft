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
| `flanges_with_gasket.step` | two flanged pipes with a gasket of 2 mm between the flanges: a thin body between two ring contacts, three bores in one line | `pipe_a`, `pipe_b` 8105.309046 each, `gasket` 2111.150263 | water 12465.839649 |
| `finned_tube.step` | a tube with three fins of 1.5 mm across an air duct: thin discs on a tube, a tube through two walls, two fluids | `duct` 29033.628421, `tube` 5277.875658, `fin_1` to `fin_3` 758.694626 each | air 78637.191210, water 6785.840132 |
| `valve.step` | a lifted plug over a conical seat, the outlet through a side bore: cones, a bore that meets a chamber from the side, a stem in its guide | `body` 82485.938030, `plug` 1601.165056 | water 11912.896594 |
| `valve_closed.step` | the same valve with the plug on its seat: a contact on a band of a cone, the water in two spaces that end in wedges of 45° | `body` 82485.938030, `plug` 1705.884811 | water and water_2 together 11808.176708 |
| `tee.step` | a main pipe with a branch: two bores that cross, a contact on a saddle-shaped band of a cylinder, one fluid with three caps (`water_inlet`, `water_outlet_a`, `water_outlet_b`) | `main` 6543.991508, `branch` 1883.211141 | water 14621.021885 |
| `ball_in_socket.step` | a ball half in a round socket: a contact on a sphere that the ball's face covers all round | `block` 9727.669708, `ball` 2144.660585 | |
| `ball_between_sockets.step` | a ball between two blocks with round sockets, 4 mm apart: two contacts on one sphere, a bare band between them | `low`, `high` 3929.415987 each, `ball` 2144.660585 | |
| `round_pin_in_hole.step` | a pin with a round end in a blind hole with a round bottom: a contact that runs from a cylinder on to half a sphere | `block` 10472.802449, `pin` 1518.436449 | |
| `ball_valve.step` | a ball with a bore in the round seat of a valve body, open: a contact on the whole sphere less the two ends of the bore; the bore cuts the seam of the ball's sphere | `body` 14723.200510, `ball` 1708.569473 | water 848.230016 |
| `ball_valve_closed.step` | the ball turned by a quarter: the water in two spaces that end at the ball, the ball's bore a closed space between ball and body | `body` 14723.200510, `ball` 1708.569473 | water and water_2 together 412.138909; the bore 436.091112 |

The volumes are the CAD kernel's (`occ.getMass`), printed by `make.py`.
The caps are named `<fluid>_inlet` and `<fluid>_outlet` (the T-piece
counts its outlets: `water_outlet_a`, `water_outlet_b`). Tests:
`crates/mesh-step/tests/assembly.rs` (the join) and
`crates/mesh-cli/tests/assembly.rs` (the meshes).

### What these files show today (2026-12-24)

Found by running `kofl mesh FILE out` on every file, with the default
settings, with swept prisms (`mesher: thin_prisms`) and with the
`settings` that `kofl call domain.propose` suggests for the file. All
seven files that have more than one mesher to choose from are meshed
with the suggested settings. The cell counts are those of the day a row
was written; since 2026-12-26 the points inside a fluid or a solid stand
closer to its wall, and a new run has up to 8 % more cells.

| Run | Result |
|---|---|
| `shaft_in_sleeve`, `collar_on_shaft`, `l_bracket`, `two_pipes`, `tube_in_block`, default settings | meshed, no inverted face, no tangled cell |
| `pipe`, default settings | meshed as the pipe and its water (one solid with caps is an assembly too), 19,617 cells |
| `tube_through_plate`, `two_tubes_in_block`, default settings | meshed. The caps (radius 7 and 6 mm) meet the default 0.2 % on their exact CAD area with nothing meshed finer: they are judged by the faces of their cells, which have twice the rim points of the surface triangles (`two_tubes_in_block`: 43,093 cells; 44,660 when the triangles of the caps decided, 61,519 with every face finer). In `tube_through_plate` the faces of the thin tube are meshed finer once for its volume (22,164 cells) |
| `l_bracket` | meshed, exact: contact 800 mm², block 8,000 mm³. The cell of the bracket round the edge where the two planes of the contact meet is split, one part per plane |
| `two_pipes`, both pipes swept | meshed; `pipe_a` is swept, `pipe_b` is given back ("one of its side faces is an end of a part that was swept before it") |
| `tube_through_plate`, tube or plate swept | meshed |
| `tube_through_plate`, tube and plate swept (what `domain.propose` suggests) | meshed, 23,851 cells. The faces of the tube are meshed a second time, finer: the tube would be 0.19 % large, and with swept solids a zone may use 0.18 % of the 0.2 % at the surface. It is 0.10 % large in the mesh |
| `shaft_in_sleeve`, sleeve swept (suggested) | meshed, 10,906 cells |
| `collar_on_shaft`, collar swept (suggested) | meshed, 5,674 cells |
| `tube_in_block`, tube swept (suggested) | meshed, 25,670 cells, no tangled cell: columns of prisms over a polygon with a corner turned in are cut into sectors |
| `two_tubes_in_block`, tubes swept | meshed, 54,375 cells |
| `two_tubes_in_block`, block and tubes swept (suggested) | meshed, 49,944 cells, 20 s, 81 faces above 70° in FoehnCraft. The block is swept along its bores in 33 rows; with the three rows of a thin plate it had 80,164 cells, 112 s and 56,005 such faces, from needle faces of 13 mm by 0.8 mm on the sides of the block |
| `flanges_with_gasket`, default settings | meshed, 21,802 cells, 19 s; with the gasket swept (suggested) 22,415 cells |
| `finned_tube`, default settings | meshed, 64,880 cells, 28 s |
| `finned_tube`, tube and fins swept (suggested) | meshed, 68,493 cells, 57 s; the three fins are swept, the tube is given back ("the tetrahedral scaffold cuts a quadrilateral of its start end and the image of it by different diagonals") |
| `valve`, default settings | meshed, 47,822 cells (51,722 since 2026-12-26), 25 s, nothing meshed finer. The triangles of the stem end are 0.55 % small, of the outlet cap 0.35 % and of the inlet cap 0.21 % (limit 0.2 %), but the faces of the cells on them are 0.14 %, 0.09 % and 0.05 % small, and those are judged (49,105 cells when the triangles decided, 64,227 with every face finer) |
| `valve_closed`, default settings | meshed, 47,019 cells, 23 s, zones `body`, `plug`, `water`, `water_2`. Before the layers kept their height at the tip of a wedge it ended after two minutes with "193 of 48761 cells fail the solver rules" |
| `tee`, default settings | meshed, 34,226 cells, 18 s, the fluid is `water` |
| `ball_in_socket`, default settings | meshed, 4,027 cells, 5 s, contact 401.8 mm² (exact 402.1) |
| `ball_between_sockets`, default settings | meshed, 5,634 cells, 6 s, two contacts of 301.4 mm² (exact 301.6) |
| `round_pin_in_hole`, default settings | meshed, 4,565 cells, 7 s, contact 470.7 mm² (exact 471.2). The pin is an eighth of the model and small beside the default cells: on the first surface its cells would hold 0.37 % too little, so the faces of the pin are meshed finer twice (report: "the zone pin at tolerance 0.0000441 would miss the volume of its body in the STEP file by 0.369%"), and the pin of the mesh is 0.19 % small |
| `ball_valve`, default settings | meshed, 38,455 cells, 27 s, zones `body`, `ball`, `water`; also from its flow space file, the water alone (10 s) or with both solids |
| `ball_valve_closed`, default settings | meshed, 36,209 cells, 23 s, zones `body`, `ball`, `water`, `water_2` and the shut bore of the ball as `space_3`. `kofl flow propose` finds no likely opening in it (two dead ends) |

Every mesh of the ten files from `flanges_with_gasket` on was read back
by FoehnCraft as valid. Every zone of every file is within 0.2 % of the
CAD kernel's volume, with the default settings and with the suggested
ones: `kofl mesh` holds each zone to it and writes the difference into
the evidence (`volume_error` of the zone; the largest is the shaft of
`shaft_in_sleeve`, −0.197 %). Tried by hand
as well, not kept as files: the valve with a lift of 0.7 mm (meshed,
49,308 cells) and the flanges with a gasket of 0.5 mm (meshed, 21,715
cells).

## Provenance (LIC-10)

Written for KoflCraft by its contributors, MIT like the repository; no
third-party data. `make.py` was run with Gmsh 5.0.0 and the Open CASCADE
8.0 in it as a separate program that writes the files; no code of either
is part of KoflCraft. Rebuild with
`python3 test-fixtures/step-assemblies/make.py OUT_DIR` (Python package
`gmsh`).
