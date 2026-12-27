# Assemblies with a flow between their parts

Three small assemblies of several solid parts, for the flow spaces the parts
make together (feature `step-flow-space`, FS-15), in millimetres:

| File | What it tests | Parts | Fluids, mm³ |
|---|---|---|---|
| `loose_pipe.step` | a pipe in two halves through a tank with two ports, 0.1 mm of play round it in both walls and between the halves, and a block that floats in the tank: three gaps, two fluids, a body in one of them | `tank`, `pipe_left`, `pipe_right`, `float` | shell 57604.867681, tube 4021.238597 |
| `seat_valve.step` | a plug in a conical seat parts two chambers: contact on a cone | `body`, `plug` | below 1263.967444, above 6749.188217 |
| `ball_valve.step` | an open ball valve: contact on a sphere, but for where the channel passes | `body`, `ball` | channel 3141.592654 |

The volumes are the CAD kernel's (`occ.getMass`) of the fluids with every gap
closed, printed by `make.py`. The tests of `crates/mesh-flow` compare the
flow spaces with them, and `crates/mesh-cli/tests/flow.rs` meshes both
fluids of `loose_pipe.step`.

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like the
repository; no third-party data. `make.py` was run with Gmsh 4.15.2 and the
Open CASCADE in it as a separate program that writes the files; no code of
either is part of KoflCraft. Rebuild with
`python3 test-fixtures/flow-assemblies/make.py OUT_DIR` (Python package
`gmsh`).
