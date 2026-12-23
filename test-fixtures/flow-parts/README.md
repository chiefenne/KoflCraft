# Hollow parts with openings

Seven parts drawn as metal, for the flow space inside them (feature
`step-flow-space`), in millimetres:

| File | What it tests | Openings | Fluid, mm³ |
|---|---|---|---|
| `flanged_elbow.step` | a bent pipe with two flanges: eight bolt holes that are no openings | 2 | 23509.119986 |
| `valve_body.step` | a block with a channel, a stepped branch with a 45° bevel at its mouth, bolt holes and a blind screw hole | 3 | 13664.830728 |
| `slot_manifold.step` | a chamber with a slot (straight and round edges) and three oval outlets | 4 | 45710.123257 |
| `side_port.step` | a tube with a port cut into its round wall: an opening that is not flat | 2 | 25229.900196 |
| `funnel.step` | a cone of sheet whose wide end is a sharp edge without an end face | 2 | 16493.361431 |
| `ring_duct.step` | a core held in a pipe by three struts: both openings are rings | 2 | 34530.663690 |
| `two_channels.step` | a plate with two passages that do not meet | 2 + 2 | 4712.388980 + 3015.928947 |

The volumes are the CAD kernel's (`occ.getMass`) of the fluid that was cut
out of each part, printed by `make.py`. The tests of `crates/mesh-flow`
compare the flow spaces with them, and `crates/mesh-cli/tests/flow.rs`
meshes two of the parts.

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like the
repository; no third-party data. `make.py` was run with Gmsh 4.15.2 and the
Open CASCADE in it as a separate program that writes the files; no code of
either is part of KoflCraft. Rebuild with
`python3 test-fixtures/flow-parts/make.py OUT_DIR` (Python package `gmsh`).
