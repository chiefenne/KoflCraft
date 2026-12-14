# Tee: a square T-junction

A T of unit cubes for the proposed blocking (`kofl mesh --mesher block --plan`) of a part with a junction: a straight square duct along x from 0 to 8 (side 1) with a side branch at x = 4 to 5 along y up to y = 5. Patches: `inlet` (x = 0), `outlet` (x = 8 and y = 5) and `walls`. The three arms are pipes; the junction between them has no block route yet, so the proposal is not complete.

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like the repository; no tool, no third-party geometry.

- `tee.stl` (100 facets, ASCII): the scripted duct `tee()` of [`../ducts.rs`](../ducts.rs), written by its `files()`.
- `tee.patches.json`: its patch map (`koflcraft.patch-map`).

Both are written again with `KOFL_PROPOSE_OUT=DIR cargo test --release -p mesh-engine --test block_propose tee` (`DIR/tee.stl`, `DIR/tee.patches.json`); the test `tee_fixture_is_the_scripted_tee` holds the files to the script.
