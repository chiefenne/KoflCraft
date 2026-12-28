# Quick start junction: half of a T-junction of round pipes

The geometry of the [quick start](../../docs/quickstart.md): a pipe of 50 mm with a branch of 28 mm and a rounded edge between them, cut at the symmetry plane, in millimetres. Patches: `symmetry`, `inlet_cold`, `inlet_hot`, `outlet` and `walls`.

- `t_junction.stl` (9,008 facets, binary) and its patch map `patches_ready.json`, the same files as in `examples/quickstart` of FoehnCraft.

Provenance (LIC-10): the maintainer's own model, published by them with the quick start of FoehnCraft, MIT like the repository.

Tests: `crates/mesh-cli/tests/junction.rs`.
