# Heal fixtures: provenance

Made up for the heal checks (PM-13: made-up shapes only). Every file is
written by `cargo run --example heal_fixtures -- fixtures/heal` from the
functions of `crates/mesh-features/src/fixtures.rs`, all built from the
unit box [0, 1]^3 by coordinates; nothing comes from a real part. Public
domain in effect (the repository's licence applies).

| File | Broken how | The check gives |
|---|---|---|
| box-with-hole.stl | top face missing | one flat hole of 4 points |
| box-with-near-points.stl | corner (1,1,1) moved by 1e-7 on face x = 1 | near points (welded: closed) |
| inward-box.stl | every triangle wound inward | one inward shell |
| box-with-flipped-triangle.stl | one triangle of y = 0 turned | winding, that triangle |
| box-with-fin.stl | a square sheet on the top edge y = 1, z = 1 | a non-manifold edge and a fin |
| crossing-boxes.stl | two unit boxes, the second moved by (0.5, 0.5, 0.5) | one self-intersection place, a loose piece |
| box-with-duplicate.stl | triangle 0 twice | one duplicate |
| box-with-loose-piece.stl | a 0.05 box beside it | a loose piece, removed by default |
| box-with-wrong-cavity.stl | a 0.2 cavity wound like the outside | one inward shell (the cavity) |
| box-with-almost-flat-top.stl | corner (1,1,1) lifted by 1e-4 | almost planar top (with a patch per face) |
