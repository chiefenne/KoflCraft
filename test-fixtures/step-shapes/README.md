# Everyday STEP shapes

Thirteen small solids that need every way the tessellator lays a CAD face
out ([research/step-tessellation.md](../../research/step-tessellation.md)),
in millimetres:

| File | What it needs | Volume, mm³ |
|---|---|---|
| `sphere.step` | a face without a border, two poles | 4188.790205 |
| `hemisphere.step` | a face round one pole | 2094.395102 |
| `cone_tip.step` | the tip of a cone | 2094.395102 |
| `torus.step` | a face that closes on itself both ways | 9869.604401 |
| `disc.step` | a thin disc of diameter 100: full circles, flat faces far larger than the wall | 15707.963268 |
| `capsule.step` | two caps, each reaching its pole, on a cylinder | 8176.518480 |
| `box_with_bubble.step` | a cavity: a whole sphere as a second shell | 61855.339415 |
| `corner_fillet.step` | a box with filleted edges: a face with a pole where three meet | 5657.557449 |
| `sphere_dent.step` | a sphere with a blind hole beside its axis | 3996.880655 |
| `sphere_bore.step` | a sphere with a bore through it, across the axis of its parameters | 3636.224567 |
| `torus_holes.step` | a torus with two holes in the way of a straight cut | 9760.545627 |
| `perforated_tube.step` | a tube with two staggered rows of windows: no straight cut misses them | 965.037587 |
| `spindle.step` | a spline turned round its axis: a B-spline surface whose ends are one point each | 2196.620998 |

The volumes are the CAD kernel's (`occ.getMass`), printed by `make.py`; the
test `everyday_shapes_close_with_their_volume` compares the triangles with
them.

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like the
repository; no third-party data. `make.py` was run with Gmsh 4.15.2 and the
Open CASCADE in it as a separate program that writes the files; no code of
either is part of KoflCraft. Rebuild with
`python3 test-fixtures/step-shapes/make.py OUT_DIR` (Python package `gmsh`).
