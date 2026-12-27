# How a wall column is cut when its cell cannot stay whole

2026-12-26, `mesh_algorithms::duct::volume_dual::slices`.

## The question

Over a wall vertex stands one polygon prism per wall layer. Its wall face
is a small fan of triangles, two per triangle corner round the vertex. On
an outer wall these stay faces of the mesh, and the solver gives each its
own distance, from the centre of the cell straight onto the triangle: the
friction and the heat through that triangle are divided by it. On a wall
that bulges into the fluid (the outside of a tube) under a first layer much
thinner than the triangles are curved, the centre of the cell lies below
some of the triangles, and the distance is negative. Such a column has to
be cut.

Until now it was cut into one six-sided cell per triangle corner, about six
for one. On the heat exchanger with both fluids and no metal, at the coarse
sizes of the recipe, that was the case for 10,103 of 37,996 columns, and
two thirds of the air's cells were pieces of cut columns.

## What is built

The pieces of the first cell are put in their order round the vertex. A
slice is a run of neighbouring pieces, at most 200° wide at the vertex (a
wider one turns its corner on the vertex inwards). For every run the
least distance of its centre to its own wall triangles is known, in shares
of the height of the cell; a flat cell has 0.5. The cut taken is the one
with the fewest slices whose least distance is at least 0.1, and among
those the one with the largest. This is the shortest path round a closed
ring, found by dynamic programming over the cut positions for each place
the ring can be opened, as for the optimal polygon through an outline
(J. C. Perez, E. Vidal, *Optimum polygonal approximation of digitized
curves*, Pattern Recognition Letters 15, 1994). A ring has about twelve
pieces, so the cost does not show. At the border of a patch the ring is
open and only one opening is tried. Where no cut keeps the distance, every
triangle corner is a slice, as before. All layers of a column are cut
alike.

## The distance asked for

Two fluids of the heat exchanger, coarse sizes, metal left out. The first
line is the rule before. "A/y" is the sum of area over distance of the wall
triangles of one cell, against the same for the joined face, on one tube:
1 is what one flat face would give.

| least distance | cells | air | columns in 2 / 3 / 4 slices | A/y, 90 % / 99 % of the cells below |
|---|---|---|---|---|
| (one per corner) | 332,940 | 252,987 | – | 1.36 / 1.7 to 2.1 |
| 0 | 244,053 | 164,140 | 5,570 / 2,532 / 2,001 | not measured |
| 0.05 | 231,787 | 151,874 | 5,074 / 2,864 / 3,059 | 1.53 / 4.59 |
| **0.1** | **235,000** | **155,081** | 4,316 / 2,867 / 4,401 | 1.38 / 2.40 |
| 0.2 | 252,389 | 172,401 | 2,528 / 2,200 / 7,411 | 1.30 / 1.76 |
| 0.3 | 268,257 | 188,207 | 1,774 / 625 / 9,360 | 1.28 / 1.64 |

With 0 more cells fail the check that follows (2,823 against 439 with 0.1)
and are cut again there, so it ends with more cells than 0.05.

A distance asked for also cuts columns that stayed whole before, because
only a centre behind a triangle counted then. On single parts that decides:

| Mesh | before | 0.05 | **0.1** | 0.2 |
|---|---|---|---|---|
| 7-tube furnace, cells | 232,857 | 232,797 | **232,842** | 247,016 |
| Shell side of the heat exchanger, cells | 189,166 | 186,530 | **173,838** | 207,790 |
| Shell side, faces above 70° in FoehnCraft | 660 | 647 | **639** | not measured |

0.1 is the largest of the tried distances that adds cells nowhere. FoehnCraft
reads the meshes back without a negative volume or an inverted face (the
furnace and the shell side were not read back with 0.2), and the two
fluids with 733 faces above 70° in place of 863.

## Limits

- The distances still differ from triangle to triangle of one cell, before
  and now. Only the solver can end that, by taking the triangles of a
  smooth wall face as one face for the distance too; then no column on a
  smooth wall has to be cut.
- A cell that fails the later check of the finished cells is still cut into
  one piece per triangle corner.
