# Cutting the hex core at the layer top

Design note for ALG-08 and MD-27 (rule ALG-16), 2027-01-01. Built so far: the
shared crate, which no mesh of KoflCraft uses yet. It replaces the polyhedral transition of
[hex-core.md](hex-core.md) once the cut core passes the limits below as a core
of `kofl mesh`.

## Decisions (maintainer, cards of 2027-01-01)

1. **Cut first, then grow the layers**, the same way in KoflCraft and
   FoehnCraft. The background cubes are cut at a smooth surface at the height
   of the layer stack; every cut face is the top of a layer column, and the
   columns grow from there to the wall.
2. **One shared crate** in this repository holds the cut and the columns.
3. **A cut cell below 30 % of its cube joins a neighbour**, the one with the
   largest common face first. More is measured later.
4. **Two cells may share several faces**, in the mesh files of both programs,
   where one joined face would make a tangled cell (FC-14, CORE-09).

## Candidates

| Candidate | Outcome |
|---|---|
| Cut at a smooth distance from the wall, layers from the cut faces to the wall (FoehnCraft's L13 stage 3; STAR-CCM+ takes the same order: core on an offset surface, its faces extruded back to the wall) | **chosen**: the faces of core and layers match by construction |
| Finished layers first, cubes cut by their outer faces (Karman 1995) | not taken: the patterns do not match. Karman reports about 20 face pieces and more per surface triangle on complex shapes. In a simple model (flat wall, last layer a quarter of a cube high) the line between two cell centres is tilted by 43 degrees on average and up to 79 |
| Front pulled from the cubes to the wall, no cut (Wang et al. 1999) | not taken: it cuts nothing, the cells at the front take any shape the wall gives them |
| Dual contouring of the octree (graphics lead of ALG-08) | not measured: a dual mesh moves the core's own points to the surface and still needs a layer construction over it. Stays a lead |
| Polyhedral transition (today's hex core) | the baseline: 16 % more cells than the median dual on the furnace |

The distance and the inside test are the graphics part: signed distance with
fast winding numbers (Barill et al. 2018), already in `mesh-query`.

## Trial

Throwaway code, no part of either program: the furnace fixture (one tube,
burner, outlet, side walls without layers), `max_size` 0.0625, three layers
from 4 mm, through FoehnCraft's cut (main 5341099). Cubes of 0.068 m, halved
once at the tube. KoflCraft at fd7b59c.

| | Cells | Steepest face | Faces > 70° | Skewness > 0.9 | Tangled | Outlet area |
|---|---:|---:|---:|---:|---:|---:|
| Median dual (default) | 105,205 | 84.0° | 163 | not counted | 0 | exact |
| Hex core today | 122,468 | 89.0° | 327 | not counted | 0 | not compared |
| Cut, as FoehnCraft builds it | 92,276 | 59.7° | 0 | 0 | 286 | +4.4 % |
| **Cut, rims split, bent side faces kept apart** | **92,327** | **71.5°** | **3** | **47** | **0** | **exact** |
| Cut, rims split, columns split where the wall bends | 94,067 | 89.5° | 269 | 75 | 2 | exact |

Tangled cells are counted with the test of CORE-09, each face as it is stored.
With the faces between two cells taken as one, the chosen variant has 286
again: it needs FC-14. Every cell is closed, and the volume is within 0.003 %
of the STL. The tube's area is 0.75 % small (chords of the circle; the median
dual 1.3 %). No flow was solved on these meshes.

**Two faults of the columns, both in FoehnCraft's code at that time:**

- **Patch rims.** A column takes one patch for all its wall faces and is not
  split at a rim inside a flat wall, so the rim follows the cubes in steps.
  Remedy: split the tops along the rim, move points of the cut nearer than
  0.35 of an edge length onto it, and name every wall face by its own place.
  Fixed in `mesh-cut`, see below.
- **Bent side faces.** The side faces between two columns are joined into one
  where the top edge runs straight. Round a tube the feet bend below a
  straight top edge, and the joined face passes through its neighbours.
  Remedy: join only where the feet run straight too. Fixed in `mesh-cut`, see
  below.

**Left open by the trial.** With the chamber turned against the cubes by 17
degrees no cell is tangled, 293 faces have a skewness above 0.9; at 30 degrees
5 cells are tangled (3 of them by points moved onto a rim) and 1,097 faces are
skewed. A moved point needs a check that it tangles no cell. Layers that run
out to nothing at an opening are worse (70 faces above 70 degrees), so they
run on across burner and outlet.

## Limits the built core must pass

On the furnace: fewer cells than the median dual, fewer than 20 faces above
70 degrees, closed cells of positive volume, no tangled cell, volume and patch
areas as in the geometry. The comparison is made again before the cut joins a
menu or replaces today's hex core.

## Order of work

1. This note and the requirements.
2. The shared crate: FoehnCraft's `cut.rs` and `layers/` move here with their
   tests, same results. Built 2027-01-01 as `mesh-cut`, see below.
3. FoehnCraft uses the crate; its meshes stay the same to the last bit.
4. Both faults above fixed in the crate, each with a failing test first;
   several faces between two cells in the files of both programs (FC-14).
5. The cut as a core of `kofl mesh`: octree to the wall, a first cut exactly
   on openings, symmetry planes and walls without layers. Compare again, stop
   for the maintainer.
6. Wall points on exact STEP faces and kept edges.
7. Fewer skewed faces: joining across skewed faces (CORE-11), cut moved a
   little where it leaves slivers.
8. Guide, recipe, picture; today's transition goes if the cut wins.

One fluid region, as the hex core today. The median dual stays the default.

## The shared crate `mesh-cut`

`cut.rs` and `layers/` come from FoehnCraft at c40724e (its pull request 673,
so with the gap rule of `mesh-layers`). The crate has a small mesh of its own
(faces with an owner and a neighbour, named boundaries, zones) instead of
FoehnCraft's, which also carries periodic pairs and the parts of a mesh split
over several computers; FoehnCraft copies its mesh in and out. Volumes, areas
and centres are computed with the same arithmetic in the same order.

Checked against FoehnCraft on 66 meshes: cylinder, two walls close together,
box, turned box, fins and sphere, in backgrounds of cubes, tetrahedra and
polyhedra, cut only or with layers, with and without the solid kept,
`keep_first` 0 and 1. All points, faces, cells, layer numbers and reports are
the same to the last bit.

### Tangled layer cells

Measured on round bodies given by a formula (spheres and cylinders with round
ends, turned by 0 to 40 degrees, 8 to 20 cubes across the box, five layers),
with the test of CORE-09, each face as it is stored:

| | Shapes | Shapes with tangled cells | Tangled cells in the worst shape |
|---|---:|---:|---:|
| As it came from FoehnCraft | 48 | 46 | 32 |
| Side faces joined only where the feet run straight (1 degree) | 48 | 15 | 9 |
| And no L-shaped columns on a bent wall | 48 | 1 | 5 |
| The same on more sizes and angles | 175 | 3 | 5 |

The second cause was not seen in the trial: a small column that joins a
neighbour can make an L-shaped wall face. Such a face is a fan about the mean
of its points, which lies outside the L; on a bent wall the fan cuts through
the faces beside it. Small columns now stay alone there unless their cells
would be poor. It also removes most faces above 70 degrees on these shapes.
The three shapes left have one top that the cut itself made L-shaped. Cutting
such tops in two was tried and not kept: it tangled cells on two other shapes.
FoehnCraft's 30 tests of the cut and the layers pass with both changes.

### Patch rims

A body can name the rims of patches that end inside a flat wall
(`WallBody::rims`), such as the opening of a duct in an end wall. The tops are
split along them before the columns grow. A point of the cut that is moved onto
a rim goes back if a cell there loses its shape, which was the open point of
the trial. Circles of 32 and 48 sides and squares, straight and turned, on 9,
14 and 20 cubes: opening and wall have their area to 1e-5 (before: a circle on
9 cubes was 5 % too large), no bad face, full layers.

Where two patches meet at an edge of the body, every wall face takes the patch
it lies on and not the one nearest to its top. On a turned box with a name for
each side, 14 cubes across, every side has its exact area (before: 3 % off).

**Seen on the way, not fixed:** a stack thinner than about half a cube (here
four layers, together 0.32 or 0.43 of one) cuts off sharp outer edges of a
body: 2 to 9 % of a side on the turned box with 14 and 16 cubes. The octree has to be fine enough
at such edges.

### Inner edges of the walls

Two faults found while the crate was put into `kofl mesh`:

- **Rows of small cells.** Along an inner edge a small cut cell joined the next
  small cell before a whole cube, and the row became one long cell. Other small
  cells now come last.
- **Bent faces between two layers.** Where a column goes round an inner edge,
  the face between two of its layers was one bent face, a fan that cuts through
  a thin cell beside it. It now stays in pieces where it lies off a plane by
  more than half the height of the cell above it. The wall keeps one face.

Measured on a room (the fluid inside a box) turned by 0 to 40 degrees, 10 to
18 cubes across, five layers from 0.01, 0.03 and 0.1 of a cube, 36 cases:

| | Cases with tangled cells | Tangled cells | Faces > 70° | Skewness > 0.9 |
|---|---:|---:|---:|---:|
| One bent face | 20 | 742 | 1,289 | 8,595 |
| In pieces | 11 | 198 | 887 | 12,202 |

Each piece counts as a skewed face of its own, which is where the higher last
number comes from. On the 175 round shapes the tangled cells stay as they were
(3 shapes), with skewed faces up from 4,190 to 5,161.

**Open:** 11 cases still have tangled cells; their cause is not known. And where a
sharp edge that stands into the fluid runs into a wall, columns fail once the
cubes are about as small as the stack.

## The cut as a core of `kofl mesh` (step 5)

Built 2027-01-01 as `mesher.core: hex_cut` (`crates/mesh-hexcut/`,
`mesh-engine/src/hex_cut.rs`). An octree with 2:1 balance over faces, edges and
corners; finer at curved walls (14 cubes round a circle, chord within the
tolerance), at edges that stand into the fluid (cubes up to two stacks), in
gaps and at size sources. Each flat patch without layers is cut first as an
exact plane, continued beyond its border where the part ends there. Then
`mesh-cut` makes the layers. If the volume or a patch area misses the limit,
the cubes at curved walls are halved, twice at most. `rim_size` is not used.

**Furnace, through `kofl mesh`** (real STL, one tube, `size.max` 0.0625, three
layers from 4 mm, 4 processors, FoehnCraft's mesh check):

| | Median dual | Hex core today | `hex_cut`, `size.min` 0.06 | `hex_cut`, `size.min` 0.03 |
|---|---:|---:|---:|---:|
| Cells | 105,205 | 122,468 | 77,797 | 88,320 |
| Worst non-orthogonality | 84° | 89° | 77° | 76° |
| Faces above 70° | 163 | 327 | 29 | 12 |
| Faces with skewness above 0.9 | 18 | 39 | 739 | 260 |
| Tangled cells | 0 | 0 | 0 | 0 |
| Tube area | -1.3 % | not read | -2.2 % | -0.7 % |
| Build | 46 s | 29 s | 3.3 s | 3.8 s |

(The median dual was built beside another build.) With 0.03, one halving of
the cubes round the tube, all limits above are passed. With 0.06, the value
the median dual ran with, the faces above 70° miss the limit of 20; before
bent faces between layers stayed in pieces (below) they were 15 and the skewed
ones 305. FoehnCraft (branch of its pull request 675) reads the files and calls
them valid. No flow was computed on them.

**Not robust yet.** The pass does not hold for every setting of the furnace:
of 9 values of `size.max` between 0.055 and 0.072, one has 6 tangled cells and
one has 50 faces above 70°. With the default sizes of `kofl mesh` the elbow, the
tee, the T-junction and the quick-start junction are refused at the coarse
level for 3 to 100 tangled cells among 5,275 to 156,300, the Manifold for 259
among 361,135.

**Open: the corner where an edge that stands into the fluid runs into a wall.**
One top there bends round two inner edges and one outer edge. Its column fails
or is tangled. Finer cubes do not help. The cut would have to split such a top
along the bends.

### Tangled layer cells

Measured on round bodies given by a formula (spheres and cylinders with round
ends, turned by 0 to 40 degrees, 8 to 20 cubes across the box, five layers),
with the test of CORE-09, each face as it is stored:

| | Shapes | Shapes with tangled cells | Tangled cells in the worst shape |
|---|---:|---:|---:|
| As it came from FoehnCraft | 48 | 46 | 32 |
| Side faces joined only where the feet run straight (1 degree) | 48 | 15 | 9 |
| And no L-shaped columns on a bent wall | 48 | 1 | 5 |
| The same on more sizes and angles | 175 | 3 | 5 |

The second cause was not seen in the trial: a small column that joins a
neighbour can make an L-shaped wall face. Such a face is a fan about the mean
of its points, which lies outside the L; on a bent wall the fan cuts through
the faces beside it. Small columns now stay alone there unless their cells
would be poor. It also removes most faces above 70 degrees on these shapes.
The three shapes left have one top that the cut itself made L-shaped. Cutting
such tops in two was tried and not kept: it tangled cells on two other shapes.
FoehnCraft's 30 tests of the cut and the layers pass with both changes.

### Patch rims

A body can name the rims of patches that end inside a flat wall
(`WallBody::rims`), such as the opening of a duct in an end wall. The tops are
split along them before the columns grow. A point of the cut that is moved onto
a rim goes back if a cell there loses its shape, which was the open point of
the trial. Circles of 32 and 48 sides and squares, straight and turned, on 9,
14 and 20 cubes: opening and wall have their area to 1e-5 (before: a circle on
9 cubes was 5 % too large), no bad face, full layers.

Where two patches meet at an edge of the body, every wall face takes the patch
it lies on and not the one nearest to its top. On a turned box with a name for
each side, 14 cubes across, every side has its exact area (before: 3 % off).

**Seen on the way, not fixed:** a stack thinner than about half a cube (here
four layers, together 0.32 or 0.43 of one) cuts off sharp outer edges of a
body: 2 to 9 % of a side on the turned box with 14 and 16 cubes. The octree has to be fine enough
at such edges.

### Inner edges of the walls

Two faults found while the crate was put into `kofl mesh`:

- **Rows of small cells.** Along an inner edge a small cut cell joined the next
  small cell before a whole cube, and the row became one long cell. Other small
  cells now come last.
- **Bent faces between two layers.** Where a column goes round an inner edge,
  the face between two of its layers was one bent face, a fan that cuts through
  a thin cell beside it. It now stays in pieces where it lies off a plane by
  more than half the height of the cell above it. The wall keeps one face.

Measured on a room (the fluid inside a box) turned by 0 to 40 degrees, 10 to
18 cubes across, five layers from 0.01, 0.03 and 0.1 of a cube, 36 cases:

| | Cases with tangled cells | Tangled cells | Faces > 70° | Skewness > 0.9 |
|---|---:|---:|---:|---:|
| One bent face | 20 | 742 | 1,289 | 8,595 |
| In pieces | 11 | 198 | 887 | 12,202 |

Each piece counts as a skewed face of its own, which is where the higher last
number comes from. On the 175 round shapes the tangled cells stay as they were
(3 shapes), with skewed faces up from 4,190 to 5,161.

**Open:** 11 cases still have tangled cells; their cause is not known. And where a
sharp edge that stands into the fluid runs into a wall, columns fail once the
cubes are about as small as the stack.

## Patents (LIC-16)

Searched 2027-01-01 on Google Patents. A search, not a legal assessment.

- [US 8,059,122 B1](https://patents.google.com/patent/US8059122B1/en) (US Air
  Force, listed active to September 2030): Cartesian mesh from an STL by rays
  from cell faces with a rule for hits on edges. Not used here: inside or
  outside comes from the signed distance. Today's hex core has a ray test
  (`hexcore.rs`) that is similar in part, without that rule; the cut makes it
  unnecessary.
- [US 6,445,390 B1](https://patents.google.com/patent/US6445390) (NASA, listed
  expired): Cartesian cells cut with triangles.

Nothing found seems to cover the cut at a smooth distance with columns grown
from the cut faces. FoehnCraft's own search of 2026-12-30 covers its layers.

## Sources

- Karman (1995), *Unstructured Cartesian/prismatic grid generation for complex
  geometries*, NASA CP-3291, [record](https://ntrs.nasa.gov/citations/19950022320).
- Wang, Chen, Hariharan, Przekwas & Grove (1999), AIAA paper 99-3300,
  [PDF](https://cfd.ku.edu/papers/aiaa-99-3300.pdf).
- STAR-CCM+ user guide, prism layer mesher (a copy read online, no source code).
- Barill, Dickson, Schmidt, Levin & Jacobson (2018), *Fast winding numbers for
  soups and clouds*.
- FoehnCraft's [L13 plan](https://github.com/chiefenne/Foehncraft/blob/main/docs/requirements/l13-immersed-boundary-plan.md).

Both papers were read through a reader that answers questions on the text, not
page by page.
