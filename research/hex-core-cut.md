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

### Tangled cells taken apart (2027-01-01)

Sorting the tangled cells of the elbow, tee, T-junction, quick-start junction
and Manifold gave three causes:

- **A bent face that is not convex** in a thin cell, most of them wall faces
  and faces between layers with an L shape. Its fan leaves the face and cuts
  through the faces beside it. `untangle` takes such a face apart into flat
  convex pieces, for both of its cells, and keeps the pieces only where fewer
  cells are tangled. No point moves. Two cells may share several faces, which
  the files say (FC-14).
- **A foot that left a sharp edge.** Over the edge round a hole, the plane of
  one side of the hole meets the plate beside the next side. Feet already on
  the edge were moved there. They now move only to where the wall really ends.
- **A wall face that runs back.** Round a slanted sharp edge the feet of one
  top can run along the edge there and back. That spike of the wall face has no
  area. It now closes, as the wedges over a straight edge always did.

Where a tangled cell stays, `LayerOptions::untangle` decides. KoflCraft refuses
such a mesh, so its core sets it: the spikes close, and the column is tried
another way for up to six rounds, with a thinner stack if nothing else helps.
The feet stay on the edges of the wall at first: without that, the sides of a
turned box lost up to 0.13 % of their area. Then the best mesh so far is taken,
so a tangled cell never costs the mesh. FoehnCraft's solver takes these cells
and leaves it off: with it, a fin on a plate took 7 rounds in place of 1, 93 %
of the wall in place of 100 % had the full stack, and another turned fin got a
cell that gives back its own value in the explicit part of the diffusion (1.00,
from where on the value grows, in place of 0.50).

The faces are taken apart only once the mesh has no other fault, and the faces
of a cell where the pieces make one stay whole.

| | Tangled cells before | After |
|---|---:|---:|
| 36 rooms | 198 in 11 cases | 0 |
| 175 round shapes | 27 in 6 cases | 0 |
| 72 rods with flat ends, 8 to 24 sides, 10 and 14 cubes, first layer 0.1 of a cube | about 2,800 in 72 cases | 12 in 10 cases |

The round shapes are a rebuilt set; the one of the first table was not kept.

**Open:** a plate with a hole on 10 cubes across, the hole 7 to 10 cubes' half
wide, keeps some tangled cells in most cases, and with first layers of 0.03 of
a cube about half of the turned ones have no valid mesh, as before. The octree
of `mesh-hexcut` makes the cubes at such edges finer, a uniform background does
not.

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
| Worst non-orthogonality | 84° | 89° | 70° | 60° |
| Faces above 70° | 163 | 327 | 14 | 0 |
| Faces with skewness above 0.9 | 18 | 39 | 0 | 0 |
| Tangled cells | 0 | 0 | 0 | 0 |
| Tube area | -1.3 % | not read | -2.2 % | -0.7 % |
| Build | 44 s | 29 s | 2.9 s | 3.3 s |

Both reports now take several faces between two cells as one face, as
FoehnCraft's solver does (it sums their area vectors). Counted one by one, as
the first version of this table did, the last two columns had 77° and 76°, 29
and 12 faces above 70°, and 739 and 260 skewed ones. All limits above are
passed with both. No flow was computed on these meshes.

**The other parts**, default sizes of `kofl mesh`, coarse level. All were
refused for tangled cells before; all files are valid in FoehnCraft's mesh
check, whose numbers for interior and wall faces these are:

| Part | Core | Cells | Worst | Faces > 70° | Skewness > 0.9 |
|---|---|---:|---:|---:|---:|
| Elbow | median dual | 5,514 | 82° | 8 | 5 |
| | `hex_cut` | 5,275 | 90° | 142 | 216 |
| Tee | median dual | 6,868 | 87° | 9 | 31 |
| | `hex_cut` | 11,163 | 90° | 415 | 881 |
| T-junction | median dual | 43,052 | 84° | 34 | 191 |
| | `hex_cut` | 115,041 | 69° | 0 | 0 |
| Quick-start junction | median dual | 80,399 | 87° | 29 | 202 |
| | `hex_cut` | 156,300 | 85° | 50 | 2 |
| Manifold | median dual | 61,543 | 87° | 130 | 57 |
| | `hex_cut` | 361,148 | 85° | 215 | 292 |
| Furnace, coarse defaults | median dual | 46,553 | 85° | 9 | 7 |
| | `hex_cut` | 200,262 | 90° | 227 | 371 |

The medium level of the first four and the furnace has no tangled cell either
(the Manifold was not run there).

**Two to six times the cells on curved walls.** The first build with the
default tolerance misses an area by 0.28 to 0.30 % where the limit is 0.2 %,
and because cubes only halve, the next one has about three times the cells
(T-junction 34,000, then 115,000). Asking for just as much finer as needed does
not help for the same reason. A wall face that follows the wall better than the
flat face of one cube would.

**Elbow and tee are poorer than the default.** Their stack is 0.05 of the
largest cube and 0.4 of the smallest; the bad faces are where the edges of the
branch or the corner stand into the fluid.

**Variants of the furnace.** Of 16 (cube 0.055 to 0.074, first layer 1 to 4 mm,
turned by 0 to 45 degrees) 14 have no tangled cell. Cube 0.072, and a first
layer of 1 mm, leave two each where the tube runs into the side walls.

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
