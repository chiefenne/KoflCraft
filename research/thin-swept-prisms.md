# Thin swept prisms: which solids can be swept, and how

M5b, step 4 (2026-12-24). MD-24 asks that a thin solid (a tube wall, a
baffle, a tube sheet) is swept from one of its faces to the face opposite
with at least three cells across, as poly-prisms whose ends are the dual
polygons of the interface triangulation, and that a part that cannot be
swept falls back with the reason said. This note has two parts: the check
of whether a solid can be swept, which is built
(`mesh_step::sweep::sweep`), and the plan for the mesher itself, which
is not.

## Part 1: can this solid be swept?

The table of regions ([mesh.md](../docs/mesh.md#a-step-assembly-the-table-of-regions))
calls a solid thin by its measured thickness against the cell size. Thin
is not enough: of the 13 thin solids of the heat exchanger the housing,
a 6 mm wall with two nozzles, has no pair of opposite faces to sweep
between. Before the check, the table promised swept prisms for it.

### Candidates

1. **The spread of the thickness on the triangles.** The thickness is
   already measured per surface triangle as the diameter of the largest
   inner ball (Ma, Bae and Choi, "3D medial axis point approximation
   using nearest neighbors and the normal field", The Visual Computer
   2012; `sizing::thickness`). A wall of one thickness has no spread, so:
   sweepable when the value a tenth of the surface lies above is within
   20 % of the value a tenth lies below. Needs no CAD faces, so it would
   also serve STL input.
2. **Face pairs on the CAD faces.** The face pairing of mid-surface
   abstraction (Rezayat, "Midsurface abstraction from 3D solid models:
   general theory and applications", Computer-Aided Design 1996): find
   two faces that are offsets of each other, then ask of every other face
   whether the sweep runs along it. The second half is the test the
   sweep tools of hex meshing make on their linking faces (Blacker, "The
   Cooper Tool", 5th International Meshing Roundtable 1996; Knupp,
   "Next-generation sweep tool", 7th IMR 1998; Staten, Canann and Owen,
   "BMSweep: locating interior nodes during sweeping", 7th IMR 1998). On
   analytic faces both halves are exact: two parallel planes with every
   other face a plane or cylinder upright on them (a plate), or two
   cylinders about one axis with every other face a plane across or
   through the axis (a tube wall).
3. **A shell around any thin body.** Take one side of the body as the
   base and build a prismatic shell with a bijective projection across it
   (Jiang, Schneider, Zorin and Panozzo, "Bijective projection in a
   shell", ACM Transactions on Graphics 2020; Porumbescu, Budge, Feng and
   Joy, "Shell maps", SIGGRAPH 2005). It needs no opposite face at all
   and would take the housing and the tank, nozzles and corners included.
   It is a mesher, not a check: whether it succeeds is known only after
   it ran, and the far side is then a projection of the near side's
   triangles that neighbours must conform to, on a surface that is not an
   offset. Kept as the candidate for walls the pairs cannot take, after
   the plain sweep works.

### Benchmark

The 23 solids of the STEP fixtures: the heat exchanger
(`SHELL_TUBE_HX_closed_fluid_domains.step`), the loose pipe case of the
flow-space tests (a tank of five walls, two pipes, a block) and the block
assemblies (`duct.step`, `block_on_block.step`). "Right" is what the
shape is: a tube, a plate and a block can be swept, the housing with its
nozzles and the tank cannot.

| Solids | thickness, 10 % to 90 % | 1: spread within 20 % | 2: face pairs | right |
|---|---|---|---|---|
| 7 tubes (3 mm wall) | 2.88 to 3.13 mm | swept | tube, 3.000 mm | both |
| housing with 2 nozzles | 5.89 to 6.14 mm | **swept** | refused: a free-form face of a nozzle | 2 |
| 2 tube sheets, 7 holes each | 6.00 to 11.52 mm | **not swept** | plate, 6.000 mm, 8 side faces | 2 |
| 3 baffles, cut, 7 holes each | 6.00 to 10.7 mm | **not swept** | plate, 6.000 mm, 11 side faces | 2 |
| tank, five walls of 5 mm | 5.00 to 7.48 mm | not swept | refused: the wall opposite | both |
| 2 pipes (1 mm wall) | 0.98 to 1.02 mm | swept | tube, 1.000 mm | both |
| block 10 × 10 × 4 mm | 4.00 to 10.0 mm | **not swept** | plate, 4 mm | 2 |
| 4 plates 2 × 1.4 × 0.2 m | 0.20 to 1.40 m | **not swept** | plate, 0.2 m | 2 |
| 2 blocks (one a cube) | 1.0 to 2.0 m, cube 1.0 m | one of two | plate | 2 |

Candidate 1 is right on 11 of 23 and wrong in both directions. A ball at
a plate's rim or beside a hole is stopped by the rim or the hole, not by
the face opposite, so every real plate has a spread; the housing's wall
has none, because its nozzles are a small part of its surface. The
spread measures how even a wall is, not whether it has two ends.
Candidate 2 is right on 23 of 23, costs nothing next to the thickness
measure (pairs of faces times faces of one body; the unit test that
reads the heat exchanger and checks four of its bodies runs in 0.01 s)
and gives the exact thickness and the faces to start from and end on, which the mesher
needs anyway.

### Outcome

Candidate 2 is built as `mesh_step::sweep::sweep(model, body, tol)`. It
reads the faces of the body as the file has them (the joined faces of an
assembly are cut along the contacts and belong to one of their two
bodies). Of several ways the thinnest is taken: a block has three. A
refusal names the thinnest way that was tried and its first face in the
way, so the tank is refused "as a plate 5 mm thick" at the wall
opposite, not as a block 80 mm thick at a pipe hole.

Limits, said in the table's reason and in `docs/features.toml`:

- Plates and tube walls only. A wall between two cones, two spheres or
  two offset free-form faces is not paired.
- A chamfer or fillet on the rim of a plate refuses it. The sweep tools
  above handle such rims by sweeping the larger side and letting the rim
  cells degenerate; that waits for a case that needs it.
- A body of several walls is not cut into sweepable pieces (the
  multi-sweep decomposition of White, Saigal and Owen, "CCSweep:
  automatic decomposition of multi-sweep volumes", Engineering with
  Computers 2004). The engineer can cut it in the CAD system; the reason
  says which face is in the way.
- STL input has no CAD faces. Candidate 1 is not a substitute, as the
  table shows; planes and cylinders would have to be fitted first.

## Part 2: the mesher (plan; the surface of step 2 is built)

How the polyhedral mesh of an assembly is made today, in the words this
plan needs: one triangulation carries the faces of all regions
([assembly-surface-mesh.md](assembly-surface-mesh.md)); a tetrahedral
scaffold takes every surface triangle as a constraint; each region's
cells are the median dual of its tetrahedra. Two regions conform at their
interface because both cut every interface triangle into the same three
quadrilaterals, one per corner (edge middles and the triangle's centre).

A swept solid leaves the scaffold. Its cells are the columns of the dual
of its start face: for every vertex of the start face's triangulation the
dual polygon round it, extruded through the thickness in `n` cells
(default 3). The rules that keep everything conformal:

1. **The far face is the image of the start face.** The triangulation of
   the start face is copied to the far face point by point: along the
   normal of a plate, along the radius of a tube. The far face is not
   remeshed on its own. Each column then ends in the dual polygon of the
   same vertex on the far side, which is exactly what the neighbour
   beyond the far face makes of those triangles.
2. **Side faces are structured strips.** A side face (a plate's rim, a
   hole's wall, a tube's end) is the rim edges of the start face times
   the `n` layers: one quadrilateral per rim edge and layer, split by a
   diagonal into two triangles for the neighbour's scaffold (as MD-25
   does for the faces of a block region).
3. **The neighbour's dual pieces nest in the strip.** The neighbour cuts
   each of the two triangles into three corner quadrilaterals. With the
   triangle "centre" taken on the middle line of the strip quadrilateral
   (a third of the way from its long side, where the centroid of each
   triangle lies along the sweep; across it the point is moved to the
   middle), the pieces of the left half belong to the column of the left
   rim vertex and the pieces of the right half to the column of the
   right one. The swept cell's side face is the union of those pieces;
   the polygon gets the extra points the neighbour needs, on straight
   edges. This is the same device as the split hex faces of MD-25.
4. **Order of surfaces.** The strips of one swept solid are imposed on
   the faces of its neighbours before those are triangulated: a baffle's
   hole wall puts its `n + 1` rings on the outside of the tube that
   passes through it. When that tube is swept too, its start face is the
   one that carries more imposed lines, and the image rule takes them to
   the other side. A cycle (two swept solids that each impose on the
   other's start and far face) falls back to polyhedral cells for one of
   them, with the reason in the table.
5. **Fallback.** Anything that fails (an image triangle that folds on a
   tube of small radius, a strip that does not close) makes that solid
   polyhedral again and says so in the report, as MD-24 asks.

On the heat exchanger the tubes pass through five plates each, so rule 4
decides the order: plates first (their hole walls are strips), then the
tubes from the outside in (the outside carries the plates' rings and the
shell-side fluid, the bore only the tube-side fluid).

### Steps

1. The check (this note, part 1): done.
2. Surface: image triangulation of the far face and structured side
   strips, with the imposed lines on neighbours. Its benchmark is the
   triangle count and the smallest angle on the heat exchanger against
   today's free triangulation of every face. Done, see "The surface as
   built" below.
3. Cells: the columns, their side faces from the neighbours' pieces, the
   weld with the scaffold regions (`verify::check_welded`). To be checked
   first: the wall layers of a fluid are already poly-prisms per wall
   vertex and layer (`duct/volume_dual.rs`), so a swept solid may be
   built as a region that is all layers and no core, its last row of
   points being the far face; new would then be only the side faces of
   rule 3.
4. End to end on the heat exchanger: three cells across every tube wall
   and plate, cell count and time against today's polyhedral fill, and
   FoehnCraft reads the mesh.

### The surface as built (step 2)

`mesh_algorithms::assembly_sweep::sweep_walls` works on the finished
surface mesh of the assembly (`AssemblyWall`), not inside the remesher:
the free triangulation is made as before, with one class per CAD face of
every solid to be swept, and then changed solid by solid. This differs
from rule 4 of the plan in one point: lines are not imposed on a
neighbour before it is triangulated; its free triangles are zipped to
the new points afterwards. The remesher stays untouched, and a solid
that fails costs nothing.

For one solid:

1. **Start end.** The end that already holds faces built by an earlier
   solid (a plate's hole walls on a tube's outside) is the start; with
   such faces on both ends the solid is refused. A solid with free ends
   starts from the end that is cut into more faces: the rims of its
   contacts are lines of that end, and only the image takes them to the
   other side. (The first version always took the first end; the floor
   of the duct fixture then lost the lines of the walls standing on it.
   The test found it.)
2. **Far face.** Every triangle of the start end is copied through the
   motion (along the normal by the thickness; along the radius from one
   cylinder to the other). The class of an image triangle is the class
   of the old far triangle closest to its centre, found per start face
   by a vote weighted with area; a start face whose image falls on
   several far faces with less than 90 % for one is refused.
3. **Side faces.** Every rim edge of the start end gets `n` quads up its
   column of points, each split by a diagonal into two triangles; the
   class is that of the closest old side triangle and has to be the same
   over all layers.
4. **Zip.** The triangles of faces that are not replaced but touched the
   old points of a changed line hang in the air. Each old point on such
   a line moves to the closest new point of the line, and where new
   points are left between two old neighbours, the triangle on that edge
   is fanned along the line. A move that folds a triangle (normal turned
   by more than 87 degrees) or changes a face built earlier refuses the
   solid. Lawson flips inside one face and one plane (10 degrees) then
   repair the long triangles of the fans.
5. **Proof per solid.** The change is made on a copy and kept only if
   the surface is as sound as before: no new open edge, no doubled
   triangle, every body and space still closed, every volume within
   5 %, every replaced face within 2 % of its area. Otherwise the solid
   stays as the free mesher made it and the answer says why.

The order over the solids: those whose ends are side faces of fewer
other swept solids first, so the plates of the heat exchanger come
before its tubes.

Benchmark, heat exchanger with caps, sizes 1.5 to 5.5 mm, three layers,
tolerance 0.27 mm (2026-12-24, Linux x86_64, cloud; the candidates are
the free surface and the swept one):

| | Free | Swept (7 tubes, 5 plates) |
|---|---|---|
| Points | 44,464 | 49,395 |
| Triangles | 91,778 | 101,664 |
| Smallest angle | 5.1° | 5.1° |
| Triangles under 10° | 9 | 9 |
| Triangles under 20° | 755 | 1,243 |
| Triangles under 30° | 4,561 | 8,818 |
| Open edges, bodies or spaces not closed | 0 | 0 |
| Largest change of a body's volume | | 0.6 % (a tube) |
| Time, remesh and sweep | about 27 s | about 27 s |

All twelve thin solids that pass the check of part 1 are swept. The
worst triangles are where they were (free-form faces of the housing);
the new ones under 30 degrees are strip triangles, 1 to 2 mm high and
up to 5.5 mm long, which is what three layers through 3 and 6 mm ask
for. The tubes'
volume changes because the bore now carries the points of the outside,
turned inwards: 0.5 % less on a 32-sided section. On the block fixtures
(`step-assemblies/duct.step`, `block_on_block.step`, `room.step`) every
plate is swept and every volume is exact.

Outcome: kept as the surface of step 3. Limits: the sweep runs after
the remesh, so the size field does not know the layers (a strip quad is
as long as the rim edge the free mesher chose); a far face keeps the
start face's resolution, also where its own neighbour wanted a finer
one; fan triangles on a neighbour are repaired by flips only, not by
moving points.

**Found on the way, for step 3.** With the cells still polyhedral, a
full mesh of the heat exchanger on this surface failed the solver rules
on 3 of 570,102 cells, each flat at a tube end. A strip quad is planar
and its four corners lie on one circle (a rectangle on a plate's rim, an
isosceles trapezoid on a tube's end), so the scaffold makes a flat
tetrahedron between its two diagonals. The scaffold removes such
tetrahedra on the outer hull by switching the wall's diagonal
(`drop_flat_wall_tetrahedra`), not on inner faces. Step 3 takes the
swept solids out of the tetrahedral scaffold; a flat tetrahedron on a
strip then has to end on the swept side, where it is dropped. For that
reason `kofl mesh` does not call the sweep yet.

The commercial thin meshers (the thin mesher of STAR-CCM+, the thin-volume
option of Fluent Meshing) are known here only from their public manuals:
prismatic layers through the thickness of thin solids, polyhedra
elsewhere. Nothing of theirs was read beyond that (LIC-12 to LIC-15).
