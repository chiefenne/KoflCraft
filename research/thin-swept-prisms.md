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

## Part 2: the mesher (the surface, step 2, and the cells, steps 3a and 3b, are built)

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
   weld with the scaffold regions. Done for plates (step 3a) and tube
   walls (step 3b), see "The cells as built" below.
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
reason `kofl mesh` did not call the sweep in step 2. (Step 3a keeps the
swept solids in the scaffold instead, and the scaffold now removes such
tetrahedra on inner surfaces too: see "The cells as built" below.)

### The cells as built (step 3a: plates)

Three ways to give a swept solid its cells were weighed (ALG-16). What
decided is a measurement of the scaffold, not a quality figure, so the
table has findings where a benchmark would have numbers.

| Candidate | What it is | Finding |
|---|---|---|
| A. The solid leaves the scaffold | Its faces are outer boundary of the tetrahedral scaffold; the neighbours are built against a hole (the plan above) | Every contact with a swept solid becomes a boundary patch that has to be welded back, and the outer boundary is treated differently from an inner surface (slip patches, the flat-wall rule). Not built |
| B. A region that is all layers | The layer code of the fluids (`duct/volume_dual.rs`) with the far face as the last row | The layers grow from a wall into a core of tetrahedra and end in the dual of that core; a swept solid has no core, and its side faces need the split faces of rule 3, which the layer code does not make. Not built |
| C. The solid stays in the scaffold as a region; its tetrahedra are taken out and its prisms are built as a block of their own | The scaffold only has to keep the faces of the solid; the block is welded to the neighbours like any two regions | Built. Works where the scaffold keeps the faces as drawn |

The measurement (heat exchanger, 1.5 to 5.5 mm, all twelve swept
surfaces given to the scaffold, 2026-12-24): the scaffold is a
conforming Delaunay tetrahedralisation, so a surface edge that is not
in the Delaunay tetrahedralisation of all points is split by a recovery
point, and a tie between two diagonals is flipped. It changed 9,255 of
102,442 surface triangles and added 734 surface points. On the plates
it kept every triangle of the two flat faces but two (on one baffle,
with two strip quads). On the tube walls it replaced 10 % of the
triangles of the start cylinder and 14 % of the far one: the wall is
3 mm thick under triangles of 5 mm, and the far triangles are the start
ones shrunk by the ratio of the radii. So plates can be built on the
scaffold as it is, and tube walls need a recovery that keeps the image
(step 3b, below).

As built, for a plate with `mesher: thin_prisms`:

1. **The plan** (`mesh_engine::swept_cells::plan`). After the scaffold
   is built, the faces of the solid are looked up in it by coordinates.
   A face against a neighbour with cells of the scaffold must be there
   as the surface mesh drew it; a strip quad may have either diagonal,
   and the one the scaffold has is the one the cells take. A face on
   the outer boundary, or against another swept solid, has no cells of
   the scaffold behind it and is taken from the surface mesh. A solid
   with a changed face is given back: the surface mesh and the scaffold
   are built again without its sweep, and the report says why.
2. **Flat faces between the columns** (`straighten_strips`). The
   neighbour puts the centre of each strip triangle where it likes
   within the triangle; the table of wall-corner moves
   (`duct::WallLift.faces`) puts the two centres of a strip quad on the
   line between the middles of its lower and upper edge. The face
   between the two columns at a rim edge runs along that line: edge
   middle, centre, middle of the diagonal, centre, edge middle.
3. **Out of the scaffold** (`prune`). After the surfaces between the
   regions are cracked, the tetrahedra of the swept solids are removed;
   a contact with a swept solid is then a boundary side of the
   neighbour, like a contact that is welded later.
4. **The block** (`mesh_algorithms::duct::swept::build`). At every
   point of the start face and every layer: the prism over the dual
   polygon of that point, which is the ring of small triangles (corner,
   edge middle, centre) that the neighbour's cell at that point lists
   too. The rows between the two ends are straight interpolations of
   the ends, point by point. The corners on a contact are taken from
   the neighbour's boundary points, so the two sides agree to the last
   bit and the weld by coordinates joins them; on the outer boundary
   and between two swept solids they come from the table of moves. The
   block passes the solver rules alone (`verify::check_edited`) before
   it is added to the mesh.

Two faults of the general mesher showed on the way and were fixed in
pull requests of their own: flat tetrahedra on inner surfaces
([flat-wall-recovery.md](flat-wall-recovery.md), #264) and boundary
faces of a cell that were merged only when all lay in one plane (#265).

Benchmark, duct fixture (`step-assemblies/duct.step`: four plates 0.2
thick round a fluid of 1 x 1 x 2, default sizes; the candidates are the
polyhedral fill of today and the sweep; FoehnCraft's `foehn mesh` reads
each mesh; 2026-12-24, Linux x86_64, cloud):

| | Polyhedral fill | Floor swept | All four swept |
|---|---|---|---|
| Cells | 1,563 | 1,636 | 2,059 |
| Cells in floor, roof, south, north | 142, 149, 108, 110 | 213, 149, 108, 110 | 333, 348, 162, 171 |
| Cells through a plate | 1 to 2 | 3 (floor) | 3 |
| Volume (exact 3.92) | 3.92 | 3.92 | 3.92 |
| Faces above 70° non-orthogonality | 1 | 1 | 0 |
| Largest non-orthogonality | 83.2° | 78.4° | 66.0° |
| Cells with negative volume | 0 | 0 | 0 |
| Time | about 1 s | about 1 s | about 1 s |

Benchmark, heat exchanger with caps, sizes 1.5 to 5.5 mm, tolerance
0.27 mm, swept prisms asked for the seven tubes and the five plates:

| | Polyhedral fill | Plates swept |
|---|---|---|
| Cells | 362,677 | 366,799 |
| Cells in tube_sheet_inlet, tube_sheet_outlet, baffle_1, baffle_3 | 1,005, 996, 779, 777 | 1,251, 1,263, 984, 990 |
| Cells through a plate (6 mm) | 1 to 2 | 3 |
| Faces above 70° non-orthogonality | 1,746 | 1,957 |
| Largest non-orthogonality | 87.2° | 88.6° |
| Cells with negative volume | 0 | 0 |
| Time, mesh and read-back | 139 s | 164 s |

Both tube sheets and two baffles are swept. The middle baffle is given
back (the scaffold changed a triangle of one of its contacts), which
costs the second surface and scaffold build that the time shows. The
seven tubes are held back before anything is built.

The sweep costs 211 faces above 70° (0.014 % of 1.5 million). 18 of
them are between two cells of a swept plate (12 in `tube_sheet_outlet`,
largest 79.5°, and 6 in `baffle_3`: the report counts them per block as
`inner_faces_above_70`), where a row of 2 mm stands on a rim edge of up
to 5.5 mm. The others are at the contacts of the plates or in the cells
beside them: the tubes, the housing and the fluids there now carry the
strips of the plates' rims and holes (rows of 2 mm) and the fans of the
zip. They were not separated further. A size field that knows the
layers (shorter rim edges where a strip stands) would address both.

Outcome: kept for plates. Limits: a plate that is given back costs a
second build; three cells across in rows of equal height; the sweep
runs after the remesh, so the size field does not know the layers.

### The cells as built (step 3b: tube walls)

What is different in a tube wall: its far end (the bore) is the image of
its start end (the outside) pressed together around the axis by the
ratio of the two radii, 7.5 mm to 10.5 mm on the tubes of the heat
exchanger.
Whether the conforming Delaunay scaffold keeps a surface edge depends on
the angles of the two triangles at it, and pressing changes them.
Measured on one tube: about 30 edges are Delaunay on the outside and
not on the bore (the two angles opposite the edge sum to 155 to 179° on
the outside and to 185 to 210° on the bore). The plain recovery mends
each end for itself and the image is lost. Three ways to keep it were
weighed (ALG-16):

| Candidate | What it is | Finding (heat exchanger, 1.5 to 5.5 mm, twelve swept solids) |
|---|---|---|
| A. Split by class | The edges of a swept solid are tied in classes: an edge of the start end, its image and its copies on the rows of the rim. When one of a class is missing in the tetrahedralization, all are split at the same share | Built and measured: does not end. The new point of the bore makes a neighbour of the outside non-Delaunay and the other way round; the edges halve pass after pass until the point limit |
| B. Turn in pairs, then split by class | Before any split, an edge inside the start end and its image are turned together when the other diagonals of both quadrilaterals are edges of the Delaunay tetrahedralization of the points: no new point, and the surface is the same sweep with other triangles. What is left is split as in A. A solid has a budget of one split per point of its start end, then it is let go and recovered as a plain surface | Built, chosen. Ends after 4 passes (194, 36, 7 and 2 classes): 160 pairs turned, 236 classes split, no solid let go |
| C. A start end that is Delaunay on both ends | The surface mesher keeps an edge of the start end only when the angle rule holds for it and for its image | Not built. It would move the work into the surface mesher and need no points in the scaffold; the candidate if B's splits turn out not to be robust |

The diagonal of a strip quadrilateral is a tie (four points on a circle
in a plane): the tetrahedralization may take either. Where the swept
solid needs the other one and both tetrahedra pairs exist, the four
tetrahedra round the diagonal are replaced by the four round the other
(the edge removal of Shewchuk 2002, *Two Discrete Optimization
Algorithms for the Topological Improvement of Tetrahedral Meshes*): 207
ties turned on the heat exchanger.

Without a swept solid the recovery does what it did before, in the same
order: the polyhedral mesh of the heat exchanger is the same to the
cell (362,677). That had to be restored once: sorting the classes
differently changed the numbering of the recovery points and with it
one cell.

Two more things had to change for the cells:

- **The check joins what the hand-off joins.** The hand-off writes the
  faces two cells share as one polygon. A first-layer cell of the water
  (0.1 mm high) shares all its wall triangles with one prism of the
  tube wall behind; joined on the curved bore they make a polygon whose
  fan bulges by more than the cell's height, so the cell is sound for
  the mesher and tangled in the file (4 of 420,573 cells, refused by
  the hand-off). The mesher's check (`verify::ExportedCheck`,
  `check_welded`) now joins the faces of a cell on the boundary patch
  of one swept solid before it judges the cell, and the split-again
  loop splits such a cell.
- **An old slip in the polyhedral cells** showed up here and was mended
  for itself: the side face of a corner piece took its winding from
  edge middles that the wall-corner move shifts, so over a flat
  tetrahedron it could be wound inwards. Two cells of 356,672 were
  open and the whole mesh fell back to flat wall faces.

Heat exchanger, 1.5 to 5.5 mm, read back by FoehnCraft (cells with a
face above 70° are counted per cell by the largest value of its faces):

| | Polyhedral fill | Tubes and plates swept |
|---|---|---|
| Cells | 362,677 | 407,729 (193,040 hexahedra, 214,683 polyhedra, 6 prisms) |
| Cells in the seven tube walls | 26,393 | 45,624 |
| Cells through a tube wall (3 mm) | 1 | 3 |
| Cells in the five plates | 4,326 | 5,433 |
| Faces above 70° non-orthogonality | 1,746 | 3,725 |
| Largest non-orthogonality | 87.2° | 88.3° |
| Faces above 70° between two cells of one swept solid | | 21 (12 in a tube sheet, 9 in two baffles; none in a tube wall, largest there 53 to 64°) |
| Cells with a face above 70°: tube walls | 2 | 42 |
| the same: plates | 9 | 0 |
| the same: housing | 262 | 272 |
| the same: air | 649 of 234,402 | 662 of 238,719 |
| the same: water | 1,122 of 79,297 | 3,627 of 99,258 |
| Cells with negative volume | 0 | 0 |
| Tetrahedralization of the scaffold | 8.6 s | 16.2 s |

All twelve solids are swept, the middle baffle too (it was given back
in step 3a; the paired turns keep its contact).

The cost is in the water. 2,647 of its steep cells are inside the bores
(346 with the polyhedral fill): 1,151 more than 1 mm from the wall and
1,208 in the band 0.35 to 0.6 mm from it, presumably where the core
meets the wall layers, against 275 and 53. The bore of a swept tube is not
meshed for itself any more: it has as many points as the outside, 0.71
times as far apart around the axis as along it, it repeats the rows of
2 mm of every baffle and tube sheet the tube passes through, and it
carries the images of the split points. That reading fits where the
cells are; no experiment separated the three. The candidate is the one
of step 3a: a size field that knows the sweep (the start end sized for
the middle radius, shorter rim edges where a strip stands).

Outcome: kept, since three regular cells through every tube wall are
what the heat transfer through it needs, and the mesh is valid. The
price in the fluid inside the tube is written in the manual, with the
way out (`"mesher": "polyhedral"` for the tubes). Limits: the water
quality above; no fast end to end test has a tube (the fixture writer
knows boxes and sheets, so the heat exchanger's full run is the test);
three cells across in rows of equal thickness.

### The start end of a tube wall (step 3c: fewer steep cells in the bore)

Where the cost in the water comes from was measured on the heat
exchanger (1.5 to 5.5 mm, read back by FoehnCraft), with four builds:
no solid swept, all twelve, the tubes alone, the plates alone (the last
stops at the hand-off for a reason of its own and is left out).

| Water cells with a face above 70° | None swept | Tubes swept | All swept |
|---|---|---|---|
| All | 1,122 | 2,960 | 3,627 |
| In the bores | 473 | 2,202 | 2,821 |

The three readings of step 3b were told apart:

- Not the rows of the plates: of the bore cells within 1 mm of a plate
  2.3 % are steep, of the others 4.7 %; with the plates left polyhedral
  the bores still have 2,202.
- Not the number of points: the bore of one tube has 1,890 points swept
  and 1,840 meshed for itself.
- The squeeze. The bore is the outside pressed together round the axis
  by 7.5 / 10.5: its edges are 0.70 times as long round the axis as
  along it (0.98 on the outside). The median dual is not kept by such a
  map: the face between the cells of two points stands square to their
  line only while the two triangles at the edge are alike on both
  sides, and a squeeze by s turns two lines that were square at 45° to
  the axis by 2 atan(1/s) - 90°, 18.9° here. Measured per face (angle
  between the face normal and the line of the two cell centres), by the
  direction of that line: median 19 to 20° at 15 to 45° from the axis
  and 4° across it, for the cells of the wall layers and for the cells
  above them alike; 4° in every direction with a bore meshed for
  itself. The steep faces are the tail of that: 330 between a layer
  cell and the cell above it, 480 between two cells above the layers,
  579 in the core (20, 21 and 189 with a free bore).

Candidates for sharing the squeeze between the two ends (ALG-16). The
start end is meshed in a measure of length in which it is even for a
radius between the two, `share` of the way from the start radius to the
far one (0: as before; 1: the far end is even and the start end carries
it all). This is the constant metric tensor of anisotropic remeshing
(for the general method see Lévy and Bonneel, *Variational anisotropic
surface meshing with Voronoi parallel linear enumeration*, 2012; here
only the lengths of the incremental remesher of Botsch and Kobbelt 2004
are measured in it).

| Candidate | What it is | Finding |
|---|---|---|
| Longer round the axis | Edges round the axis count less, so they come out longer | Fights the chord error, which limits just these edges: poorer triangles on the outside, steep air cells 713 to 1,205 at `share` 0.5 (water 2,960 to 1,941) |
| Shorter along the axis | Edges along the axis count more, edges round it as they are | Kept. More points (the mesh grows), no fight with the chord error |

Tubes swept, shorter along the axis:

| `share` | Bore: round over along | Outside | Steep water cells | Steep air cells | All steep cells | Cells |
|---|---|---|---|---|---|---|
| 0 | 0.70 | 0.98 | 2,960 | 713 | 3,977 | 395,068 |
| 0.35 | 0.76 | 1.06 | 2,132 | 701 | 3,180 | 417,664 |
| 0.5 | 0.78 | 1.09 | 1,952 | 921 | 3,176 | 431,651 |
| 0.7 | 0.83 | 1.16 | 1,625 | 992 | 2,930 | 450,394 |
| none swept | 0.97 | 0.98 | 1,122 | 649 | 2,044 | 362,677 |

The remesher answers the stretch only in part: at `share` 0.5 the two
sides should read 0.83 and 1.17 and read 0.78 and 1.09. Its edges may be
4/5 to 4/3 of their target, so a mesh inside that band is left alone,
and its pass for the chord error splits the longest edge of a facet by
plain length, which on a round face decides the final size. A round bar
with lengths along the axis counted twice gets edges a fifth shorter
along the axis, not half. A remesher that follows the measure fully
would need that pass and the target size brought in line; not done.

All twelve solids swept: `share` 0.35 gives 2,173 steep water cells
(3,627 before), 3,269 steep cells in all (4,603), 429,127 cells
(407,729), and the tube walls themselves 4 steep cells (42). `share`
0.5 and 0.7 stop at the hand-off ("cells share 6 faces that do not merge
into one polygon"), a fault of the cells beside a swept solid that the
new surface only meets; 0.85 with the tubes alone stops in the check of
one tube's block. Both are being mended for themselves.

Measured again on the main that cuts the columns of a block which
fail its check into sectors (64 to 73 columns of a tube, all at its
rims): `share` 0.35 gives 2,146 steep water cells of 99,901 (3,630 of
98,791 before), 3,256 steep cells in all (4,611), 433,382 cells
(411,863), 818 steep air cells (665), and 3 min 22 s (3 min 45 s). The
tubes alone swept stop at the hand-off on that main with and without
the new surface (one cell with a folded face between a swept cell and
its neighbour), so the table above cannot be measured again yet.

Outcome: `START_SHARE` 0.35, the largest setting that builds the heat
exchanger today; the table says a larger one is better for the water
and should be tried again when the hand-off fault is mended. Sharing
the squeeze does not bring the water back to the 1,122 of a bore meshed
for itself: a tube wall with a bore of 0.71 of its outside keeps a
squeeze of that size between its two ends however it is shared. What is
left would need cells above the wall layers that cope with squeezed
triangles (not looked into), or polyhedral cells in such a thick wall.

### Faces joined per pair of cells (after step 3c)

The hand-off writes one face between two cells (`merge_shared`), and a
solver takes that face as the fan of triangles from the mean of its
corners. A prism lists its surface as small triangles, so what it
shares with one cell across is a set of pieces that becomes one polygon
in the file. On a curved wall with an uneven surface mesh the fan of
such a polygon can fold over and pass through itself: the cell is sound
piece by piece and tangled in the file. Two runs of the heat exchanger
ended so at the hand-off, each for one cell in more than 400,000: a
first-layer prism of a tube wall beside a baffle cell that the dual had
split in three (wall at 0.135 mm tolerance, tubes swept), and a prism
of a tube wall beside the rim prisms of a swept baffle (a strip
quadrilateral 0.33 mm wide beside one of 2.57 mm).

Three ways to keep such cells out were weighed:

| Candidate | What it is | Finding |
|---|---|---|
| A. Rules on the surface | Mark the points where a neighbour is parted (a split cell, a rim that bends, an end on another swept solid) and cut the columns there in any case | Was built first (the `parted` flags). Cuts 64 to 80 columns per tube of the heat exchanger and still misses the two cells above: the rules name places, not the faces that fold |
| B. Judge the block as written | Name the cell across every small triangle; judge every prism with its pieces joined per cell across, and every cell across with its pieces joined per prism; cut a column only where a cell fails so | Built, chosen. One column cut in the seven tubes of the first run, seven in the twelve solids of the second, no tangled cell |
| C. Keep the pieces as faces | Write several faces between two cells | Not built: FoehnCraft and most finite-volume solvers take one face per pair of cells |

As built: the cell across a small triangle (surface triangle, corner,
edge middle) is the owner of the neighbour's boundary face with the
same three corners, found by coordinates within the weld's reach; on a
contact with a swept solid that is built later it is the cell that
solid will have there before any cut (column of the point; layer 0 on
its start end, the last on its far end, the layer of the strip on its
rim). `verify::check_edited_joined` joins the pieces of one prism and
one cell across with the hand-off's own merge and applies the solver
rules; pieces that do not make one polygon fail, as the hand-off would
refuse them. `swept::Beside` holds the face table of the mesh and judges
the cells across the block the same way, since a folded face can tangle
the cell across and not the prism; only a cell that passed with its
faces joined per side, as the dual judged it, counts. A failing column
is cut from its point into the fewest sectors, then into one sector per
corner of a start triangle, then into one per small triangle, whose
faces on the two ends are flat; the block is built and judged again
after each step. A column that is not cut is built as before.

Limits: a solid built before another is judged against the cells that
one is planned to have, not those it gets when its own columns are cut
(the later solid is judged against the real cells of the earlier one).
A cell of the dual beside a swept rim is still judged by the dual with
its faces joined per side; where that differs from the file, the swept
column is cut afterwards, the dual's cell is not split. The hand-off's
own check stays the last word.

### Rows along a thick solid, and short rim edges (2026-12-25)

Two sources of faces above 70 degrees that are not the squeeze of step
3c, both on the sides of a swept solid, where its strips are the start
triangles or the wall of its neighbour.

**Three rows along a thick solid.** `domain.propose` suggests swept
prisms for the block of `two_tubes_in_block.step`: thin between its
bores and its outside (10.8 mm, under 4 cells), but swept along its
bores, 40 mm. Three rows of 13.3 mm on rim edges of 0.8 mm are needles;
the tube walls are swept from them and the fluids stand on the same
pattern in the bores. Candidates:

1. Do not sweep such a solid (propose polyhedral cells; refuse the ask).
   The mesh of before, 54,375 cells with the tubes swept; an engineer who
   asks for the block swept gets a refusal.
2. Rows by the largest cell size (`size.max`, 2.87 mm: 14 rows). The
   rim edges at the bores are a quarter of that.
3. Rows by the edges of the rim: no row taller than a set number of
   median rim edges, never fewer rows than asked.

Built: candidate 3 (`assembly_sweep::rows_for`, `ROW_ASPECT`), since the
strip triangles then have the shape of the free mesh whatever the sizes
are. Measured on the two tubes with block and tube walls swept, the
whole mesh read back by FoehnCraft:

| rows of the block | row / median rim edge | cells | faces above 70° | time |
|---|---|---|---|---|
| 3 (before) | 16.7 | 80,164 | 56,005 | 112 s |
| 14 (candidate 2) | 3.6 | 29,087 | 5,863 | 19 s |
| 17 | 3 | 29,146 | 1,555 | 17 s |
| 25 | 2 | 38,904 | 226 | 21 s |
| 29 | 1.72 | 44,150 | 83 | 19 s |
| 33 (built) | 1.5 | 49,944 | 81 | 20 s |
| 40 | 1.25 | 59,952 | 93 | 24 s |
| 50 | 1 | 74,570 | 219 | 28 s |

With three rows each tube wall had 2,616 inner faces above 70 degrees
(worst 86.6); from 29 rows on it has none. A thin plate keeps three
rows: 1.5 is taken, not 1.72, to stay off the rise towards 2. Other
swept fixtures: the plate of `tube_through_plate` gets 4 rows (48 to 19
faces above 70 degrees in the whole mesh), the collar on its shaft 5
(24 to 0), the sleeve round its shaft 5 (23 to 17); tube walls, gasket
and fins keep 3 and their meshes. The proposal names the way of such a
solid and its rows in place of "3 cells across".

**A short rim edge.** On the heat exchanger meshed finer (limit 0.5 %)
six columns of one tube were cut into sectors, with 35 inner faces
above 70 degrees (worst 85.2). They stand on strips of a baffle of
0.33 mm by 2 mm: one rim edge of the baffle's hole is 0.33 mm long
beside edges of 2.1 mm. The surface mesher made it: its segment rule
(no facet apex in the diametral ball of a feature edge, Ruppert 1995,
Chew 1993) split a rim edge of 2.49 mm at the foot of an apex 0.84 mm
off it, 0.33 mm from its end. Candidates:

1. Merge short rim edges in the sweep. The apex is in the ball of the
   merged edge again, which the rule is there to prevent (the edge may
   then be missing in the tetrahedra).
2. Split in the middle always (the split of Ruppert and Chew). Mends
   the tube (no column cut, worst angle 55.1), but changes every
   polyhedral mesh a little, and not for the better on the fixtures:
   faces above 70 degrees of 22 default meshes together 1,044 to 1,184,
   the finned tube 507 to 640.
3. Split in the middle only where the foot is nearer to an end than a
   share of the edge and the middle frees both halves; at the foot
   otherwise, as before.

Built: candidate 3 (`remesh::ball_split`, `SHORT_PIECE`). The share:

| share | heat exchanger, columns cut / steep inner faces | default meshes that change (of 23) |
|---|---|---|
| none (before) | 8 / 35 | - |
| a third | 1 / 0 | 14, finned tube 507 to 579 |
| a quarter | not run | finned tube 507 to 557, tee 30 to 43 |
| a fifth (built) | 0 / 0 | 1 (`valve_closed`, 212 to 220) |
| all (candidate 2) | 0 / 0 | 16, finned tube 507 to 640 |

At a fifth the finer heat exchanger has no cut column in any of its
twelve swept solids, their worst inner angle is 68.1 degrees (a baffle;
59.4 in the tubes), and 22 of the 23 default meshes have the cells and
the steep faces they had.

### The cells on a narrow strip, and the end a plate starts from (2026-12-26)

At default sizes (rim edges of about 1.1 mm, the tubes' faces meshed
finer once for their volume) the report of the heat exchanger with all
solids swept showed 18 columns cut and 98 inner faces above 70 degrees
(worst 82.4) in four of its seven tubes, and its outlet tube sheet was
not swept.

**The count.** `inner_faces_above_70` judged every ring two cells of a
block share on its own. The solver file has one face per pair of cells
(the hand-off joins the rings), and a face of two rings at an angle to
each other can be square to the line between its cells where each ring
alone is not. The count now sums the rings per pair of cells
(`swept::Block::inner_non_orthogonality`), and the numbers below are
FoehnCraft's, by zone, from the file. Read so, the old mesh has
92 cells with a face above 70 degrees in its tubes, in all seven and
not in four.

**The cells on a narrow strip.** A trace of every cut column and steep
ring put all of them on strips of a plate on a tube whose rim edge is
0.21 to 0.5 mm long, under rows of 2 mm (tube sheets) or 1.5 mm
(baffles). Such edges are still made: the segment rule splits at the
foot from a fifth of the edge on (above), and the recovery of the
scaffold splits a rim edge between a quarter and three quarters. The
cause is not the edge but where the cells meet on its strip.

The tube has the strip in its start end, so it has a cell at every
corner of a strip quadrilateral (a, b below, a', b' above, diagonal a to
b'), and the cells are told by the centres of the two triangles: the
cells at a and b' share the face between the two centres, the cells at a
and a' the face from the middle of their edge to the upper centre. The
centres were put a third and two thirds up the middle line of the
quadrilateral, so that the face between the plate's two columns is
flat. On a strip of width w under a row of height h the face between a
and b' then stands along the middle line, at atan(h / w) to the line
between its cells (63 degrees at h = 2 w, above 70 from h = 2.75 w on,
84 at 0.2 by 2 mm), and the half of the face between a and a' that lies
in the strip leans by atan(h / 3 w).

The Voronoi cells of the four corners of a rectangle meet in its
middle: the face between a and b' has no area there, and every other
face is square to the line between its cells. That is the dual the
centres should be near (the circumcentric dual; Mullen, Memari, de Goes
and Desbrun, HOT: Hodge-optimized triangulations, SIGGRAPH 2011, treat
the choice of dual points for such orthogonality in general). The two
centres cannot be one point without faces of no area, so they are put
on the line through the middle that is square to the diagonal, each
t w h / sqrt(w² + h²) from the middle on its own side of the diagonal
(t times the width of a narrow strip).
Candidates, measured with the settings `domain.propose` suggests, the
whole mesh read back by FoehnCraft (cells with a face above 70 degrees
by zone; the worst angle of a tube is the report's, between two of its
cells):

| centres | tube through plate: tube / water | columns cut in the tube | two tubes in block: worst in a tube | finned tube, faces above 70° |
|---|---|---|---|---|
| a third up the middle line (before) | 4 / 26 | 4 | 56° | 480 |
| square to the diagonal, t = 1/3 | 0 / 26 | 0 | 46° | 484 |
| t = 0.2 | 0 / 26 | 0 | not run | not run |
| t = 0.1 (built) | 0 / 26 | 0 | 40° | 471 |
| t = 0.1 on the strip and on its image on the bore | 0 / 38 | 0 | 10° | not run |

Collar and sleeve (no strip in a start end) keep their cells and steep
faces at every t. Built: t = 0.1 on the strip
(`swept_cells::straighten_strips`, `STRIP_CENTRE`). The face between the
plate's two columns now has a step of a tenth of the strip's width at
most; at a third up the middle line it had none, with the centroids
(before the centres were moved at all) a sixth.

The image of the strip on the bore keeps its centres at the centroids,
so the tube's faces lean more from row to row towards the bore. The
last candidate mends that too (the tube's own worst angle on the two
tubes in a block goes to 10 degrees), but the bore is the wall of a
fluid whose layers stand over the centroids of its triangles: the lean
moves from the tube's innermost row into the water's first layer, and
the water of the tube through a plate has 38 cells with a steep face in
place of 26. A tube wall conducts; the layer beside it carries the
gradient the mesh is made for. Not built.

**The end a plate starts from.** The outlet tube sheet was refused with
"a neighbour's point on its far rim is far from every point of the
sweep". Its two ends are one face each, both free, and the first was
taken: the header side, with 436 points on its rim against 521 on the
shell side. The free faces beside the far end are zipped to the image of
the start rim, each old point to the nearest new one within the longest
of its edges on the line; 314 old points had no twin, and where the two
rims are alike but for one point that point lies exactly one edge from
the twin of its neighbour, so rounding decided. The inlet sheet
happened to start from its finer side (516 against 431) and was swept.
Built: a point one edge from the sweep is within reach to rounding
(`assembly_sweep::within_reach`, `REACH_ROOM`), and a plate with two
free ends of as many faces starts from its second end where that has
more than a tenth more points on its rim (`finer_end`, `rim_points`).
With "more points" alone a baffle with 424 points on one end and 420 on
the other turned round as well, for nothing. A tube keeps its start
end: its start faces are meshed for the sweep before the surface exists
(step 3c).

Heat exchanger at default sizes, all twelve solids asked swept, read
back by FoehnCraft:

| | before | now |
|---|---|---|
| solids swept | 11 of 12 | 12 of 12 |
| columns cut in the tubes | 18 | 14 |
| tube cells with a face above 70° (of 253,000) | 92 | 28 |
| the same in the two tube sheets and three baffles | 42 | 12 |
| in the housing (polyhedral cells) | 83 | 144 |
| in the water (of 432,000) | 2,474 | 3,129 |
| in the air (of 423,000) | 2,132 | 2,245 |
| cells | 1,180,464 | 1,183,050 |
| faces above 70° in the whole mesh | 3,344 | 3,939 |
| time, memory held at most | 1,085 s, 5.5 GB | 1,155 s, 5.5 GB |

Four tubes have no cell with a steep face, three keep 7, 8 and 13 on
the columns that are still cut (the narrowest strips). The solids are
better and the mesh as a whole is not: the water has 655 more cells
with a steep face, and they lie in the bore of the tubes inside the
outlet tube sheet, the sheet that is swept now. Counted in the water of
the bores within the thickness of a sheet, more than 1 mm from the tube
mouth:

| sheet | swept | water cells with a face above 70° there |
|---|---|---|
| outlet, before | no | 9 |
| inlet, before | yes | 106 |
| inlet, now | yes | 166 |
| outlet, now | yes | 297 |

They are not at the wall but one to two cells off it (1 to 3 mm from a
bore of 8 mm radius), where the wall layers end. The tube takes the
strips of a swept plate into its start end, so its bore carries their
image: four rings of right-angled triangles in place of a free mesh.
Why the cells above the layers answer that with steep faces is not
found; the coarse mesh of the recipe, where both sheets were swept
before, is the same before and now in every zone (water 2,195 and 2,187
of 99,900, air 859 and 863), so the centres of the strips are not the
cause. At the tube mouths themselves (the 2 mm of the header beside the
sheet) the water has 450 to 560 such cells per sheet, swept or not.
Between two runs that differ by the start end of one baffle alone the
water's count moved by 190 (2,938 and 3,129), which is the size of the
scatter to read these numbers with.

### The spacing of the interior beside the wall (2026-12-26)

The cause of those water cells is found, and it is not in the swept
solids. It is in the tetrahedral scaffold of the fluid, and it holds for
every wall.

**What happens.** The steep water cells are core cells, in the first
ring of inner points above the wall layers. They are the small pieces
(five or six faces) that the mesher splits off a core cell that passes
through itself or fails the face pyramids as exported (CORE-09,
`volume_dual::split_invalid`), and the neighbours of those pieces. The
plain median dual of the same scaffold has no face above 53° there, and
the tetrahedra are well shaped. Traced on a test bed (the heat
exchanger's tube through a sheet of 6 mm, at the heat exchanger's
default sizes, 7 s a run): 25 core cells split, 10 of them inside the
swept plate, 13 steep water cells inside the plate, none with the plate
left unswept.

**Why there.** The refinement of the interior (step 4 of
`scaffold.rs`, Shewchuk 1998) inserts the circumcentre of a tetrahedron
whose circumradius is above the local size, and the size grows from the
wall, where each wall triangle asked for its mean edge length. A
tetrahedron with a circumradius of one edge length has edges up to 1.63
times that length, so the inner points stood well wider apart than the
wall's points. Inside a swept plate the bore carries the plate's rings:
64 points round, 0.78 mm apart, in rows of 1.5 mm, which are narrow
right-angled triangles with a mean edge of 1.3 mm. One inner point then
faced 11 to 13 wall points. Its dual cell has that many merged faces
towards the wall, each bent over several triangles, and a bent face
that is fanned from its centre cuts a neighbouring face: the cell is
tangled and is split. More rows made it worse, not better (rows 3 /
1.5 / 1.2 / 1.0 times the rim edge: 24 / 35 / 58 / 105 steep water
cells on the test bed), which rules out the height of the rows as the
cause.

The size at the wall is the local feature size of the sizing fields of
the graphics literature (Alliez, Cohen-Steiner, Yvinec & Desbrun 2005,
*Variational tetrahedral meshing*: the size at x is the least of K
times the distance to a boundary point plus the feature size there;
Tournois, Wormser, Alliez & Desbrun 2009, *Interleaving Delaunay
refinement and optimization for practical isotropic tetrahedron mesh
generation*). The envelope here is the same form; what was wrong is the
value taken at the wall.

**Candidates (ALG-16).** The spacing a wall triangle asks for, tried on
the coarse heat exchanger with all twelve solids swept (2.4 minutes a
run, read back by FoehnCraft; cells with a face above 70° by zone,
faces above 70° in the whole mesh):

| spacing beside a wall triangle | water | air | housing | faces | cells |
|---|---|---|---|---|---|
| mean edge (before) | 2,187 | 863 | 42 | 1,956 | 428,914 |
| 0.9 of the mean edge | 1,442 | 683 | 64 | 1,377 | 429,189 |
| 0.81 | 1,147 | 684 | 41 | 1,152 | 431,983 |
| 0.8 | 1,148 | 775 | 33 | 1,237 | 432,534 |
| 0.79 | 1,145 | 850 | 71 | 1,311 | 433,367 |
| 0.7 | 942 | 1,269 | 65 | 1,440 | 440,275 |
| shortest edge | 1,061 | 1,233 | 50 | 1,503 | 435,726 |
| shortest edge, at least half the mean | 1,079 | 1,175 | 60 | 1,486 | 435,029 |
| 0.8 of the mean, the shortest edge where less | 1,088 | 1,137 | 51 | 1,456 | 436,663 |
| **0.8 of the mean, 1.2 times the shortest where less** | **1,054** | **829** | **71** | **1,214** | **434,178** |

Three things show. A share of the mean edge mends most of the water
(inner points nearer to the spacing of the wall, everywhere), and the
air does not pay down to 0.8; at 0.7 it does. The shortest edge of
every triangle is as good for the water and costs the air 300 to 400
cells: on an ordinary surface the shortest edges of neighbouring
triangles differ by a third, and the spacing of the interior jumps with
them. And the three runs at 0.79, 0.8 and 0.81 differ by 170 air cells
and 3 water cells, which is the scatter of these counts: the water's
gain is far above it, the differences in the air between the rules that
do not use the shortest edge are within it.

A share alone leaves the narrow strips, though. A block with two swept
tubes has 81 faces above 70° with the mean edge, 88 with 0.8 of it, and
0, 9, 7 and 30 where the shortest edge is taken at 1.0, 1.1, 1.2 and
1.3 times its length whenever that is less than 0.8 of the mean. At 1.2
the rule touches a triangle whose shortest edge is under two thirds of
its mean edge: the strips, not the half squares of an ordinary surface
(shortest edge 0.88 of the mean).

Ten small meshes (six assemblies with their solids swept as proposed,
four at defaults), faces above 70° in sum: mean edge 882, shortest edge
735, shortest edge with the floor 716, 0.8 of the mean 994. They move
by 20 between rules that are nearly the same and were not used to
choose between them. One of them is worse with every rule that looks at
the shortest edge (a shaft in a swept sleeve: 17, then 38 to 54): all
its steep cells sit at one end of the shaft, where 33 cells are split
with the old spacing already and 2 at the other end, with a surface
that is alike at both. The cause is not found.

**Built.** `scaffold::wall_spacing`: 0.8 of the mean edge
(`INNER_SHARE`), 1.2 times the shortest edge where that is less
(`NARROW_SHARE`), never below half the mean edge (`NARROW_FLOOR`, so a
needle does not fill the interior with points). Most meshes have 1 to 8
per cent more cells.

Heat exchanger at default sizes, all twelve solids swept, read back by
FoehnCraft:

| | before | now |
|---|---|---|
| water cells with a face above 70° | 3,129 of 432,885 | 2,218 of 451,944 |
| air cells | 2,245 | 1,925 |
| housing cells | 144 | 57 |
| tube, sheet and baffle cells | 28 and 12 | 28 and 13 |
| faces above 70° in the whole mesh | 3,939 | 3,038 |
| cells | 1,183,050 | 1,232,130 |
| water inside the inlet tube sheet | 166 | 77 |
| water inside the outlet tube sheet | 297 | 182 |
| time | 1,155 s | 954 s |

An earlier run with the shortest edge and the floor alone left 24 and
263 inside the two sheets (2,432 water cells in all), so the counts
inside one sheet move by 50 to 80 between rules that are nearly alike,
and their sum does not: 463 before, 287 and 259 with the two rules.

**What is left inside the sheets** has a second cause. The steep
water cells there sit over a few very narrow strips: round the centre
tube the rings of the outlet sheet have 66 points, not 64, and two of
the edges between them are 0.21 and 0.32 mm long among edges of 0.96 mm
(0.15 and 0.23 mm on the bore). Each such strip has 30 to 120 steep
water cells in its sector of the bore, with the old spacing and the new
alike; the outlet sheet has six of them on its seven tubes, the inlet
sheet one. They come from the surface: a vertex of the tube's outside
0.33 mm from the rim of the plate's hole lies in the ball of a rim
edge, and the segment rule splits the edge at the foot of that vertex
(`remesh::ball_split`), here at 0.34 and 0.22 of the edge, outside the
outer fifth in which the split goes to the middle. The same strips
carry the 14 columns of the tubes that are still cut. Mended in the
next section.

**An older weakness the closer points met.** On GitHub's machine the
duct with two walls at 40° of the command-line tests ended with
"inverted scaffold tetrahedron after wall offset"; here it meshed.
With its height moved by 1e-13 to 40e-13 the same duct failed here in
2 of 40 tries with the closer inner points and in none of 40 before.
The tetrahedron that stayed turned over stands on the outlet, 0.08
below the edge: one point inside the cap, one on the cap's rim, one on
the wall, one inside. The cap shrinks by a similarity about its centre,
so beside the sharp edge its points move nearly three layer stacks
along the walls (the stack over the sine of 20°). The rounds of the
wall offset lowered the share of the three surface points to the least
(0.02), and the rim point and the wall point then hardly moved; the
point inside the cap moved its whole way whatever its share
(`front::advance` gave it the full similarity) and passed them. Mend:
a point inside a cap moves by the share it is limited to
(`front::cap_share`). Both failing ducts then mesh in the seven rounds
the others need, and all 40 mesh. The rule holds for every mesh with
wall layers at an opening; it changes a mesh only where a round of the
wall offset reaches a point inside a cap.

### Rim edges split near their middle, and a plate tried from its other end (2026-12-26)

**The split of a rim edge.** The segment rule (Ruppert 1995, Chew 1993)
splits a feature edge whose ball holds the apex of a triangle beside
it. Any split point that leaves the apex in the ball of neither piece
will do. With the apex at the share f along the edge and h edge lengths
off it, those points run from f - h²/(1 - f) to f + h²/f; the foot of
the apex (f) is always among them, the middle of the edge only where
the apex is far enough off. The rule of 2026-12-25 (candidate 3 above)
took the middle where the foot was in an outer fifth and the middle
freed both halves, and the foot otherwise. The two rim edges that made
the narrow strips of the tube sheets had their feet at 0.34 and 0.22 of
the edge: outside the outer fifth, so the foot was kept, though for the
first the middle frees both halves.

Built: `remesh::even_split` returns the point of that range nearest to
the middle of the edge, nine tenths of the way to its end at most
(`FREE_SHARE`, so that the apex stays out of both balls after the new
point is put on its curve). Where the middle frees, it is the middle;
where it does not, the split still goes from the foot towards the
middle as far as the apex allows. It is used for the walls of
assemblies (`RemeshOptions::complex`), where the strips are: a hole of
one body with the points of another body close beside its rim. The
wall of a single part keeps the rule of 2026-12-25 (`ball_split`).
Used for every surface the new split moved three tests of single
ducts from STL that stand at an edge of their own: a forked duct
shifted by 0.096 of its width ended with "inverted scaffold
tetrahedron after wall offset", the proposal for a furnace chamber
lost its obstacle, and the merges on the elbow moved. None of them has
a strip to mend, so they keep the split they were built on.

Candidate 2 above (always the middle where it frees) was put aside the
day before for the 22 default meshes of the fixtures: 1,044 to 1,184
faces above 70° in sum, the finned tube 507 to 640. Measured again with
the interior spaced as in the last section, 24 fixtures at default
settings, the new split against the old: 1,270 to 1,153 faces above
70° in sum, 16 meshes change, the finned tube 595 to 488, the tee 29 to
48, the block with two tubes 0 to 7. The differences of single meshes
are of the size of their scatter in both measurements, and the sum
does not speak against the split any more (measured with the split
on every surface; the fixtures are assemblies, so the narrowed rule
gives the same meshes). The six assemblies with
swept solids: 560 to 575 in sum. The coarse heat exchanger, which has
no such strip: 1,214 to 1,280 faces, water 1,054 to 1,096, air 829 to
917, tubes and plates as before; within the scatter of the last
section.

**A plate refused from one end.** With the rim edges split anew the
inlet tube sheet of the heat exchanger was refused at default sizes: "a
triangle beside its far rim folds when it takes the points of the
sweep". The free faces beside the far end of a plate have to take the
points of the sweep, and one of them folded over that. The sheet then
got polyhedral cells, 18 of them with a face above 70°. A plate whose
two ends are free and cut into as many faces can start from either end
(that is what `finer_end` chooses between), so `sweep_walls` now tries
a refused sweep a second time from the other end, on a fresh copy of
the surface, and keeps the first reason where both are refused. The
inlet sheet is swept on its second try, from the end with fewer points
on its rim (433 rim edges, three rows).

Heat exchanger at default sizes, all twelve solids swept, read back by
FoehnCraft:

| | spacing alone (last section) | with the split, one try | with the split and the second try |
|---|---|---|---|
| solids swept | 12 | 11 (inlet sheet refused) | 12 |
| columns cut in the tubes | 14 | 1 | 2 |
| tube cells with a face above 70° | 28 | 6 | 0 |
| the same in the sheets and baffles | 13 | 32 | 14 |
| housing | 57 | 70 | 61 |
| water | 2,218 | 1,489 | 1,641 |
| air | 1,925 | 1,943 | 1,777 |
| faces above 70° in the whole mesh | 3,038 | 2,484 | 2,453 |
| cells | 1,232,130 | 1,229,536 | 1,219,742 |
| water inside the inlet sheet | 77 | 8 (sheet not swept) | 70 |
| water inside the outlet sheet | 182 | 11 | 52 |
| time | 954 s | 938 s | 899 s |

No tube has a cell with a face above 70° any more (worst 65.9°), and
the swept solids have none between their own cells (worst 65.8°). The
water inside the two sheets had 166 and 297 such cells before both
mends, 9 inside an unswept sheet. What is left there lies in single
sectors of single tubes, 10 to 17 cells each, where a rim edge could
not be split in its middle; the outlet sheet, the same sweep in the
last two runs, has 11 and 52, which is the scatter of that count.

The commercial thin meshers (the thin mesher of STAR-CCM+, the thin-volume
option of Fluent Meshing) are known here only from their public manuals:
prismatic layers through the thickness of thin solids, polyhedra
elsewhere. Nothing of theirs was read beyond that (LIC-12 to LIC-15).
