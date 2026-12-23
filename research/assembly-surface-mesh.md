# One surface mesh for all bodies of an assembly

M5b, step 2b (2026-12-23). Follows
[assembly-contacts.md](assembly-contacts.md): the bodies of a STEP file
are joined on their CAD faces, so a face two solids share is there once.
This note is about the triangles on those faces.

## Why

A mesh with several regions needs the wall of every region from one set of
triangles: the contact between a tube and its tube sheet must carry the
same triangles for both, and the line where the contact meets the free
faces of both bodies must carry the same points for all three sheets. The
joined faces are not a closed surface any more but a complex: at the rim
of every contact three or more faces meet in one edge. The wall remesh
(`remesh.rs`, Botsch and Kobbelt, "A remeshing approach to multiresolution
modeling", SGP 2004, on the exact STEP faces) left every edge without
exactly two triangles as it was.

## Candidates

1. **Body by body, shared faces kept.** Remesh the closed surface of the
   first body, then every further body with the faces it shares with an
   earlier one frozen (the remesher's kept facets). The classical route:
   it needs no change to a remesher for closed surfaces. The result
   depends on the order of the bodies; a frozen face cannot adapt to the
   size its second body asks for; and the start mesh of every later body
   must be made again with the points of the frozen rims.
2. **The complex in one pass.** The remesh of a non-manifold triangle
   mesh: Zilske, Lamecker, Zachow, "Adaptive remeshing of non-manifold
   surfaces" (Eurographics 2008, short papers) carry the split, collapse,
   flip and smoothing of Botsch and Kobbelt over to meshes with lines
   where several sheets meet: such a line is a feature line, its vertices
   move along it only, a split or a collapse of one of its edges is done
   on all its triangles at once, and it is never flipped. The same rule
   set the remesher already has for sharp edges and patch borders, with
   "two triangles" replaced by "all triangles of the edge".

Built: 2. Candidate 1 was not built, so there is no number against it;
what decided is that 2 is the smaller change (the feature-line rules were
there) and has no order of bodies. Its cost is one rule the manifold case
does not need: a collapse must not put a triangle onto a triangle of
another sheet (below).

## Method as built

`mesh_algorithms::assembly_wall::assembly_wall`:

1. The start mesh is the tessellation of the joined model
   (`mesh_step::tessellate`): every edge piece is cut once, so the
   triangles of all faces at an edge share its points.
2. `Assembly::sides` names what lies behind and in front of every face.
   Faces with the same two sides are one class (the outside of a body,
   the wall between a body and a fluid, the contact of two bodies); a cap
   is a class of its own. The classes are the groups of the remesh, so no
   triangle crosses from one to another.
3. `exact_source::step_complex` prepares the exact faces and the CAD
   edges the mesh follows: class borders, every edge of three or more
   faces, and every sharp edge. For a single body a sharp edge of a face
   narrower than a cell is relaxed (the block mesher's rule, FE-14); for
   an assembly it is kept, because its bodies are thin by nature: with
   the rule of a single body the rims of the 6 mm baffles were cut to
   wedges and the mesh left the faces by 2.9 mm.
4. `remesh_exact` with `RemeshOptions::complex`:
   - an edge of three or more triangles is a feature line; a vertex where
     the number of feature lines is not two is fixed;
   - split: every triangle of the edge is split, the new vertex is put on
     the CAD edge;
   - collapse along the line: allowed when the vertices the two ends share
     are exactly the apexes of the edge's triangles (the link condition of
     Dey, Edelsbrunner, Guha, Nekhayev, "Topology preserving edge
     contraction", 1999, for a 2-complex), and when no moved triangle
     falls onto a triangle that is already there on another sheet;
   - flips never touch a feature line, and a flip is refused when its new
     edge exists already (on another sheet);
   - every triangle keeps the group of the triangle it came from (before,
     the group was looked up from the nearest source triangle afterwards,
     once per group: slow with 68 groups and open to a wrong answer beside
     a line where sheets meet);
   - the curvature estimate (normal cycle) takes an edge of three or more
     triangles as sharp: no turn of the normal across it is curvature.
5. `AssemblyWall::surface_of` gives the closed surface of a body or a
   space from the one mesh: the triangles with it behind them as they
   are, those with it in front turned over. `AssemblyWall::check` counts
   open edges, double triangles and, per body and space, edges of its
   surface not used once in each direction, with the volume inside.

The deviation pass of the remesher measured every triangle in each of its
up to eight rounds; it now measures a triangle once (a split moves no
vertex). The meshes are the same to the bit; the heat exchanger at 5 mm
went from 28 s to 17 s.

## Checks

Blocks built in code (`mesh_step::solids::block`), exact to rounding:

| Case | Checked |
|---|---|
| two blocks side by side | contact 1, outside 5 per block, volumes 1; the contact's triangles are in both surfaces, turned over; the rim of the contact is remeshed (no 1 m edge left) |
| a block on a larger one | contact 0.25 inside a face of 4; volumes 4 and 0.25 |
| six plates round a room | the room's surface is closed, volume 1, wetted area 6; four sheets meet at twelve edges |
| the same input twice | the same mesh |
| a low cap over one flat triangle | the cap is not folded onto the triangle (remesher unit test) |

Heat exchanger with caps (`SHELL_TUBE_HX_closed_fluid_domains.step`: 13
solids, 40 contacts, 2 fluids, 68 classes), edge length as a share of the
model's size (363 mm):

| Edge | Triangles | Open edges | Unclosed bodies or fluids | Off the faces | Volumes against the tessellation | Time |
|---|---|---|---|---|---|---|
| 3 % (10.9 mm) | 33,631 | 0 | 0 of 15 | 0.80 mm | solids within 3 %, fluids within 1.3 % | 11 s |
| 1.5 % (5.4 mm) | 61,195 | 0 | 0 of 15 | 0.40 mm | solids within 1 %, fluids within 0.4 % | 17 s |
| 1 % (3.6 mm) | 94,356 | 0 | 0 of 15 | 0.27 mm | solids within 1.2 %, fluids within 0.4 % | 24 s |

The volumes are compared with the start tessellation (15° per chord),
which itself has the holes of the tube sheets about 1 % too small; the
tube sheets stay 1 % above it at every size for that reason. The smallest
triangle shape (4√3 · area / sum of squared edges) is 0.14 at 5.4 mm; 13
of 61,195 triangles are below 0.3, between the holes of the tube sheets.

Each test was run against a fault: lines of three or more triangles left
as they are, the link test for two triangles only, narrow faces relaxed,
the test for a taken triangle dropped. Each fault fails one test.

## Found on the way

The closest point of a closed B-spline face whose loop starts on the seam
was up to 31 mm off (the blend between an air nozzle and the housing);
fixed in pull request 250. Before the fix the remesh of the heat exchanger
left edges of 1.6 µm on that blend and did not come to rest at 5 mm.

## The volume mesh from it (step 2c)

`kofl mesh` takes the surface mesh as it is. No other route was weighed
here: the scaffold, the crack and the layers of several regions exist
since step 1 (`domains`), and the surface mesh was built to feed them.

- A STEP file with two or more solids is read as its joined bodies. The
  regions are the solids and the closed spaces; the start mesh (for
  sizes, patches and the wall check) is the outer boundary only.
- The outer triangles are the boundary of the tetrahedral scaffold, the
  triangles between two regions its inner surfaces, one surface per pair
  of regions, all turned the same way. The scaffold recovers them like
  shells; three or four sheets at a line need nothing special, because
  the crack makes one copy of a point per group of tetrahedra round it.
- The flood of the scaffold does not start from points: every inner
  triangle names the region on each of its sides, and a part of the
  scaffold that two triangles name differently means a hole between two
  bodies and stops the build with the place.
- Where three regions meet along a line, a point has three copies. The
  weld of the contacts joined a copy of a second side to one of a first
  side by its place, which left two of the three apart when two first
  sides met there. It now joins every copy at one place.

| Assembly | Zones | Cells | Zone volumes | Contact areas | Inverted or tangled | Time |
|---|---|---|---|---|---|---|
| two blocks side by side | 2 solids | 216 | 1, 1 (exact) | 1 (exact) | 0 | 0.6 s |
| block on a larger block | 2 solids | 276 | 4, 1 (exact) | 1 (exact) | 0 | 0.6 s |
| six plates round a room | 6 solids, 1 fluid | 854 | all exact, fluid 1 | 18 contacts, exact | 0 | 1.2 s |
| duct of four plates with two caps | 4 solids, 1 fluid | 1,960 | all exact, fluid 2 | 8 contacts, exact | 0 | 2.3 s |

"Exact" is to rounding (1e-9). The fluids have three wall layers on every
wall; the solids have none.

The heat exchanger was run once at the default sizes of `kofl mesh`
(49,414 outer and 263,475 inner triangles, edges 0.28 to 7.7 mm): surface
mesh 91 s, scaffold 187 s, regions found, layers built in five rounds
(640 of 126,326 wall points squeezed), then the build ran out of memory
while the cells were made. The default sizes follow the curvature of the
tubes and are too fine for a first mesh of this model; the run at sizes
that fit is the next step.

## Limits

- `kofl mesh` meshes an assembly of boxes; the heat exchanger has not
  come out as a mesh yet.
- Kind and material of a region are not settings yet: a solid body is a
  solid, a closed space a fluid.
- STEP assemblies only (the join works on CAD faces).
- Sizes come from the cell size and the curvature. The thickness of a
  wall or gap does not set a size yet (the thickness measure reads the
  normals of one closed surface).
- A body thinner than a cell keeps its rims but gets one triangle across
  them; whether that is enough for the volume mesh is a question of the
  next steps (thin solids as swept prisms, MD-24).
