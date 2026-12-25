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
(15 GB) while the cells were made. Since 2026-12-25 it is built on such a
machine (730,441 cells, nine minutes, 9.5 GB): see
[mesher-memory.md](mesher-memory.md).

## The heat exchanger end to end (step 3)

`SHELL_TUBE_HX_closed_fluid_domains.step` (13 solids, four caps) with
`size.min` 1.5 mm, `size.max` 5.5 mm, `advanced.tolerance` 0.27 mm,
`advanced.max_wall_deviation` 0.6 mm and
`advanced.max_relative_geometry_error` 0.005
([recipe 254](../docs/recipes/polyhedral.md#heat-exchanger)):

| | |
|---|---|
| surface mesh | 19,192 outer and 72,817 inner triangles, 26 s |
| wall corners | 214,430 of 229,629 moved onto the exact faces and edge curves, those of 755 edges and triangles put back ([note](wall-corners-on-exact-faces.md)) |
| scaffold | 299,662 tetrahedra, 7 s |
| cells | 362,677 (water 79,297, air 234,402, housing 18,259, a tube about 3,780) |
| zones | 15: seven tubes, housing, two tube sheets, three baffles, water, air |
| zone volumes | water 1477.0 cm³ (the CAD: 1483.8), air 1166.9 cm³ (1166.7), a tube 51.13 to 51.15 cm³ (50.89) |
| contacts | 63, each the same faces for both zones |
| layers | 3 in the fluids, first height 0.096 mm; none in a solid |
| checks | 0 inverted faces, 0 tangled cells, 0 cells against the solver rules |
| wall | 0.27 mm at most from the exact STEP faces |
| time | about 2 minutes |

Two things stopped the first runs, both now fixed:

- **A curved wall without layers.** A wall without layers must be flat
  or bend gently in each piece (25 degrees per edge), because the layers
  of a neighbouring wall run into it and their points slide along it.
  The check also ran over the outside of the housing and the walls of
  the solids, which at 5.5 mm turn by more than that per edge, and
  refused the build. A closed piece of surface that no layered wall
  touches and that has no copies across a contact never moves in the
  layer build (`still_pieces`), so nothing slides along it: such pieces
  are now left out of the check.
- **The tolerance of the surface mesh.** The assembly's surface mesh is
  now made again at a smaller tolerance (divided by √2, at most twice)
  when its outer boundary misses the volume or a patch area of the start
  mesh by more than `max_relative_geometry_error`, as the wall of a
  single body is. It has no test of its own (the block fixtures are flat
  and miss nothing); on the heat exchanger at the default limit it ran
  twice, down to 0.19 mm, and the report's `wall_tolerance` said so.

At 5.5 mm the outer boundary encloses 0.27 % less volume than the start
mesh, whatever the tolerance: 5.5 mm chords on the housing's 51 mm
radius. The default limit is 0.2 %, so a mesh this coarse needs
`max_relative_geometry_error` raised, and says so.

FoehnCraft reads the mesh as valid (`foehn mesh`): 188,148 hexahedra and
174,529 polyhedra, 1,871 of 1,466,556 inner faces above 70°
non-orthogonality (largest 87.2°), 280 faces with a skewness above 0.9,
largest volume ratio 2,086.

The same mesh with the wall corners on the flat triangles
(`advanced.flat_wall_faces`, 567,581 cells: 437,183 hexahedra, 2 prisms
and 130,396 polyhedra), by zone. These are the numbers of a coarse mesh
with thin layers next to coarse solids:

| zone | cells | above 70° | above 80° | largest |
|---|---|---|---|---|
| water | 249,634 | 1,298 | 307 | 88.1° |
| air | 268,972 | 1,179 | 101 | 87.2° |
| housing | 18,259 | 351 | 40 | 86.6° |
| baffle_2 | 769 | 4 | 1 | 80.3° |
| a tube | about 3,780 | 7 to 15 | 0 | 76° |

(cells with a face of that non-orthogonality; 2,732 of 2,130,979 inner
faces are above 70°.) 301 faces have a skewness above 0.9, and the
volume ratio across a face reaches 2,146 where a 0.1 mm layer cell of a
fluid meets a 5 mm cell of a solid. These are open: the solids have no
layers and no size from their thickness, so a 3 mm tube wall gets one
cell across.

The first complete mesh (576,852 cells) had 5,095 faces above 70° and
1,192 cells below 10⁻¹³ m³ in one spot where the bore of the outlet
nozzle meets the bore of the housing: the interior points of the
scaffold piled up over an obtuse surface triangle. The scaffold now
refuses such points
([research/m4-rust-scaffold.md](m4-rust-scaffold.md#points-piling-up-beside-a-coarse-surface-triangle-the-encroachment-rule));
the numbers above are with that.

**Where the wall is exact.** Every corner of a surface triangle lies on
its exact CAD face. The polyhedral cells are the dual of those triangles:
a cell is built round each triangle corner, and the corners of its wall
face are triangle centres and edge middles. These lie on the exact faces
and edge curves as well, in every layer row and on both sides of a
contact (at the centre tube 9,420 of the 9,450 points of its two
cylinders lie on them within 0.001 mm; with flat wall faces 1,816 of
11,337). What that gains, and why a zone behind a contact gains less than
the outer boundary, is in
[wall-corners-on-exact-faces.md](wall-corners-on-exact-faces.md).

## Limits

- The tests mesh the heat exchanger at coarse sizes; the default sizes
  take nine minutes and 9.5 GB ([mesher-memory.md](mesher-memory.md)).
- A region cannot be renamed; its kind and material are set by name with
  `domains.regions`.
- STEP assemblies only (the join works on CAD faces).
- Sizes come from the cell size and the curvature. The thickness of a
  wall or gap does not set a size yet (the thickness measure reads the
  normals of one closed surface).
- A body thinner than a cell keeps its rims but gets one triangle across
  them; whether that is enough for the volume mesh is a question of the
  next steps (thin solids as swept prisms, MD-24).
