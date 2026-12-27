# Wall corners of the polyhedral cells on the exact CAD faces

**Status:** built for STEP input (single part and assembly) with the median
dual and the hex core, 2026-12-23. Design note and benchmark for ALG-16.

## The question

The wall of a STEP part is remeshed onto its exact faces: every vertex of the
surface mesh lies on a CAD face, every vertex of a kept CAD edge on its curve
([step-cad-surfaces.md](step-cad-surfaces.md)). The polyhedral cells are the
median dual of the scaffold. A cell is built round each surface vertex, and
the corners of its wall face are the middles of the surface edges and the
centres of the surface triangles round that vertex. Those lay on the flat
triangles, up to the chord tolerance inside a convex wall. So five of six wall
points of the mesh were off the geometry, a cut through the mesh showed the
bends of the wall inside the cells' wall faces, and it looked as if the
surface were coarser than the cells. A surface mesh of n vertices has about
3n edges and 2n triangles: the wall of the cells has six times the points of
the surface mesh, and only one in six was exact.

## Candidates

| | Candidate | From | Verdict |
|---|---|---|---|
| A | corners stay on the flat triangles | before | the reference |
| B | every edge middle and triangle centre goes to the closest point of the exact faces (an edge along a CAD edge to its curve); every layer row above moves by the same vector; a move with which a cell piece folds is taken back | closest-point projection as in remeshing (Botsch and Kobbelt 2004); the validity guard of curved-mesh generation (Toulorge, Geuzaine, Remacle and Lambrechts 2013) | **built** |
| C | as B, but only the wall row moves | | not built: the largest move on the heat exchanger is 0.38 mm, the first layer is 0.096 mm high, so the wall would pass through the first rows wherever the move is inward |
| D | as B, and the interior follows by an elastic solve | Persson and Peraire 2009 | not built: the moves are at most 15 % of an edge and layer rows carry them; nothing folds that the guard of B does not catch (numbers below) |
| E | a finer surface mesh | | not a candidate: it changes the cell count, and the dual corners of the finer mesh are off the geometry again by a quarter of the chord |
| F | corners on a curved surface estimated from the vertex normals (PN triangles, Vlachos, Peters, Boyd and Mitchell 2001; Phong tessellation, Boubekeur and Alexa 2008) | graphics | for STL input, which has no exact faces; open, see the limits |

The graphics candidate and the classical one meet here. Projecting sample
points of a mesh onto the reference surface is the daily step of surface
remeshing; moving the mid-edge points of a straight mesh onto the CAD and
then repairing or taking back what folds is how second-order meshes are
curved for finite elements. The dual cell with its edge middles and face
centres is such a second-order element seen from the wall. B is the
projection with the simplest guard that keeps every check of the mesher
exact.

## What is built

`mesh_algorithms::exact_source::wall_lift` makes a table of moves
(`duct::WallLift`) for the surface triangles of the scaffold that lie on CAD
faces:

- The centre of a triangle goes to the closest point of the faces.
- The middle of an edge whose two triangles lie on one CAD face goes to the
  closest point of that face.
- The middle of an edge along a CAD edge (its triangles on different faces,
  or one triangle because the other is a port, or three and more at a line
  where bodies meet) goes to the closest point of the edge curves, when both
  ends lie on a curve. So the rim of a port is a polygon with twice the
  corners, all on the circle, and a sharp edge stays sharp.
- A move longer than 15 % of the edge (of the shortest edge of the triangle)
  is not made: the closest point is then on another sheet of the geometry.

The dual applies a move when it creates the point (`Subdivision`), for the
wall row and for every layer row over it, so the layer cells keep their
heights. Moves are keyed by the scaffold vertices before the shells are
cracked, and `crack_shells` records the original of every copy: both sides of
a contact between two bodies get the same move, and the mesh stays welded.

**The guard** (`settle_lift`). After the dual pieces exist, every piece of a
tetrahedron with a moved corner is tested: each of its faces must be seen
from the front from the mean of its points, and it must keep 20 % of the
volume it had. Every sub-wedge of a layer prism with a moved corner must keep
a positive Jacobian if it had one. Where a test fails, the moves of all
corners of that piece are taken back, for every point they moved, and the
pieces at those corners are tested again, until nothing fails. A flat tetrahedron under a curved wall is the usual
case: it has less height than the move.

**The checks stay exact.** The mesher compares the mesh's volume and patch
areas with the surface's to 10⁻⁹ and every polyhedron with the sum of its
pieces to 10⁻⁸. With moved corners the surface is no longer the triangles: the
checks add, per surface triangle, its six sub-triangles through the moved
corners minus the flat triangle (`surface_change`), and a piece with a moved
corner takes its volume from its own faces (`piece_volume`). A mesh in which
one row or one side missed its move fails these checks.

**Never a reason to refuse a part.** If the mesh does not pass its checks
with the moves, it is built again with flat wall faces and the report says
why (`wall_corners.given_up`). `advanced.flat_wall_faces` asks for that from
the start.

## Benchmark

Validity first. All meshes below: 0 inverted faces, 0 tangled cells, 0 cells
against the solver rules, with A and with B.

**A sphere** (unit test, radius 10, edges about 1.1, moves onto the sphere):

| | A | B |
|---|---:|---:|
| volume against the sphere | −0.417 % | −0.099 % |
| the same without layers | −0.417 % | −0.099 % |
| corners put back | | 0 |

**The STEP elbow** (`block-bench/elbow.step`, `--level coarse`, pipe radius
50 mm):

| | A | B |
|---|---:|---:|
| cells | 26,920 | 26,929 |
| wall corners moved | | 30,511 of 30,511 (192 onto the rims), largest 0.14 mm |
| corners put back | | 0 |
| volume against the CAD (4,206.62 cm³) | −0.158 % | −0.033 % |
| port area against the disc | −0.094 % | −0.023 % |
| FoehnCraft: skewness above 0.9 | 2 | 2 |
| FoehnCraft: largest volume ratio | 368 | 368 |

**The heat exchanger** (13 bodies, water and air,
[recipe 254](../docs/recipes/polyhedral.md#heat-exchanger); 229,629 wall
corners on boundary and contacts):

| | A | B |
|---|---:|---:|
| wall corners moved | | 214,430 (3,422 onto edge curves); 9 further than 15 % of their edge and left |
| largest and mean move | | 0.376 mm, 0.072 mm |
| mesh points moved (all layer rows) | | 861,515 |
| corners put back by the guard | | those of 755 surface edges and triangles (0.3 %) |
| cells | 567,581 | 362,677 |
| layer cells, of them hexahedra | 473,672, 437,183 | 268,920, 188,148 |
| volume inside the outer boundary against the CAD | −0.175 % | −0.035 % |
| opening areas against the discs | −0.645 % | −0.162 % |
| water | −0.926 % | −0.458 % |
| air | +0.381 % | +0.020 % |
| housing | +0.352 % | +0.301 % |
| a baffle, a tube sheet | +0.845 %, +0.715 % | +0.293 %, +0.244 % |
| a tube | −0.624 % | +0.469 % |
| centre tube: points of its two cylinders on them within 0.001 mm | 1,816 of 11,337 | 9,420 of 9,450 |
| FoehnCraft: faces above 70° non-orthogonality | 2,732 | 1,871 |
| FoehnCraft: skewness above 0.9 | 301 | 280 |
| FoehnCraft: largest volume ratio | 2,146 | 2,086 |
| smallest cell | 7.0·10⁻¹² m³ | 7.0·10⁻¹² m³ |

(volumes against a tessellation of the STEP file at 2 µm chord and 1°.)

**Fewer cells.** A layer column over a surface vertex is one polygon prism
per layer, unless the centre of its first prism lies behind one of its wall
triangles; then the column stays as one hexahedron per triangle corner. On
the flat triangles of a concave wall (the water inside a tube) with a first
layer of 0.1 mm that was the rule. With the corners on the cylinder it is
the exception, so the water side of the tubes now has polygon prisms as the
air side had, and the mesh has a third fewer cells with the same surface
mesh and the same layers.

**Where it gains a factor of four, and where less.** On the outer boundary
the wall faces of a cell are kept as they are built, and the error falls to
a quarter and below (sphere, elbow, the hull of the heat exchanger, the
openings): the chords are half as long. On a contact between two regions the
hand-off joins all faces two cells share into one polygon. That polygon runs
through the corners round a surface vertex and not through the vertex
itself, and the solver takes it as a fan from the mean of its corners, which
cuts the cap over the vertex: for corners on a cylinder of radius R at a
distance h/2 the mean loss is h²/32R, against h²/96R for the faces kept
apart, and 3h²/32R for a joined polygon with corners on the flat triangles.
What the fluid inside a tube loses, the tube gains. With A the water side of
the tubes was hexahedra, each with its own small contact face, so the tube
lost on both sides (−0.62 %); with B both sides are joined polygons on the
exact corners and the inner side, with the smaller radius, weighs more
(+0.47 %). All corners of the tube are on its cylinders; the rest is the
flatness of the joined faces. It is the same order as before and within the
0.5 % the recipe allows for geometry, but it is not the factor four of the
boundary. See the limits.

**Cost.** On the heat exchanger the table of moves takes 1 to 2 s for
230,000 corners, the guard about 10 s and the volumes of the moved pieces
about 6 s, of a build of about two minutes; both run on one core and test
every piece with a moved corner once. The elbow builds in the same time
with A and B (9 s). A mesh of an STL takes none of these steps.

**Contacts count apart** (2026-12-26). The test above is one of the outer
wall: there the triangles of a column stay faces of the mesh, and the
centre of the cell must lie in front of each. At a contact with another
zone they are no faces: the hand-off joins them into the one polygon the
two cells share, and the check of the cells as exported judges that
polygon. The test looked at the triangles there too, and on a wall that
bulges into the fluid (the air round a tube) it fails as soon as the
centre, half the first layer up, lies below the top of the bulge: round a
ball of radius 10 with 1,604 surface points a first layer of 0.04 cut no
column, 0.03 made 2,119 cells per layer, 0.02 made 8,615 and 0.01 made
9,609. With the test on outer walls only, the check keeps what is sound
and cuts the rest:

| Heat exchanger, coarse sizes | cells before | now | air before | now | air cells with a face above 70° before | now |
|---|---|---|---|---|---|---|
| polyhedra in all solids | 367,804 | 216,808 | 237,124 | 86,188 | 608 | 304 |
| tubes and plates swept | 433,737 | 268,748 | 259,290 | 94,391 | 917 | 389 |

11,361 of 43,245 columns were cut before the check in the swept mesh, none
now; the check then cuts the columns of 718 cells that fold (275 before).
The volume of the mesh is the same, and so is the time.
At the default sizes the triangles are small enough for the first layer:
777,104 cells before and 776,632 now, 1,219,742 and 1,219,711 with swept
solids. Of the 23 small assemblies that mesh at default settings one
changes (the open valve, 51,535 and 51,526 cells).
Dropping the test on outer walls as well, so that the check alone
decides, gives the same cells on five assemblies and 31 more on the shell
side of the heat exchanger (189,197 against 189,166), in the same time;
it was not taken, since it only moves the cells of a cut column to the
end of the mesh. On an outer wall the columns can only stay whole when
the solver takes the pieces of a wall face as one, for the distance to
the wall as well as in its quality count. Until then they are cut into as
few slices as that distance allows ([the cut](wall-column-slices.md)).

## Limits and open points

- **Joined faces on curved contacts** cut the cap over each surface vertex
  (above). Keeping the faces apart would keep the factor four but gives the
  solver several small faces between the same two cells, off the line
  between the cell centres; a rule that joins only what is flat enough, or
  a joined face that is told its true area and centre, are the candidates.
  Not built.
- **STL input** has no exact faces and keeps flat wall faces. Candidate F
  would place the corners on a surface estimated from the normals, away
  from marked feature lines. Not built.
- **Points added by the wall recovery** of the scaffold lie on the chord of
  the edge they split (3 on the heat exchanger). They are surface vertices,
  not corners, and are not moved.
- With layers on an opening (`layers.openings.count`) the opening's mesh
  is moved into the part and the wall is cut there; such a mesh keeps
  flat wall faces, the cut is no CAD face.
- The flow space of a CAD part takes the moves: its caps and the ducts
  in front of its openings are exact faces of their own (tried on
  `flow-parts/side_port.step` with two ducts: 45,553 of 46,297 corners
  moved, none left as too far, none put back).
- Not with the Voronoi core, whose cells are not the dual of the scaffold.
- The hex core takes the moves through the same dual (the elbow: 28,602
  cells, valid, nothing put back); it is not benchmarked further.

## Sources

- M. Botsch, L. Kobbelt: A remeshing approach to multiresolution modeling.
  Symposium on Geometry Processing 2004. (Vertices of the remeshed surface
  are projected back onto the reference surface.)
- T. Toulorge, C. Geuzaine, J.-F. Remacle, J. Lambrechts: Robust untangling
  of curvilinear meshes. Journal of Computational Physics 254 (2013).
  (Mid-edge points go onto the CAD first; validity is then restored.)
- P.-O. Persson, J. Peraire: Curved mesh generation and mesh refinement
  using Lagrangian solid mechanics. AIAA 2009-949. (Candidate D.)
- R. V. Garimella, J. Kim, M. Berndt: Polyhedral mesh generation and
  optimization for non-manifold domains. 22nd International Meshing
  Roundtable, 2013. (Dual polyhedral meshes of tetrahedral meshes with
  internal interfaces; the boundary of the dual.)
- A. Vlachos, J. Peters, C. Boyd, J. L. Mitchell: Curved PN triangles.
  Symposium on Interactive 3D Graphics 2001. T. Boubekeur, M. Alexa: Phong
  tessellation. ACM Transactions on Graphics 27(5), 2008. (Candidate F.)

Only the papers were used; no source code was read.
