# Joining the bodies of a STEP assembly where they touch

Status: built 2026-12-23 as step 2a of M5b (MD-06, MD-09, MD-10, MD-21).
Module `crates/mesh-step/src/assembly.rs`, tool `domain.bodies`.

## Why

A mesh with several regions needs every contact between two bodies once,
as one surface both regions use (MD-21). CAD assemblies do not give that:
each body is closed on its own, a tube runs through a hole of a plate as
two unrelated cylinder faces, and the long face is not cut where the short
one ends. Cut into triangles body by body, the two sides of a contact have
different points, and at the rim of the contact the triangles of the
larger face hang over (MD-10).

The fluids are not in the file either. They are the rooms the solids
leave between them, closed by caps over the openings (MD-06, MD-19).

## Candidates

1. **Weld by tolerance.** Triangles of both bodies near each other are
   merged within a contact tolerance. The classical route of
   contact detection in finite-element pre-processors. It needs matching
   points to begin with; a face that overlaps another in part cannot be
   welded, it must be cut.
2. **Cut the triangle meshes into each other.** Mesh arrangements: Zhou,
   Grinspun, Zorin, Jacobson, "Mesh arrangements for solid geometry"
   (SIGGRAPH 2016); Cherchi, Livesu, Scateni, Attene, "Fast and robust mesh
   arrangements using floating-point arithmetic" (SIGGRAPH Asia 2020);
   Lévy, "Exact predicates, exact constructions and combinatorics for mesh
   CSG" (2024). Robust for any two triangle meshes and the route for STL
   assemblies. On a contact the two meshes are coplanar or lie on the same
   curved surface as two different polygonal approximations: the overlap
   of two differently faceted cylinders is a set of slivers and gaps, not
   a surface, so the contact has to be recognised and one side replaced
   before or after the cut.
3. **Overlay on the CAD faces.** Faces of two bodies on the same analytic
   surface are overlaid in that surface's own coordinates; the contact is
   the exact common area, bounded by pieces of the CAD edges of both
   bodies. The triangles come afterwards, once, from the joined faces.
   This is the planar overlay of computational geometry (de Berg, Cheong,
   van Kreveld, Overmars, "Computational Geometry", 3rd ed. 2008, chapter
   2) on the faces of a B-rep, with the radial order of faces round an
   edge (Weiler, "The radial edge structure", 1988) to tell the rooms
   apart.

The maintainer chose 3 for STEP on 2026-12-23 (card "On the CAD faces
(exact)"); 2 stays the candidate for STL assemblies, when they are asked
for. 1 is not built: nothing is moved to make bodies touch (MD-10).

## Method as built

1. **Vertices.** The ends of all edges are welded at the file's own
   uncertainty (the tessellator's tolerance). A closed edge starts at its
   curve's origin.
2. **Surfaces.** Faces on the same plane (parallel normals, same offset),
   the same cylinder or cone (same axis and radius) or the same sphere
   (same middle and radius) form a group when more than one body has a
   face there.
3. **Crossings.** In each group, edges of different bodies are cut into
   chords (2° of turn) in a map of the surface; where two chords meet and
   the curves are not parallel there, the crossing is refined on the two
   curves in turn (each point moved to the other curve) and becomes a
   vertex.
4. **Pieces.** Every edge is cut at every vertex on it (closest point of
   the curve within the tolerance); the parts are exact sub-curves by knot
   insertion (Boehm 1980). Pieces between the same two vertices that lie
   on each other (three points of one within twice the tolerance of the
   other, and back) are one piece.
5. **Overlay.** The pieces of a group are the constraints of a
   constrained Delaunay triangulation in the map (the plane's own
   coordinates; a cylinder is mapped round its axis with the radius
   falling along the axis, which has no seam and keeps the sense of
   rotation). The triangulation only separates the regions between the
   pieces. Which faces cover a region follows from the pieces crossed on
   the way in from the outside: crossing a piece that bounds a face once
   enters or leaves that face. No point is tested against a curved
   boundary. The loops of a region are walked along the constrained
   edges.
6. **Faces.** A region covered by one face stays that face (unchanged
   when nothing touched it). A region covered by a face of each of two
   solids that look opposite ways is one face of the first with the second
   in front. Two faces that look the same way, or more than two, are
   bodies that run into each other: reported, not joined.
7. **Rooms.** After the joined faces are cut into triangles, the
   triangles round every edge are sorted by angle; two that follow each
   other look at the same room. Rooms with a solid behind their faces are
   that solid, rooms of positive volume without one are spaces, the rest
   is the outside.

## Checks

On blocks built in the test (`crates/mesh-step/tests/assembly.rs`): the
contact areas and body volumes are exact to rounding for a partial
overlap with crossing edges (0.25), a block inside a larger face (1, the
rest a ring), three blocks along one line (1, 1, 1) and six plates round
a room (space volume 1, twelve contacts).

On the heat exchanger with caps (13 solids, 121 faces, fine resolution):

| | found | exact |
|---|---|---|
| contacts | 40 (7 tubes × 5 plates, 5 plates × housing) | 40 |
| tube to tube sheet | 395.8 mm² each (within 0.2 %) | 2π · 10.5 · 6 = 395.84 mm² |
| tube sheet to housing | 1,696 mm² (within 0.2 %) | 2π · 45 · 6 = 1,696.5 mm² |
| spaces | water (caps `water_inlet`, `water_outlet`), air (caps `air_inlet`, `air_outlet`) | 2 |
| faces | 121 read, 160 joined | |
| time | 0.2 s to join, 0.5 s with the triangles (normal resolution, 66,406 triangles) | |

A single body comes out triangle for triangle as it went in (five shapes
of `test-fixtures/step-shapes`). The seams of the tubes, the holes and the
housing are at different angles, so the edges cross on the cylinders
without a common vertex; with the crossings left out the heat exchanger
test and the partial-overlap test fail.

The classical weld (candidate 1) cannot be run on this model as a
comparison: the tube face is 300 mm long and the hole face 6 mm, so there
are no matching points to weld. That, not a number, decides against it.

## Spheres (2026-12-25)

A plane, a cylinder and a cone have a map without a seam that holds all
of a face. A sphere has none: every map of it to the plane leaves out at
least one point (the map used is the azimuthal one about a middle point,
radius = angle from it; it leaves out the point opposite). The first
version put that point where no face lies and gave the sphere up where
faces cover all of it, which is the usual case: a ball in its socket,
the ball of a ball valve in its seat. Three ways to hold a covered
sphere were weighed:

1. **Two maps**, one per half, and the regions joined across the cut.
   The standard atlas; it needs the cut as a new line through faces and
   the joining of regions on both sides of it.
2. **A cap cut out round the left-out point**, as a region of its own
   whose cover is asked at the point. One map, but a circle that no body
   has is added to the model's edges and stays in the surface mesh.
3. **One map whose outside starts covered.** The overlay finds the cover
   of a region from the pieces crossed on the way in from the outside,
   which so far started with no face. The left-out point is put where
   the edges are farthest (600 directions on a spiral of the golden
   angle, the same in every run), the faces that hold the point there
   are asked once (the point is far from every edge, so the answer is
   plain), and the outside of the map starts with those faces. Its loops
   are walked like those of any region.

Built: 3. It adds no edge and no second map, and it is the same rule as
before with another start value; with no face at the point it is the
first version.

The inside test it asks (`TrimmedFace::closest`) was wrong for a sphere
face whose seam ends at a pole inside the face, as the CAD kernel writes
a ball with a bore through its seam: the highest point of the loop is
the tip of the seam, where the loop turns back on itself, and the side
of the face was read there as "outside". The loop's direction is now
read at the first points off such a line.

| Assembly | found | exact |
|---|---|---|
| ball half in a socket (radius 8) | 401.97 mm² | 2π · 8² = 402.12 mm² |
| ball between two sockets 4 mm apart | 301.4 mm² each | 2π · 8 · 6 = 301.59 mm² |
| pin with a round end in a round hole (radius 5, 10 deep) | 470.2 mm² (meshed, default sizes) | 2π · 5 · 10 + 2π · 5² = 471.24 mm² |
| ball valve open (bore of radius 3) | 745.4 mm² | 256π − 2 caps of 29.35 = 745.56 mm² |
| ball valve shut | 686.7 mm² | 256π − 4 caps = 686.87 mm² |

All five mesh with their solids and fluids and are read back by
FoehnCraft as valid (tests in `crates/mesh-step/tests/assembly.rs` and
`crates/mesh-cli/tests/assembly.rs`).

## The volume of every zone (2026-12-25)

The mesh of an assembly was held to the exact faces of its outer
boundary: the volume inside it and the area of every patch. A small part
inside the others is a small share of that volume, and what its round
contact loses its neighbour gains, so the pin of `round_pin_in_hole`
(radius 5 mm, an eighth of the model) came out 0.37 % small in a mesh
that passed every check. MD-14 asks that the cells of each domain sum to
the volume of its body.

Where the volume goes. The corners of the cells on a contact are the
centres of the surface triangles and the middles of their edges, moved
onto the exact faces. On the outer boundary the pieces round a surface
vertex stay apart where the wall is curved, so the wall holds the
vertex, the middles and the centres: four times the points of the
triangles. Between two cells there is one face, so the pieces round a
vertex of a contact are one ring that leaves the vertex out, and a
solver takes a face as a fan from the mean of its corners: on a round
contact the fan lies under the vertex. A convex part loses there and
the part round it gains; a thin tube gains from the fluid in its bore
more than it loses on its outside, where the outside is a free wall.

Candidates for holding every zone to its body (ALG-16):

1. **The flat triangles of the surface mesh**, as for the outer
   boundary. Tried first. They miss about twice what the cells miss on
   a round contact, and say a thin tube shrinks where its cells gain.
2. **A forecast of the cells' faces** (built). From the surface mesh
   alone: move centres and middles onto the exact faces as the volume
   mesh will, form the ring round every vertex of a contact (parted at
   edges sharper than 30°, as the wall layers part; with the vertex as
   a corner where the contact ends at it), keep the pieces of the outer
   boundary apart, and sum the fans from the mean of the corners.
3. **Faces that hold the volume**: keep the pieces between two cells
   apart, or move the ring's corners beyond the exact face by what the
   fan loses. The first is against the hand-off's rule of one face per
   pair of cells, the second against the decision that cell corners lie
   on the exact faces (2026-12-23) and needs the curvature at every
   corner. Not built.
4. **Build, measure, build again.** Exact, at the price of a whole mesh
   per try.

Measured on the surface that was meshed, default sizes, in per cent of
the body's exact volume:

| Assembly, zone | flat triangles | forecast | finished mesh |
|---|---|---|---|
| `round_pin_in_hole`, pin | −0.354 | −0.185 | −0.185 |
| `collar_on_shaft`, shaft | −0.285 | −0.126 | −0.126 |
| `collar_on_shaft`, collar | −0.015 | +0.081 | +0.081 |
| `tube_through_plate`, tube | −0.037 | +0.170 | +0.170 |
| `two_pipes`, a pipe | −0.093 | +0.091 | +0.091 |
| `flanges_with_gasket`, water | −0.149 | −0.088 | −0.088 |
| `valve`, plug (sharp edges) | −0.320 | −0.195 | −0.195 |

Over the twenty fixture assemblies the forecast and the finished mesh
agree to 0.001 % in every zone. With plates and tubes swept they agree
less well, since the forecast does not know the prisms: to 0.007 % on
the small files, to 0.015 % on the heat exchanger at coarse sizes (a
tube: forecast −0.446 %, mesh −0.433 %). So the forecast decides, with
next to no room (99 % of the limit; 90 %, as for the outer boundary,
where solids are swept): a surface whose zones would miss
`advanced.max_relative_geometry_error` is meshed again at the tolerance
divided by √2, twice at most, as for the outer boundary, and the
finished mesh is checked zone by zone (`cad_volume`, `volume_error` in
the evidence). With the pin's first surface the forecast is −0.369 %,
with the third −0.185 % (4,565 cells in place of 2,225).

With it the rule for meshing again changed: a miss that the finer
surface does not shrink (the area of a small round cap that keeps its
rim points) is left out from then on, and the surface before stands
only where nothing over its allowance shrank. Before, the largest miss
of all decided, so one cap that stood still kept other patches off
their areas: the valve's outlet cap was 0.35 % small and is now within
the limit (64,227 cells in place of 47,822).

## Finer only where a zone or patch asks (2026-12-25)

Meshing the whole surface again at a finer tolerance mends the zone that
asks and pays for it everywhere: every round face of the model gets the
finer triangles, and the cells behind them. In the valve the outside of
the plug (a disc of 3 mm radius) and two caps asked, and the body, forty
times the plug, was meshed finer with them: 64,227 cells in place of
47,822.

Candidates:

1. **The whole surface finer** (as built before). One number, no new
   input; the cost above.
2. **A chord tolerance per group of faces in the remesh.** The target
   length of Dunyach, Vanderhaeghe, Barthe & Botsch, *Adaptive Remeshing
   for Real-Time Mesh Deformation* (Eurographics 2013, short papers),
   L = √(6ε/κ − 3ε²), takes ε as a constant; nothing in it needs that.
   With ε per group the curvature sizes, the pass that splits facets too
   far off the source and the flip test read the group's own ε, and the
   loop of Botsch & Kobbelt, *A Remeshing Approach to Multiresolution
   Modeling* (SGP 2004), is unchanged. The faces of the zone or patch
   that asks get the smaller ε, the border lines the smaller of the two
   sides, and the sizes grow from there at the rate of the build.
3. **A size source round the part** (a ball or box of smaller size in
   the size field). It asks for a size, not a deviation: flat faces and
   the volume near the part are refined too, the pass that measures the
   deviation still accepts the coarse triangles, and the size that
   mends a given miss has to be guessed.
4. **Leave the surface, move the cells' corners outward** until every
   zone holds its volume. The wall of the cells then leaves the CAD
   faces; not followed.

Built: candidate 2 (`remesh::ExactSource::tolerance`, by group;
`assembly_wall::FaceAsk::tolerance`, by CAD face; `duct::tighten`, by
zone and patch). The table gives the cells at the default sizes with
the whole surface finer and with the faces that ask alone; in both
every zone is within 0.2 % of its body, and all meshes are valid in
FoehnCraft.

| file | what asks | whole surface | faces that ask |
|---|---|---|---|
| `valve` | outside of the plug, two caps | 64,227 | 49,105 |
| `valve_closed` | outside of the plug, two caps | 63,134 | 48,412 |
| `tee` | one cap | 50,139 | 34,619 |
| `two_tubes_in_block` | four caps | 61,519 | 44,660 |
| `finned_tube` | two caps | 83,115 | 66,074 |
| `ball_valve` | two caps | 50,584 | 39,314 |
| `ball_valve_closed` | two caps | 48,961 | 37,126 |
| `tube_in_block` | two caps | 29,587 | 22,055 |
| `shaft_in_sleeve` | the shaft | 7,178 | 6,539 |
| `round_pin_in_hole` | the pin | 4,565 | 4,565 |
| `tube_through_plate` | the tube, two caps | 22,164 | 22,164 |
| `ball_in_socket`, `ball_between_sockets` | the ball | 4,027, 5,634 | 4,027, 5,634 |

The pin, the balls and the thin tube gain nothing: their only round
faces are the ones that ask, and the neighbour that shares such a face
is refined with it. On the round bar of the remesh test (radius 1, half
of its side at an eighth of the tolerance) the half that asks goes from
636 to 2,774 triangles and the other from 632 to 666.

Two more things changed with it. The volume inside the outer boundary
asked for a finer surface on its own, measured on the flat triangles of
the surface mesh; the cells' corners lie on the exact faces, and that
volume is the sum of the zones, each held to its body, so it asks for
nothing now and is checked through the zones at the end (the swept
collar on its shaft: 5,674 cells in place of 9,844, shaft −0.09 %,
collar −0.01 %). And the tolerances used are kept by name in the written
settings (`advanced.tolerance_of`): a zone or patch named there keeps
its value, so a build from those settings gives the same file, bit for
bit, with one surface mesh in place of three (valve: 27 s in place of
33 s).

Found on the way: the patch areas that ask were measured on the flat
triangles too. The cells' corners on the rim of a cap lie on the exact
circle, which gives the cap twice the rim points and a quarter of the
miss. The next section mends it.

## Patch areas as the cells hold them (2026-12-25)

The caps in the table above asked for a finer surface that the finished
mesh did not need: its check of the patch areas, on the faces of the
cells, passed without. Three candidates for the measure that decides:

1. **The flat triangles, with a larger allowance** (four times the
   limit for a patch that is a disc). A guess per shape: a cap with a
   hole, a ring or a patch on a cylinder gain other shares.
2. **Build the cells, then measure**, and mesh the surface again where
   a patch misses. Exact, but each try costs a whole mesh (the valve:
   25 s in place of the 2 s of a surface).
3. **A forecast from the surface mesh**, as for the zone volumes
   (above, "The volume of every zone"): every triangle of the outer
   boundary gives three pieces, one at each vertex (the vertex, the
   middle of the edge after it, the centre, the middle of the edge
   before it), with the centre and the middles moved onto the exact
   faces and edge curves by the same table the cells' corners take
   (`exact_source::wall_lift`); a piece is measured as two triangles
   from its vertex.

Built: candidate 3 (`step_input::cell_areas`, `JoinedWall::areas`). As
one quadrilateral (half the cross product of its diagonals) a piece on a
curved wall came out 0.003 % of the patch larger than in the mesh; as
two triangles it agrees. Forecast against the finished mesh, largest
difference over all patches of a file, in % of the patch area: 0.0005
without swept solids (23 files at the default sizes), 0.0033 with swept
solids (five files with the suggested settings). The areas are so given
the room of the volumes: 0.99 of the limit, 0.9 with swept solids.

| file | asked, by triangles | asks now | cells before | cells now |
|---|---|---|---|---|
| `valve` | stem end, two caps | nothing | 49,105 | 47,822 |
| `valve_closed` | stem end, two caps | nothing | 48,412 | 47,019 |
| `tee` | one cap | nothing | 34,619 | 34,226 |
| `two_tubes_in_block` | four caps | nothing | 44,660 | 43,093 |
| `finned_tube` | two caps | nothing | 66,074 | 64,880 |
| `ball_valve` | two caps | nothing | 39,314 | 38,455 |
| `ball_valve_closed` | two caps | nothing | 37,126 | 36,209 |
| `tube_in_block` | two caps | nothing | 22,055 | 21,120 |
| `tube_through_plate` | the tube, two caps | the tube | 22,164 | 22,164 |
| `shaft_in_sleeve`, `round_pin_in_hole`, the balls | a zone | the same zone | 6,539, 4,565, 4,027, 5,634 | the same |

The valve: stem end (a disc of 3 mm radius) 0.55 % small as triangles,
0.14 % small as the cells hold it and in the mesh; outlet cap 0.35 % and
0.09 %; inlet cap 0.21 % and 0.05 %. All 23 meshes at the default sizes
and the eight with the suggested swept solids are valid in FoehnCraft.
No patch asks at the default sizes in any of the files any more; what
still asks is the volume of a small round zone. The cells saved are few
(1 to 4 %) since the step before already kept the finer triangles to
the caps; the gain is one surface mesh in place of two (valve 25 s in
place of 35 s, tee 18 s in place of 23 s) and settings without a table
of tolerances for caps.

Seen in these runs, not from this change: with the block of
`two_tubes_in_block` swept as well as its tubes (what `domain.propose`
suggests) the mesh is valid but 56,005 of its faces are steeper than
70 degrees.

## Limits

- Planes, cylinders, cones and spheres. Faces that lie on each other on a
  torus or a free-form surface are not joined; the bodies then show up
  as run into each other or the fluid as not closed.
- Edges that touch without crossing (a circle tangent to a line) between
  vertices are not found; the overlay then refuses the group and names
  the bodies.
- Nothing is moved: a gap or an overlap above the file's uncertainty is
  not a contact.
- STL assemblies are not joined (candidate 2).
- `kofl mesh` does not read the joined bodies yet (next step: one surface
  mesh of the joined faces, then the scaffold with a region on each side
  of every face).
