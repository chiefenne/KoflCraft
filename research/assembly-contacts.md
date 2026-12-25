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
