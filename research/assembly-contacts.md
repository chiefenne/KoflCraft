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
2. **Surfaces.** Faces on the same plane (parallel normals, same offset)
   or the same cylinder (same axis and radius) form a group when more than
   one body has a face there.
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

## Limits

- Planes and cylinders only. Faces that lie on each other on a cone, a
  sphere, a torus or a free-form surface are not joined; the bodies then
  show up as run into each other or the fluid as not closed.
- Edges that touch without crossing (a circle tangent to a line) between
  vertices are not found; the overlay then refuses the group and names
  the bodies.
- Nothing is moved: a gap or an overlap above the file's uncertainty is
  not a contact.
- STL assemblies are not joined (candidate 2).
- `kofl mesh` does not read the joined bodies yet (next step: one surface
  mesh of the joined faces, then the scaffold with a region on each side
  of every face).
