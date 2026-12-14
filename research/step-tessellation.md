# Watertight STEP tessellation in the parameter plane (STP-05)

**Status:** built 2026-12-11 in `crates/mesh-step/src/tessellate.rs`, the
crate shared with MurmelCraft. Method chosen by the maintainer on a
decision card the same day: edges first, then each face in its (u, v) plane
by constrained Delaunay; faces that method refuses are listed by number and
get the topology-first method of Zhou et al. (2026) in a later step.

## Why a tessellation at all

Route 2 of MurmelCraft's hand-over (exact faces behind a start mesh): the
exact CAD faces are the geometry, the triangles are only the connectivity a
remesher starts from (KoflCraft) and the picture a viewer draws
(MurmelCraft). Their topology must match the B-rep: every CAD edge cut
once and shared by its faces, so the start mesh is closed without any weld
or repair.

## Method

1. **Vertices.** The ends of every open edge, welded within the file's
   uncertainty (at least 1e-9 of the model's diagonal).
2. **Edges, once.** Each edge curve is halved until each piece lies within
   the chord (measured at the middle and both quarters), turns its tangent
   by at most the angle and is at most the longest piece. A full circle (a
   closed edge) starts at its curve's parameter origin, not at a vertex: it
   is cut at every vertex lying on it, and a loop runs it from the vertex
   where it enters (the end of the edge before it).
3. **Faces, in their parameter plane.** The loop points get their (u, v) by
   the same closest-point inversion and unwrapping as the trimmed faces
   (`trimmed.rs`). The plane is scaled by the surface's mean stretch along
   u and v, so a cylinder's angle does not squeeze its triangles. A
   constrained Delaunay triangulation of the loop points (KoflCraft's own
   Bowyer–Watson with exact orientation, constraints by flips: Bowyer 1981,
   Watson 1981, Sloan 1993, Anglada 1997; orientation exact after
   Shewchuk 1997) is cut to the face by an even–odd test of each region.
4. **Bands.** A face whose loops wrap a periodic direction (a cylinder
   between two full circles, a torus segment) is cut along a line of
   constant parameter from a point of one loop to the nearest point of the
   other; that line is cut like an edge, and both sides of the cut use the
   same points, so the band closes on itself.
5. **Refinement.** A point is inserted at the centre of every triangle
   whose centre is farther than the chord from the surface, whose normal
   turns more than the angle from the surface's, or that is longer than
   the longest piece, until none is (at most 50,000 points a face;
   triangles under 1/100 of the chord are not split again, since near a
   singular point their normal is noise).
6. **Orientation and folds.** A counter-clockwise triangle of the plane
   faces S_u × S_v; the sign of the surface normal against S_u × S_v (from
   differences) and the face's sense give the outward order. A triangle
   that faces against its surface is a fold of the parametrisation: the
   face is refused with the count, never output folded.

Periodic B-spline surfaces clamp their evaluation at the domain: the
parameters of a closed B-spline (the heat exchanger's face 38) are wrapped
into the domain first; without that half its triangles folded.

## Results (cloud, release build, one core)

| Fixture | chord / diagonal | triangles | open edges | refused | time |
|---|---|---|---|---|---|
| elbow.step | 1/500 | 1,986 | 0 | 0 | 8 ms |
| barrel_chamber.step | 1/500 | 1,060 | 0 | 0 | 3 ms |
| split_chamber.step | 1/500 | 1,126 | 0 | 0 | 4 ms |
| SHELL_TUBE_HX.step | 1/500 | 17,236 | 0 | 0 | 0.23 s |
| SHELL_TUBE_HX.step | 1/10,000 | 288,762 | 0 | 0 | 1.3 s |
| SHELL_TUBE_HX_closed_fluid_domains.step | 1/500 | 17,292 | 64 | 0 | 0.23 s |

The 64 open edges of the closed-fluid file are where a port cap and its pipe
each have their own circle in the file: the B-rep does not share that edge.
Matching such edges is a heal item (STP-06), not done here.

## STEP problems as heal items

`mesh_step::check` lists what a STEP model has that a mesh must know about,
each with its CAD faces and edges: edges of a solid that one face runs only
once (unshared), two such edges of different faces lying on each other
(unmatched: `match_edges` makes them one), edges of more than two faces,
edges off their face by more than the file's uncertainty, faces narrower
than the cell (2 × area / perimeter), edges shorter than a tenth of a cell,
open solids, faces the tessellation refused and what the reader skipped.
Edges are counted by how often the loops run them: a seam is run twice by
one face and is not open (the first version called every seam of the heat
exchanger open). `mesh-features` with its feature `step` turns them into
items HEAL14 to HEAL22 of the one heal report (maintainer card,
2026-12-11). The closed heat exchanger's 64 open tessellation edges are the
borders of its port caps, which are surface bodies lying on the fluid's end
faces: open by design, not a problem.

## Limits

- No front end uses it yet; the polyhedral remesher on exact faces is the
  next step.
- Faces refused in the plane leave holes until the topology-first method
  exists (none of the public fixtures has one).
- More than two loops wrapping a surface, or loops wrapping both ways, are
  refused.

## Sources

- A. Bowyer, *Computing Dirichlet tessellations*, 1981; D. F. Watson,
  *Computing the n-dimensional Delaunay tessellation*, 1981.
- S. W. Sloan, *A fast algorithm for generating constrained Delaunay
  triangulations*, Computers & Structures 47, 1993; M. V. Anglada, *An
  improved incremental algorithm for constructing restricted Delaunay
  triangulations*, Computers & Graphics 21, 1997.
- J. R. Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast
  Robust Geometric Predicates*, DCG 18, 1997.
- H. Borouchaki, P. L. George, F. Hecht, P. Laug, E. Saltel, *Delaunay mesh
  generation governed by metric specifications*, 1997.
- Y. Zhou, D. Zint, N. Izadyar, M. Tao, D. Panozzo, T. Schneider,
  *Topology-First B-Rep Meshing*, 2026, arXiv:2604.02141 (for refused faces,
  later).
- L. Piegl, W. Tiller, *The NURBS Book*, 1997.

## The polyhedral wall on the exact faces (step 4, 2026-12-11)

`kofl mesh` and the patch tools read a STEP file as its start mesh, and
the wall remesh (Botsch and Kobbelt 2004, as for an STL) projects onto the
exact geometry instead of the start triangles: `remesh::Closest` is the
projection target, `exact_source::ExactFaces` (trimmed faces, numerical
closest point per face) and `ExactCurves` (followed CAD edges, boxes of
the control points first) implement it.

Lessons:

- The remesher takes its curvature sizes from the start mesh (normal
  cycle, Cohen-Steiner and Morvan 2003) and leaves out edges bent more
  than its feature angle (30 degrees). A start mesh with 30 degree turns
  read a pipe as flat; the start mesh now turns at most 15 degrees.
- The chord tolerance grows beside relaxed sharp edges (0.5 of the edge).
  A start mesh turns sharply also inside smooth faces near singular
  points, so with exact faces the relaxed edges come from the CAD
  classification, not from the start mesh's angles. With the angle rule
  the elbow kept 23 such edges and missed the tolerance by 3.7 times.
- Patch maps name facets by number, so the start mesh must be the same in
  every run: the tessellator uses a fixed hasher, and its options depend
  on the file alone (1/2000 of the diagonal, 15 degrees, 1/20 of the
  diagonal).
- Followed edges are matched in space (both ends on a curve within 1e-7
  of the diagonal, the middle within a tenth of the edge), because the
  source of the remesh is not the start mesh itself (caps meshed in their
  plane, shells imprinted).

Elbow STEP at coarse: 19,279 cells, none failing the solver rules; wall
1.98e-4 m from the exact faces, within the tolerance; ports 0.16 percent
below the disc area (polygon chord).
