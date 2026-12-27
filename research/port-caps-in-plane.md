# Port caps meshed in their own plane

Refocus plan step 2 (2026-11-28, assessment recommendation R4: robustness
first). Code: `crates/mesh-algorithms/src/cap_mesh.rs`, called from the
scaffold build in `crates/mesh-engine/src/duct.rs` when the build has a
`rim_size` (every `mesh.setup_duct` partition has one).

## The failure

`patch.detect_ports` + `mesh.setup_duct` + `generate-duct polyhedral` on
`test-fixtures/elbow/elbow.stl` (five unit cubes, 44 facets) ran for about
12 minutes and was killed for memory (exit 137). The trace showed the cause
before the scaffold started: the wall remesh keeps the port caps as they
are, and each unit-square port is two STL triangles with four rim edges of
length 1. The setup asks for a wall size of 0.0147 to 0.135 and a rim size
of 0.0192, so every wall triangle on a rim edge was a sliver 1 long; the
remesh split and collapsed around them for 40 rounds, edges fell to
1.4e-11, the wall grew to 125,620 triangles, and the scaffold recovery then
had to recover 1-unit cap triangles among points 0.015 apart.

Tube caps (Manifold, furnace, heat exchanger) did not show it because their
STL rims already have a vertex every few degrees.

## The method

A cap is a planar polygon (possibly with holes), so it is meshed in 2D, the
standard route of surface meshers for planar faces:

1. Rim edges are cut into pieces of about the rim size. The wall triangle
   across each rim edge becomes a fan through the same points, so the
   surface stays closed and conforming and the cap keeps its outline and
   area exactly.
2. The pieces form a constrained Delaunay triangulation in the cap's plane
   (the existing `planar` CDT: Bowyer–Watson insertion with exact
   orientations, Shewchuk 1997; constraint recovery by flips, Sloan 1993;
   constrained Delaunay, Chew 1989). The inside is found by the winding
   number of the directed rim, so caps with holes work.
3. Delaunay refinement inserts circumcentres of triangles whose
   circumradius exceeds 0.7 of the target size or 1.5 of their shortest
   edge (about 19°), the classic Chew/Ruppert/Shewchuk rules (Chew 1989;
   Ruppert 1995; Shewchuk 2002). A circumcentre closer to the rim than 0.45
   of the size is skipped instead of splitting the rim, since the rim is
   already sampled at that size. The size grows from the rim size at the
   wall's gradient rate up to the background size (size field or
   `max_size`).

A cap whose corners lie more than 1e-6 of its size off its plane is left as
it was, and so is a cap whose rim edges are all within twice the rim size
(`COARSE_RIM`): tube caps already fit, and the sweep fill's cut caps must
keep their triangles node for node (they are also marked `fixed_caps`).
The first version meshed every planar cap; that changed the 48-gon pipe
caps of `shell_duct::a_half_baffle_and_a_plate_cut_into_the_voronoi_core`,
which then failed on GitHub's runners ("a boundary face is listed twice")
while passing on the cloud machine: the Voronoi core (on hold) is fragile
to such changes, so caps that already work are left alone.

Graphics-community check (OBJ-19): the wall itself is the
Botsch & Kobbelt isotropic remesh; for a planar face the 2D Delaunay
refinement is the accepted method with angle guarantees, and running the
3D remesher on the cap instead would only approximate it.

## Results (cloud, 4 cores, release)

| Case | Before | After |
|---|---|---|
| Elbow, bare STL, automatic | killed after ~12 min (out of memory) | 3.1 s, 14,771 cells, 0 failing the solver rules, volume 5.0 exact, port areas 1.0 exact; caps 2,462 triangles, smallest angle 24.5° |
| Manifold, bare STL, size factor 2 | 59,012 cells | 59,012 cells (caps fit the rim size, unchanged) |
| Manifold, hand ports | 137,682 cells | 137,682 cells (unchanged) |
| 7-tube furnace | 222,715 cells | 222,715 cells (unchanged) |
| Heat exchanger shell side | 178,135 cells | 178,135 cells (unchanged) |

All of these are cases of the regression ladder (`tests/ladder/ladder.toml`).

## The rim of a cap at a sharp edge (2026-12-26)

A duct whose section is a wedge (base 1, length 0.5, an inlet and an
outlet, default settings) was meshed for 26 angles at its apex. Up to 45°
the two walls at the apex count as a gap (`sizing::thickness`), so the
wall is meshed down to the smallest size along the sharp edge.

| Angle at the apex | Before | After |
|---|---|---|
| 20°, 22°, 25° | `MESH006`, the wall recovery needs more than 50,000 extra points | meshed |
| 28° | `MESH006`, the layer fronts collide at the outlet | meshed |
| 30° | `MESH006`, wall recovery | meshed |
| 33°, 35° | meshed | meshed |
| 36° | `MESH006`, wall recovery | meshed |
| 38°, 39°, 39.9°, 40° | meshed (10,787 cells at 38°, 10,613 at 40°) | meshed (9,890 and 9,769) |
| 40.01°, 40.1°, 41°, 42°, 43°, 44°, 44.9°, 45° | `MESH006`, wall recovery | meshed (9,721 to 9,928 cells) |
| 45.1°, 46°, 50°, 60°, 75° | meshed (no gap: 4,249 to 4,499 cells) | the same meshes |
| 90° (its corners at the base are 45°) | meshed, 16,918 cells | meshed, 16,701 cells |

Thirteen of the 26 failed, and which did hung on the last digits of the
inner mesh. FoehnCraft reads the meshes of 20°, 30° and 43° back as
valid; where both versions mesh, the faces steeper than 70° fall from
2,689 to 973 at 40° and from 2,471 to 1,381 at 38°.

Three causes, each with its mend:

1. **An even rim beside a graded wall.** The rim of a cap was cut in
   even pieces of the rim size (0.033 here) and is kept by the wall
   remesh, while the wall beside it went down to edges of 0.0001 at the
   apex. A wall vertex then lay 0.00001 beside a long rim edge. Such an
   edge is in no Delaunay tetrahedralization of the surface's points, and
   the recovery by Steiner points (which protects input vertices by
   concentric shells, after Murphy, Mount & Gable 2001 and Cohen-Steiner,
   Colin de Verdière & Yvinec 2002) trebles its splits pass by pass
   there, since the offending vertex is one of its own split points
   mirrored across the edge (the encroachment cascade at small angles of
   Ruppert 1995 and Shewchuk 2002). At 40° no edge happened to be
   missing; at 40.01° seven were. Mend: each even rim piece is halved
   while it is longer than 1.5 times what the wall beyond it asks in a
   gap (`cap_mesh::gap_cuts`; the engine passes the medial-ball size of
   the uncapped surface). The recovery then needs no pass at any of the
   26 angles.
2. **A rim that keeps its layers.** The cap of an opening shrinks about
   its centre (one similarity keeps every cap triangle), so a rim vertex
   also slides along the wall: 1 / sin(a/2) heights per height beside a
   corner of angle a, 2.9 at 40°. The wall beside the rim was squeezed to
   0.3 of the gap (the height scaling of Garimella & Shephard 2000 and
   Dyedov et al. 2009) but the rim kept its whole height, and with the
   fine rim of mend 1 its vertices passed each other. Now the rim gives
   way with the wall (unless it must keep its stack, as the cut of a
   sweep fill): the whole way of a sliding vertex is held to 0.3 of the
   gap, and gaps that much wider are looked for; along an edge the share
   changes by no more than half the edge over that way, so no neighbour
   is passed; a vertex inside the cap takes no more than the mean of the
   shares around it (a few Gauss-Seidel sweeps of the discrete harmonic
   blend, from above), so the cap shrinks with its rim. Beside a tip the
   way is then 0.3 x 2 d tan(a/2) at the distance d from the apex: a
   stretch of the cap by a fixed factor, whatever the mesh.
3. **A slide taken for a miter.** The wall vertices within four layer
   stacks of a cap take the cap's slide, fading out. A layer direction
   longer than three heights is replaced by the most normal one (long
   miters travel far sideways), and beside a corner sharper than 39° the
   slide alone is that long: single wall vertices stood still between
   neighbours that slid, and the inner cells between them turned over (21
   at 30° before the first round of the wall offset, none after). The
   slide is no part of the miter now.

With the three, the layers of the duct of 40° yield in no round of the
wall offset (8 rounds before, with 9 to 11 inner cells turned over in
each of the first three), and those of the duct of 90° in 6 rounds
instead of 9 (122 inner cells turned over at first instead of 145).

Not changed: the similarity itself. In a long narrow cap a rim point far
from the centre still slides by several heights where no gap limits it
(one or two inner cells turn over at first at 20° and 42° and the layers
there yield for a round or two). A cap offset by the wall's own layer
height (a straight-skeleton offset of the rim) would end that; it is the
larger change and was not needed here.

A block with a wedge-shaped bore as a STEP assembly (30°, 40°, 43°) is
meshed by both versions to the same file: assemblies set no size by gaps
yet.

The time of the wall mesh rises with the finer rim (more wall triangles
fan out from it, and each is cut into gap pieces): 13 s instead of 8 s
at 40°, 21 s at 20°. Pieces wholly below the smallest size could be
kept whole; not done here.
