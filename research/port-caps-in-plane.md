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
