# CORE-10: flat walls in the scaffold (boundary recovery and flat tetrahedra)

Design note of ALG-16 (2026-12-05). Question: `kofl mesh` failed on the engine chamber with a 45 degree valve seat (`test-fixtures/engine-chamber`, `make_chamber.py --lift L`, `settings.json`) at 19 of 61 valve lifts between 2 and 8 mm. Two failures showed up. In the first, the wall recovery of the tetrahedral scaffold stopped at its budget or with edges of 10⁻⁸ m at the valve stem. In the second, one or two cells failed the solver rules with a negative face pyramid. The epoch planner of the motion line (KE2b) remeshes the moved surface at any valve lift, so every lift must mesh, and the fix must not be a fixture tweak. The outcome is built in [`scaffold.rs`](../crates/mesh-algorithms/src/scaffold.rs): flips of tied wall diagonals in the recovery, flat wall tetrahedra left outside, and a centre point for flat tetrahedra across a gap.

## What was wrong

All three causes have one root. Every facet of a CAD surface of revolution lies between two rings of the same point count, so it is a rectangle (on a cylinder) or an isosceles trapezoid (on a cone or a flat annulus). Both shapes have their four corners on one circle. In a plane, both diagonals of such a quadrilateral are Delaunay edges. The STL picks one diagonal, and the Delaunay tetrahedralization of the points picks one too. That second pick is a tie, and the rounding of the coordinates decides it. Exact predicates (Shewchuk 1997) make the decision consistent, but they cannot make it agree with the STL.

1. **The recovery split the valve stem without end.** The stem (radius 4 mm, 32 facets) is a row of planar strips about 0.8 mm wide and 2 mm long. Where the tetrahedralization took the other diagonal of a strip, the wall edge was missing. The recovery split it at its midpoint (Murphy, Mount & Gable 2001; Cohen-Steiner, Colin de Verdière & Yvinec 2002). The halves again formed quadrilaterals with their corners on one circle, so the new edges were ties again. Edges halved in every pass until they reached 10⁻⁸ m or the 50,000-point budget (lifts 2.0 to 2.5, 4.1 to 4.4, 6.0 to 6.4 mm).
2. **A flat tetrahedron sat on two wall triangles of one plane.** Its four corners are the corners of one planar wall facet. Its volume is rounding noise (mean ratio about 10⁻¹⁰), and the flood from the bounding box put it inside. Each of its corners then got a corner piece of zero volume in the median dual. A split cannot mend such a cell. That was the negative pyramid (lifts 3.9, 4.0, 5.0, 5.8 mm).
3. **A flat tetrahedron sat across the valve–seat gap.** The valve and the seat are two parallel 45 degree cones with rings at the same angles. Two points of a valve ring and the two matching points of a seat ring lie on two parallel chords, so they too lie on one circle. The tetrahedron between them has four wall corners, no wall face and no volume. The sliver pass left it to edge removal, which could not remove it. This cause appeared once causes 1 and 2 were fixed (lifts 4.1, 4.25, 4.5 mm).

The flat valve of the KE2b planner fails the same way at `size.max` 0.005 (lift 6.6 mm, edges of 8·10⁻⁹ after 63 passes).

## Candidates

**Graphics first (OBJ-19).**

- *Edge flips in a plane, Lawson's algorithm.* Lawson (1977) makes a triangulation of points in a plane Delaunay by flipping the diagonal of every convex quadrilateral whose opposite angles add up to more than π. The intrinsic Delaunay triangulation of a surface does the same with intrinsic lengths. Fisher, Springborn, Schröder & Bobenko (2007) give the flip algorithm, and Sharp, Soliman & Crane (2019) give the data structure for flips on any triangle mesh. On a planar facet the intrinsic flip is the ordinary flip, and the wall keeps its exact shape. Dyer, Zhang & Möller (2007) flip the edges of a surface mesh to make it Delaunay before a volume mesher sees it. Botsch & Kobbelt (2004) use flips with splits and collapses in isotropic remeshing. Read: the papers; no source.
- *Robust predicates and constructions* (Lévy 2016, the PCK of Geogram; Edelsbrunner & Mücke 1990, simulation of simplicity). They make every decision of the tetrahedralization consistent, ties included. They do not make it pick the diagonal the wall picked, which is the defect here. The scaffold already has exact signs.
- *Envelope meshing* (TetWild, Hu et al. 2018; fTetWild, Hu et al. 2020). Robust on any input, but the wall moves inside a tolerance. Rejected: two meshes of the chamber must bound the same polyhedron to hand over exactly (MOT-14), so the wall must stay exact.

**Classical (tetrahedral meshing).**

- *Constrained Delaunay tetrahedralization* (Shewchuk 2002; Si & Gärtner 2005, the method of TetGen). Missing faces are recovered by re-triangulating cavities, with Steiner points only where the constrained triangulation does not exist. A missing edge that is only a tie is the simplest case: the triangulation already holds the other diagonal, and the wall facet may take it. The full method would also recover missing edges that are not ties. It is the larger change, and the path if the limits below ever matter. Read: the papers; TetGen's source is AGPL and was not read.
- *Conforming recovery by splits only* (Murphy et al. 2001; Cohen-Steiner et al. 2002), as built before. Exact, but on ties it reproduces the tie (cause 1).
- *Move the wall points off the circle.* This breaks the tie, but it changes the wall. Rejected for the same reason as the envelope.
- *Flat tetrahedra* (Cheng, Dey, Edelsbrunner, Facello & Teng 2000, sliver exudation; Li & Teng 2001, random points near the circumcentre; Shewchuk 2002, edge removal). They are built for slivers with some volume inside the domain. A flat tetrahedron whose corners all lie on the wall needs either the wall changed, which is cause 2's fix, or a point inside its circumsphere, which is cause 3's fix.

## The method

1. **Tie flips in the recovery.** Before each pass of splits, take each missing wall edge that two wall triangles of one patch share (not a zero-thickness shell line, not the hex-core shell). Flip it when four conditions hold:
   - the two triangles lie in one plane (sine of the normal angle at most 10⁻⁹);
   - they form a strictly convex quadrilateral;
   - the angles opposite the edge add up to π within 10⁻⁹, so the corners lie on one circle;
   - the other diagonal is an edge of the tetrahedralization.
   
   The wall takes the tetrahedralization's pick, the edge is recovered without a point, and the wall keeps its exact shape. Up to 64 rounds run per pass. A flip only makes Delaunay edges, so the rounds end.
2. **Flat wall tetrahedra left outside.** After the flood, check each inside tetrahedron with exactly two wall faces of one patch that lie in one plane. Its other two faces are the other diagonal of the same facet. They become the wall, turned to the same outward side, and the tetrahedron goes outside. Its volume is rounding noise, so the domain volume does not change.
3. **A centre point for flat tetrahedra across a gap.** In the sliver pass, a tetrahedron whose four corners lie on the wall and whose mean ratio is below 10⁻⁶ gets its centroid, or a random point near it, as a candidate. Every sphere through a circle contains the disc of that circle, and the centroid lies in that disc, so the point removes the tetrahedron. It is inserted only when it lies at least 0.15 spacings from the wall, as for the other sliver points.

The flips are limited to ties on purpose. Flipping every pair that is not Delaunay in its plane (Lawson's full rule) also meshed the chamber, but it moved triangles of the furnace tube next to the side walls. The third wall layer then collided (`MESH006`, "layer 3 front: surface collision between facets 2442 and 2450"). With ties only, the furnace is byte for byte the mesh of main.

## Benchmark

Linux x86_64, 4 cores, release build, 2026-12-05. Main is 20a1c20 (PR 140). Each lift was meshed with the fixture's `settings.json` (`size.max` 0.003, `feature_angle` 2), 4 runs at a time.

**Lift scan, seat chamber.** The 31 lifts are the 0.25 mm grid from 2 to 8 mm without 6.25 mm, plus 3.9, 4.1, 5.8 and 6.1 to 6.4 mm (the lifts of the Mac check). The 61 lifts are 2.0 to 8.0 mm in 0.1 mm steps.

| Variant | 31 lifts | 61 lifts | Failures left |
|---|---|---|---|
| Main | 18 | 42 | recovery at 2.0–2.5, 4.1–4.4, 6.0–6.4 mm; pyramids at 3.9, 4.0, 5.0, 5.8 mm |
| Flips of every non-Delaunay pair | 24 | – | pyramids at 2.0, 3.0, 3.9, 4.0, 4.1, 4.25, 5.0 mm (cause 2 and 3) |
| … and flat wall tetrahedra left outside | 28 | – | pyramids at 4.1, 4.25, 4.5 mm (cause 3) |
| … and the centre point | 31 | 61 | none, but the furnace fails (see above) |
| **Built: tie flips, flat wall tetrahedra outside, centre point** | **31** | **61** | **none** |

On the 42 lifts that main meshes, the built variant has 13.5 % fewer cells (28,544 to 35,190 cells over the scan) because the stem gets no recovery points. Build time is 12.1 s against 14.7 s on average, with 4 runs at a time. Non-orthogonality, measured on the exported mesh with face fans from the node average and cell centroids:

| | Main (42 lifts) | Built (same 42) | Built (all 61) |
|---|---|---|---|
| Largest over the scan | 89.90° | 88.59° | 89.52° |
| Mean of the largest per lift | 87.42° | 86.26° | – |
| Faces above 80°, mean per lift | 48.0 | 31.7 | – |
| Faces above 70°, mean per lift | 286.8 | 207.3 | – |

**Other meshes, main and built:**

| Mesh | Main | Built |
|---|---|---|
| Elbow, levels coarse, medium, fine | 5,319, 8,959, 14,797 cells | the same meshes (0 flips) |
| Manifold, level coarse | 59,580 | the same (0 flips) |
| Cylinder of the motion fixture | 23,353 | the same (0 flips) |
| Furnace, one tube | 16,917 | the same (0 flips) |
| T-junction of the maintainer | 41,663 | 41,663 (0 flips) |
| Seat chamber, lift 8 mm (`chamber.stl`) | 34,050 cells, 960 recovery points, largest non-orthogonality 88.0°, 11.1 s | 29,297 cells, 0 recovery points, 535 flips, 123 flat wall tetrahedra, 86.4°, 10.1 s |
| Flat valve, lift 6 mm | 33,766 cells, 148 recovery points, 85.6° | 32,870 cells, 0 recovery points, 130 flips, 87.4° |
| Flat valve of KE2b, lift 6.6 mm, `size.max` 0.005 | fails (recovery, edges of 8·10⁻⁹ after 63 passes) | 12,011 cells, 0 recovery points, 406 flips |
| Pipe of radius 14 with a rod of radius 4, 32 facets each (unit test) | fails (36,118 points in 14 passes, budget 50,000) | 0 recovery points |

The wall deviation from the STL is 2.5·10⁻¹⁶ both ways on main and on the branch.

## A side effect: the region proposal keeps its old scaffold

With the flips on in `regions.propose`, the loop test of the proposer called the furnace chamber a sweep instead of an obstacle, and after four levels per slab fixed that, the header fill test (`square_tubes_join_both_headers`) failed on CI, not on the development machine: the sweep cuts follow the region scaffold, so a scaffold with two flips moved the cuts, and the remainder behind them then had an interior point 0.03 from a duct edge that the wall offset turned inside out (determinant −6·10⁻⁵ of a tetrahedron of 2.5·10⁻⁵). That fragility of the layer offset is older than this change and is not fixed here. `ScaffoldOptions::flat_walls` (default on) switches the three steps off; the region proposal uses it off, so its scaffolds, cuts and fills are those of main, and the loop test is unchanged.

## Second step (2026-12-23): the edges the recovery makes itself

Question: two flat plates across a box of 2 × 1 × 1 (12 STL triangles), at x = 0.7 and x = 1.4, as `shells` or as the contacts of `domains`, stopped the recovery at its budget: 41,431 points in 40 passes, edges down to 2·10⁻⁶, all of them in the flat top wall near (0.75, 0.88, 1). Plates at 0.5 and 1.5, 0.7 and 1.5 or 0.7 and 1.3 meshed. The input was clean: no point on an edge, no folded triangle, the shortest wall edge 0.05.

**Cause.** The remeshed wall is not Delaunay in its plane at a few edges, and they are no ties. The recovery splits such an edge at its midpoint and cuts the two triangles beside it in two. That leaves four new edges: the two halves, and the lines from the midpoint to the two opposite corners. Nothing makes them Delaunay in the plane. Where one is not, it is split again, and the triangles get thinner with every cut (a cut through the midpoint of an edge that is not the longest one makes the smallest angle smaller). On most walls a few points end it. On this one the splits fed each other: 3 edges in the first pass, 917 in pass 36, 28,466 in pass 39. The note's limit above already named the case ("a missing wall edge between two planar triangles that are not on one circle is still split").

**Candidates.** The same as above. Lawson's full rule (1977) on every pair is the graphics-side answer and was rejected because it changed the wall triangles of the furnace and its third layer collided. The constrained Delaunay recovery (Shewchuk 2002; Si & Gärtner 2005) is the classical one and the larger change. Between them: Lawson's rule only on pairs the recovery made.

**Built.** A missing edge between two triangles of one patch in one plane (the same tests as for a tie: sine of the normal angle at most 10⁻⁹, a strictly convex quadrilateral, the other diagonal an edge of the tetrahedralization) is also flipped when the angles opposite it add up to more than π and at least one of the four corners is a recovery point. The wall's own triangles are flipped on ties only, as before, so a wall that needs no recovery point is the mesh of main bit for bit. A flip in a plane keeps the wall's shape exactly.

**Benchmark** (Linux x86_64, release, 2026-12-23, main 35fe81c):

| Mesh | Main | Built |
|---|---|---|
| Box with plates at x = 0.7 and 1.4 (`kofl mesh`, `shells`) | fails (41,431 points, 40 passes) | meshes, volume 2 to round-off, plate areas 1 |
| Sheared bar (unit test: 12 × 1 × 1, the top strip sheared by two points) | fails (21,930 points, 8 passes) | 23 recovery points, 67 flips |
| Elbow, level fine | 0 recovery points | the same file |
| Manifold, level coarse (59,580 cells) | 0 recovery points | the same file |
| Seat chamber, lift 8 mm (29,297 cells, 535 tie flips) | 0 recovery points | the same file |
| Flat valve (33,504 cells, 136 tie flips) | 0 recovery points | the same file |
| Tee (6,834 cells) | 0 recovery points in the main scaffold | the same counts, points and volume; the file differs in a few bytes (the scaffold of the opening-slab field has recovery points) |
| Furnace, one tube | 48 recovery points, 16,936 cells, smallest cell 6.7·10⁻¹¹ | 23 recovery points, 5 flips, 16,147 cells, smallest cell 4.2·10⁻⁹, no layer collision |

The furnace is the mesh that Lawson's full rule broke. With the flips limited to the recovery's own pairs its layers do not collide, and it needs half the recovery points.

## Flat tetrahedra on inner surfaces (2026-12-24)

An inner surface (a zero-thickness shell, a contact between two regions) has tetrahedra on both sides, so a flat tetrahedron on two of its triangles cannot be left outside the way the outer wall does it. The surface has one diagonal of the planar quadrilateral, the tetrahedra on one side meet the other, and the flat one lies between. It must go: its corner of a dual cell has no volume, and when that cell is split (at a re-entrant edge, or because it fails a rule) the corner can end up as a cell of its own, which no further split mends.

The sliver pass already removed most of them by edge removal around the other diagonal (Shewchuk 2002, the fan triangulation of the ring). It fails on a ring of four where the two points beside the corners lie on a line along that diagonal: then no fan separates the diagonal's two ends. This is what a strip of quadrilaterals makes (the side of a swept plate in a hole, a tube end as a ring of trapezoids): the six points lie on one sphere and the tetrahedralization is free to pick this arrangement.

Candidates:

| candidate | what it does | verdict |
|---|---|---|
| Edge removal on the tetrahedron's own side only | as before | leaves the ring-of-four case |
| Turn, then edge removal on the far side | the surface takes the other diagonal (same plane, same normal side, same tag), the flat tetrahedron is then on the far side, and the old diagonal is removed there; undone when the far side has no room either | **built** (`turn_inner_diagonal`) |
| A point at the centroid | as for a flat tetrahedron across a gap | not possible: the centroid lies in the surface |
| Keep the flat corner with a neighbour in the dual | never split a corner of no volume off a cell | not built: it treats the symptom in two places (first split, split again), and the flat tetrahedron still bends the faces of its cell |

Benchmark, heat exchanger assembly (13 solids, sizes 1.5 to 5.5 mm) with its tube sheets and baffles carrying the surface of a sweep (`research/thin-swept-prisms.md`), Linux x86_64:

| | before | with the turn |
|---|---|---|
| flat tetrahedra left on inner surfaces | 10 | 0 |
| cells of no volume at the first check | 8 | 0 |
| cells that fail the solver rules at the end | 9 (mesh refused) | 0 |

The same assembly with free triangles everywhere has none before or after: the free surface mesh does not line its points up. The turn changes two triangles of the surface mesh; the plane, the patch and the area stay, so the wall deviation and the exact faces behind the mesh are not touched. What depends on the very triangles of the surface (the swept solids of `research/thin-swept-prisms.md`) looks them up after the scaffold is built.

## Limits

- A flat tetrahedron on an inner surface stays when neither side has room for the edge removal; nothing measured shows this case.

- The region proposal (`regions.propose`) does not use these steps, so a surface like the seat chamber can still fail in it where the recovery blows up. Of the wall's own triangles only ties are flipped. A missing wall edge between two planar triangles that are not on one circle is still split once; since 2026-12-23 the edges that split leaves are flipped (second step above), which ends the cascades found so far. A wall that is not Delaunay in its plane still gets one recovery point per such edge. Lawson's full rule would avoid those points but broke the furnace layers; that collision needs a look first. The constrained Delaunay recovery (Shewchuk 2002; Si & Gärtner 2005) is the general answer.
- A flat tetrahedron with no or one wall face, or one whose centroid lies closer than 0.15 spacings to the wall, stays. If its cells fail, the solver rules then refuse the mesh (`MESH006`).
- Measured on Linux only. The flips depend on the same rounding as the tetrahedralization, so a lift that meshes here should mesh on the Mac. The Mac check runs the scan again.
- The cell counts of the chamber meshes change. Gallery row 140 (`engine-chamber-valve`) now has 29,297 cells instead of 34,050. Its worst face at rest is 86.4 instead of 88.0 degrees, so the raised limit is 88.4 instead of the cap of 89.9. One mesh still carries the valve about 1.75 mm towards the seat: 1.75 mm passes and 2 mm breaks the limit at 88.42 degrees. Two chamber meshes (lift 8 and 7.6 mm) hand over to 10⁻¹⁴ in rows and columns and 6·10⁻¹³ in moments. Gallery entry 144 (the planner on the flat valve, `size.max` 0.003) was recorded with the mesher before this change; its meshes now have other cell counts.
- A moved mesh tangles a few cells (more at small lifts: 22 to 34 at 2.6 to 2.2 mm, against 1 to 6 at 5 to 8 mm on main and here). Their hand-over needs the signed pairs of format 0.3 (PR 144) and a pair centroid that is not clamped when the pair has a negative piece (fixed here, `a_pair_with_pieces_of_both_signs_keeps_its_moment`); then the hand-overs from 2.6 to 2.2 mm up to 7.0 to 6.6 mm close to 3·10⁻¹² or better.

## Sources

- C. L. Lawson, *Software for C¹ surface interpolation*, in J. R. Rice (ed.), Mathematical Software III, Academic Press 1977, 161–194.
- M. Fisher, B. Springborn, P. Schröder, A. I. Bobenko, *An algorithm for the construction of intrinsic Delaunay triangulations with applications to digital geometry processing*, Computing 81(2–3), 2007, [doi:10.1007/s00607-007-0249-8](https://doi.org/10.1007/s00607-007-0249-8).
- N. Sharp, Y. Soliman, K. Crane, *Navigating intrinsic triangulations*, ACM Transactions on Graphics 38(4), 2019.
- R. Dyer, H. Zhang, T. Möller, *Delaunay mesh construction*, Eurographics Symposium on Geometry Processing 2007, 273–282 ([digital library](https://diglib.eg.org/xmlui/handle/10.2312/SGP.SGP07.273-282)).
- M. Botsch, L. Kobbelt, *A remeshing approach to multiresolution modeling*, Eurographics Symposium on Geometry Processing 2004.
- B. Lévy, *Robustness and efficiency of geometric programs: the Predicate Construction Kit (PCK)*, Computer-Aided Design 72, 2016, 3–12.
- H. Edelsbrunner, E. P. Mücke, *Simulation of simplicity*, ACM Transactions on Graphics 9(1), 1990, 66–104.
- Y. Hu, Q. Zhou, X. Gao, A. Jacobson, D. Zorin, D. Panozzo, *Tetrahedral meshing in the wild*, ACM Transactions on Graphics 37(4), 2018; Y. Hu, T. Schneider, B. Wang, D. Zorin, D. Panozzo, *Fast tetrahedral meshing in the wild*, ACM Transactions on Graphics 39(4), 2020.
- J. R. Shewchuk, *Constrained Delaunay tetrahedralizations and provably good boundary recovery*, Proceedings of the 11th International Meshing Roundtable, 2002.
- J. R. Shewchuk, *Two discrete optimization algorithms for the topological improvement of tetrahedral meshes*, 2002.
- H. Si, K. Gärtner, *Meshing piecewise linear complexes by constrained Delaunay tetrahedralizations*, Proceedings of the 14th International Meshing Roundtable, 2005, 147–163.
- M. Murphy, D. M. Mount, C. W. Gable, *A point-placement strategy for conforming Delaunay tetrahedralization*, International Journal of Computational Geometry and Applications 11(6), 2001 ([pdf](https://www.cs.umd.edu/~mount/Papers/pcc.pdf)).
- D. Cohen-Steiner, É. Colin de Verdière, M. Yvinec, *Conforming Delaunay triangulations in 3D*, Symposium on Computational Geometry 2002.
- S.-W. Cheng, T. K. Dey, H. Edelsbrunner, M. A. Facello, S.-H. Teng, *Sliver exudation*, Journal of the ACM 47(5), 2000, 883–904.
- X.-Y. Li, S.-H. Teng, *Generating well-shaped Delaunay meshes in 3D*, Symposium on Discrete Algorithms 2001, 28–37.
- J. R. Shewchuk, *Adaptive precision floating-point arithmetic and fast robust geometric predicates*, Discrete & Computational Geometry 18, 1997.

Only papers were used. No source code of any of these projects was read.
