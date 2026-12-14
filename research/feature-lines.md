# Feature lines: detect, keep or relax, small features

Design note for the crate [`mesh-features`](../crates/mesh-features/src/lib.rs) (requirements FE-01 to FE-16, section 4d), 2026-12-10. Question: why could a clean STL not be meshed, and which edges of a triangulated surface must a mesh follow?

## The case

The maintainer's STL (confidential, not in the repository): an intake plenum, a port, four valves and a cylinder; 36,448 triangles of about 5 mm, closed, manifold, one piece. `kofl mesh` (main 9f0243e, openings from `patch.detect_ports`) stops with MESH006 in three variants: wall recovery asks for more than 63,708 extra points near the valves (defaults), again with `advanced.feature_angle` 60, and "incompatible sharp wall normals" at a valve seat with `--min-size 1.5`.

The wall remesh keeps every edge that turns more than the feature angle. On this surface that is not a set of edges but noise around them:

| Angle | Lines | Closed | Ends in the open | Lines under 2 mm |
|---|---|---|---|---|
| 20° | 711 | 8 | 297 | 335 |
| 30° (the default) | 247 | 10 | 342 | 143 |
| 45° | 112 | 14 | 188 | 83 |
| 60° | 58 | 12 | 92 | 8 |

No single angle separates the real edges (rims, seats, the port and stem intersections) from the facets of the curved faces. Besides the lines there are rings between two lines that are narrower than a cell, and gaps of 0.55 mm (valve stem in its guide) and 1.45 mm (valve to seat).

## Method

**Detection** (`detect`). An edge is strong from 40°, on an open border and between patches. A strong line that ends in the open is continued along edges of 20° or more that go straight on (within 45° of its direction), and the continuation is taken only when it reaches another line: hysteresis as in Canny's edge detector (Canny 1986), applied along the line as in the feature-line extraction of Hubeli and Gross (2001), who also thin and chain a weighted edge set. Lines are cut where three or more meet, where one ends and where the line turns more than 65°.

**Proposal** (`propose`). Rules relax lines, weakest evidence first, and the remaining edges are chained again after every rule, so a crease that noise cut into pieces is judged as one line: (1) stubs, (2) shallow lines (mean turn under 40°), (3) facets of a curved face (a face narrower than one cell on both sides; the faces merge and are measured again), (4) of the lines around a remaining narrow face the one with the smallest turn, one at a time, (5) short runs (under 2 cells), (6) open lines with an end that meets no kept line. The width of a face is 2 A / P, as for the block mesher's virtual topology ([block attachment](block-geometry-attachment.md)). The order matters: on an 8-sided round bar the facet lines cut the rims into pieces shorter than a cell, so "short" must come after the facet rule, which lets the rims close again.

The size of the cells decides: the same 8-sided bar keeps only its rims with cells larger than its facets and all its lines with cells much smaller. That is the difference to a pure angle test, and to curvature-based tests (a normal-cycle curvature cannot tell an 8-sided prism from a round bar either; only the scale the mesh will resolve can).

**Small features** (`small_features`). Short lines and narrow faces come from the proposal. Thin gaps and thin walls are measured with one ray per triangle from its centroid along its normal (inward: gap, outward: wall) to the first triangle that faces it within 30° of opposite, through a bounding-volume tree; triangles that touch or face each other across the gap are one feature. The medial ball of [thin gaps](thin-gaps.md) is the more exact measure and stays the size source of the mesher; the ray is the cheap finder that names the places.

## Result on the case

With 3 mm cells and a smallest cell of 0.5 mm: 220 candidate lines, 0.02 s; small features 0.08 s more (one thread).

| Class | Reason | Lines | Length |
|---|---|---|---|
| keep | sharp, long and connected | 14 | 1,848 mm |
| relax | shallow | 79 | 279 mm |
| relax | beside a narrow face | 7 | 609 mm |
| relax | ends in the open | 6 | 207 mm |
| relax | facet of a curved face | 4 | 20 mm |
| relax | stub | 5 | 13 mm |

Kept: the rims of the plenum, the piston end and the cylinder top, the four valve circles, the stem and port intersections. Small features: 15 narrow faces, 5 short lines, 16 thin gaps of which 4 stop a run (the two stem guides at 0.55 mm, the two valve seats at 1.45 mm), 7 thin walls. Two sharp lines (87 mm at 83° and two of 33 mm at 70°) are relaxed because both ends are in the open. They stay relaxed and are listed as small features of the kind "sharp line with a loose end" (maintainer's card of 2026-12-10), so a person can keep them by hand.

With `advanced.feature_lines` (and `advanced.thickness` with `across` 3, `min_size` 0.18, so the four gaps are resolved) `kofl mesh` meshes the case: 293,830 polyhedra in 9 minutes (wall remesh 140 s, scaffold 165 s in all, cells, layers and checks 370 s), every cell passes the solver rules. Not good yet: the largest non-orthogonality is 89.99 degrees, the lowest core sphericity 0.005, the layers are squeezed at about half of the wall points (thinnest first layer 0.005), and the wall cuts relaxed sharp lines by up to 0.83 mm. Four things were needed beyond the lines themselves: the chord tolerance is relaxed to half a local edge beside a relaxed sharp line (the deviation pass split facets there down to 0.007 mm before); a wall point with more than three wall sectors gets the least-squares layer direction, one whose mitered direction hardly leaves a facet the centre of the cone of its facet normals; openings a hair out of plane (0.0005 and 0.0006 mm here) are laid flat; the last opening check compares against the opening's mean plane. `patch.detect_ports` took only part of the plenum opening for the same out-of-plane reason; the patch map was completed by hand.

## Where the poor cells of the case are

Sphericity per cell from the solver mesh file (293,830 cells, median 0.72): 1,528 cells are below 0.2 and 489 below 0.1, 99 percent of them in the valve region, and they are tiny (median volume 6e-5 against 0.064 for all cells). 77 percent lie within 2 mm of one of seven narrow rings whose weaker line the proposal relaxes: the four valve seat chamfers (about 1 mm wide, 53 degrees), a 0.5 mm step around the cylinder top and the two stem tops (0.57 mm). 5 percent lie at the thin gaps, 6 percent at sharp lines with a loose end, 9 percent elsewhere. With 2 mm wall cells and a layer stack of 1.1 mm the mesh cannot go smoothly over a 1 mm chamfer.

Trial: both lines of every ring kept by hand (22 kept lines). The wall remesh and the wall recovery work (99,422 triangles, 135 s), but the wall layers do not: "inverted scaffold tetrahedron after wall offset". The layer squeeze limits layers by the gap in front of a wall, not by the width of the face they stand on.

## Narrow rings resolved (card "Resolve the rings", 2026-12-10)

Built: a narrow face at least as wide as the smallest cell and at least four cells long keeps its lines (`ProposeOptions::resolve_rings`), the wall remesh takes the ring width as the size at those lines, and the layers on the ring are limited to half its width, growing back at 0.3 per length. One more layer rule was needed: where a sliver runs out on a kept line three wall sectors nearly lie in a fan, the exact miter was 6 layer heights long and the fronts collided at 2 percent of the height; the direction is now the centre of the cone when that is less than half as long.

On the case the proposal finds the seven rings by itself (22 kept lines, 7 narrow faces to resolve, 4 slivers relaxed) and the mesh builds: 278,156 polyhedra in 5.3 min (wall remesh 43 s, scaffold 61 s, cells and checks 232 s; before 9 min), 0 cells fail the solver rules, max non-orthogonality 89.99.

The poor cells did not go down: 1,669 below sphericity 0.2 (before 1,528), 511 below 0.1 (489). Per ring, cells within 2 mm, before to now: the four valve seats 101 to 88, 41 to 47, 14 to 71, 77 to 84; the 0.5 mm step at the cylinder top 131 to 340 (it now has 30,000 cells instead of 18,000); the two stem tops 445 to 451 and 444 to 455. The stem tops hold more than half of all poor cells, and there the ring is not the cause: about 31,000 cells of median volume 0.001 fill the 0.55 mm stem guide gap beside it, with three cells of 0.18 across and the layers squeezed to a few percent. The poor cells are tiny (median volume 6e-5; all together 2 of 2,082,778 volume units): they are the parts of cells that failed the solver rules and were split. So the earlier reading "77 percent at the rings" was a reading of place, not of cause.

## Open

- Surface file 1.1 and the tools (FE-07, FE-09); marks by hand in `kofl mesh`.
- `kofl mesh` with the lines: mesh quality at the valves, the wall remesh time (twice as long with the search for relaxed lines), `patch.detect_ports` on openings a hair out of plane, whether the setting becomes the default.
- Small holes and bosses; local sizes (the crate takes a size function, the first runs used a uniform size).
- Threads for surfaces of millions of triangles (FE-15).
- One edge model with the block mesher's rules of PR #155 (FE-04).

## Sources

- J. Canny, *A Computational Approach to Edge Detection*, IEEE PAMI 8(6), 1986 (hysteresis thresholds).
- A. Hubeli, M. Gross, *Multiresolution Feature Extraction for Unstructured Meshes*, IEEE Visualization 2001 (weighted edges, thinning into feature lines).
- M. Botsch, L. Kobbelt, *A Remeshing Approach to Multiresolution Modeling*, SGP 2004 (feature lines held in isotropic remeshing; the wall remesh follows it).
- T. Möller, B. Trumbore, *Fast, Minimum Storage Ray-Triangle Intersection*, Journal of Graphics Tools 2(1), 1997.

No source code was read for this crate.

### Layers taper at a small step (2026-12-11)

With layers of half the ring width the layers of the 0.5 mm step at the cylinder top fanned into its corner and the laminar FoehnCraft run diverged there. Two ways were tried. Ending the layers at the ring (the ring as a patch without layers, the walls beside it sliding along it) builds the cells, but at a step with one convex rim the ring plane is pushed over the layers of the wall below and the patch area check refuses the mesh (222 against 170 mm2). Tapering the layers to 5 percent of the ring width at its lines, growing back at 0.3 per length, keeps every patch and needs no new cell type: the step no longer fails in the flow run. The run still diverges, now at the two stem guide gaps (0.55 mm resolved with 3 cells of 0.18), which hold most of the skewed and highly non-orthogonal cells; that is a gap question, not a ring question.

### Capping dead-end gaps (2026-12-11)

With the layers tapered the flow run moved on to the two stem guide tops. There each valve pocket ends in an annular groove 0.6 mm wide and 0.7 mm deep: a gap that ends blind. Resolving it with three cells of 0.18 filled it with cells of a tenth of the wall spacing, and the skewed and very non-orthogonal cells of the mesh gathered there. An engineer closes such a groove by hand before meshing (card "Cap the dead-end gaps").

Method (`mesh-features`, `cap_gaps`):

1. The walls of the gap are found again from the stored place and width: the triangles whose inward ray meets a facing triangle within 2 widths, joined where they touch or face each other.
2. The triangles around the walls are split by longest-edge bisection (Rivara 1984) to half a width, so the mouth does not hang on a long facet of the wall across; no point moves.
3. Ends and floor join the walls where all their corners lie between them. The gap is dead-end when walls, ends and floor are one piece of surface whose border (one or two loops) lies within 2.5 widths of the border across: a gap open at both ends is either two pieces or has borders a passage length apart.
4. The direction of the gap is the axis of least spread of the walls' normals (eigenvector of their second moment), refined by the floor's normal. The mouth is the plane across it at the depth where nine tenths of the walls' border lie shallower; everything deeper that is joined to the floor goes, the triangles the plane crosses are split along it.
5. The mouth is filled with the triangulation of least area of its (planar) border, two loops joined by a bridge first (Liepa 2003, "Filling holes in meshes", area weight only), without flat triangles and without triangles that turn against the floor.

On the case both grooves are capped with about 25 mm² each (removing 80 mm² of groove wall); the valve seat gaps (1.45 mm, open to the cylinder) are passages and stay. The mesh has 241,947 cells instead of 271,734 and builds in 4.5 min. The cells above 85 degrees non-orthogonality at the stem tops fell by half or more, and the laminar FoehnCraft run went to iteration 60 instead of 16 to 18 before it diverged, still in a stem pocket, now in cells of fair quality (non-orthogonality up to 65 degrees, the solver's own evidence for cell quality 0.49). Below the cap the cone of the stem top and the bore are still 0.6 to 1.1 apart, so that short ring keeps its small cells.

Limits: the cap is one plane (a groove that bends along its depth is cut where its walls end); the search for ends and floor is quadratic in the number of wall triangles (about 4 s for a stem groove of the case after the split).

