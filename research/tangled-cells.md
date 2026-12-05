# CORE-09: tangled cells, the check and the fix

Design note of ALG-16 (2026-12-04). Question: `kofl mesh` wrote polyhedral meshes in which some cells pass through themselves. Every check passed (closed cells, positive volumes, face pyramids, faces pointing away), FoehnCraft read the meshes as valid, and the overlap of two such meshes (`motion.transfer`, MOT-14) did not close: pair volumes turned negative by up to 6·10⁻³ of a cell. How is such a cell found, cheaply and without false alarms, and how does the mesher stop making it? The outcome is built in [`mesh_algorithms::tangle`](../crates/mesh-algorithms/src/tangle.rs) (the check), the solver rules of [`duct/verify.rs`](../crates/mesh-algorithms/src/duct/verify.rs) (the mesher splits a tangled cell) and [`HandoffMesh::tangled_cells`](../crates/mesh-io/src/handoff.rs) (the count in the evidence of every mesh).

## What a tangled cell is

A finite-volume solver takes a face as the fan of triangles from its node average over its edges, and a cell as what the fans of its faces enclose. The hand-off joins the faces two cells share into one face (FoehnCraft allows one face per pair of cells), so that face is one fan too. A cell is **tangled** when two triangles of its shell pass through each other. Near the crossing, space is counted twice or taken off: the winding number of the shell is 2 or −1 there instead of 1 or 0 (Jacobson, Kavan & Sorkine-Hornung 2013 use the same number to tell inside from outside on defective surfaces). Volume, face areas and centroids are still those of a closed surface, so a flow solution on one such mesh is not disturbed by it. What breaks is everything that takes the cell as a set of points: the overlap with the cells of another mesh, a path traced through the cell's tetrahedra, a point-in-cell query.

## Why the mesher made them

The median dual puts one cell around each scaffold vertex; the face between two cells is the union of flat quadrilaterals around their common edge. Three things come together where the scaffold is anisotropic (on top of the wall layers at a wall edge with a large turning angle: valve rim, seat edge, port rim, a thin stem):

- the pieces of one face meet at a sharp angle (an L in the worst case),
- the face is fanned from the average of its nodes, which lies off that L, on the side the L opens to, so the fan cuts the corner,
- a neighbouring face of the same cell passes through the corner that was cut.

The cell on its own flat pieces is clean, which is why the mesher's own bookkeeping (corner pieces of tetrahedra, exact volumes) never saw it: the defect exists only in the geometry the solver receives. Lesson repeated from [pitfalls](../docs/pitfalls.md): validate what is exported.

On the engine chamber with a 45 degree seat (33,652 cells) 79 cells were tangled: 11 polygon prisms of the first layer at the seat edge, 68 core cells on top of the layers around the valve, the port and the stem, one at the piston edge. No boundary face was involved. The elbow (14,771 cells) had 11, Manifold at level coarse (59,012 cells) 57, the chamber with a flat valve (34,017 cells) 56. Block-structured meshes had none (every hexahedron of the two gallery cases checked is star-shaped).

## Candidates for the check

**Graphics first (OBJ-19).**

- *Triangle against triangle with orientation predicates only.* Guigue & Devillers (2003, INRIA) decide whether two triangles in space overlap from the signs of 4 × 4 orientation determinants alone, with no constructed point; Möller (1997) is the floating-point classic with computed intervals. With exact signs (Shewchuk 1997, already in [`predicates.rs`](../crates/mesh-algorithms/src/predicates.rs)) the test cannot be wrong by rounding. Read: the papers' abstracts and method descriptions; no source.
- *Exact self-intersections of whole meshes.* Campen & Kobbelt (2010) find and resolve all (self-)intersections of a polygon mesh exactly with plane-based geometry in an octree; Lévy (2025) does it with exact predicates, exact constructions and a combinatorial arrangement for mesh CSG. Both *repair* an arbitrary surface. A cell is a small closed surface that only needs a yes or no, so the pairwise test is enough; the arrangement would be the tool if tangled cells had to be cut apart at the crossing.
- *Winding numbers* (Jacobson et al. 2013) say what the defect means, but a check by sampling them is not exact.

**Classical (finite volume).**

- *Star-shaped about the centroid.* The validity notion of the polyhedral dual literature and of the solvers' cell checks: every tetrahedron (cell centre, face centre, edge) positive. OpenFOAM's `checkMesh` reports face pyramids and, with all geometry checks on, face tetrahedra and concave cells (documentation and printed logs only; its source is GPL and was not read); STAR-CCM+ grades "face validity" (below 1.0 some face normals point inward) and Fluent Meshing splits "concave cells" (quotes and links in the project's research on robust polyhedral meshing of 2026-11-24). A star-shaped cell cannot be tangled, so the rule is sufficient. It is far from necessary.
- *Ground truth: the overlap of a mesh with itself* (the KE1 operator, [note](motion-polyhedral-overlap.md)). A cell's overlap with itself equals its volume exactly when the winding number is 0 or 1 everywhere. Exact, but it clips every pair of tetrahedra of a cell and its neighbours.

## The method

1. **The shell** of a cell is the list of fan triangles of its faces as exported (after the merge per neighbour). A triangle face is one triangle.
2. **Sieve.** If every triangle is seen strictly from the front from the cell's centroid (one exact orientation sign each), the cell is star-shaped and clean. On the chamber 91 % of the cells end here.
3. **Pairs.** Of the others every pair of triangles is tested: two triangles cross when an edge of one passes through the inside of the other with its ends on the two sides (three plus up to three orientation signs). Triangles that share an edge are skipped (they can only meet in their plane); of two that share a corner only the edges opposite it are tested. Bounding boxes sort out most pairs.
4. **Rounding is not a tangle.** The points of a flat face lie in its plane only up to the rounding of their coordinates. The folded fan of a flat face that is not convex (an L-shaped wall polygon, the rest of a cross-section beside a shell) then crosses itself and the faces beside it by 10⁻¹⁶. This was found by an existing test, not by thought: a planar shell imprinted at a tilt into a grid reported one tangled cell of 130. A point therefore counts as off a plane, and a segment as passing beside an edge, only beyond 256 ε times the largest coordinate of the cell (the allowance the volume check already gives a flat face). What such a contact can count twice is below 10⁻¹⁰ of a cell, the closure limit of a hand-over. Signs stay exact; the allowance only widens "on the plane".
5. **Not reported:** a shell that touches itself in a point or along an edge without passing through, and triangles lying in one plane.

## Benchmark of the check

Chamber with seat, 33,652 cells, Linux x86_64, 4 cores, release build, 2026-12-04.

| Check | Cells reported | Truly tangled among them | Time |
|---|---|---|---|
| Star-shaped about the centroid (classical) | 3,091 | 79 | part of the 0.7 s below |
| Overlap of the mesh with itself (KE1, ground truth) | 79 | 79 | 46 s (4 threads) |
| Fan triangles crossing, exact signs (built) | 79 | 79 | 0.7 s (1 thread) |

The built check names exactly the cells of the ground truth, on this mesh, on the coarse elbow of main (4 against 4) and after the fix (0 against 0 on the chamber, the elbow and the Manifold; the self-overlap of the Manifold's 59,580 cells takes 72 s, the check 0.6 s). `cargo run --release -p mesh-engine --example tangle_benchmark -- MESH.vtkhdf` prints the three counts and times for any mesh file. The classical rule would refuse 9 % of the cells of a mesh that solves and hands over correctly; as a sieve in front of the pair test it is what makes the check cheap.

## Candidates for the fix

- **Split the cell (built).** What production dual meshers document for cells that fail: STAR-CCM+ splits concave cells, Fluent Meshing splits "concave cells, concave boundary faces, and stair-stepped poly cells" (same research). KoflCraft already splits a dual cell that fails the solver rules into parts made of whole corner pieces of tetrahedra, and repeats that on the exported mesh until no cell fails (`split_invalid`, the maintainer's choice of 2026-11-25). The tangle is now one of those rules, in both places: when a dual cell is first parted (parts grow only while their shell is not tangled) and in the repeat pass. A single corner piece has six flat faces and is convex, a single sub-wedge of a layer prism is a triangular prism: the repeat ends.
- **Move points until no fan crosses.** Garimella, Kim & Berndt (2013) follow their dual of a tetrahedral mesh by "a mesh untangling and quality improvement technique" (abstract; the full text was not read). Garanzha, Kaporin, Kudryavtseva, Protais, Ray & Sokolov (2021) untangle maps by minimising a regularised distortion energy that penalises inverted simplices, in two and three dimensions, with no guarantee stated in the abstract. Applied here the unknowns would be the free points of the dual (tetrahedron and face centroids), the simplices the fan tetrahedra of each cell. It would keep the cell count. Not built: the fan's apex and the cell centre are averages of the unknowns, the layer points cannot move, and without a guarantee the split stays as the net behind it. The benchmark below is what it would have to beat.
- **Keep the pieces of a bent face as several faces.** Exact and free of new cells, but a change of the hand-off rule "one face per pair of cells" that FoehnCraft's reader and the motion bundle rely on. Not built.

## Decision

The maintainer chose on two cards (2026-12-04): the mesher **splits** tangled cells, the variant built and measured below, and a mesh that still has a tangled cell is **refused**, not written with a warning.

## Benchmark of the fix

Same machine. "Before" is main at 3d48bc1. Largest non-orthogonality is unchanged in all four (89.92°, 89.99°, 89.17°, 89.94°).

| Mesh | Cells before | Tangled before | Cells after | Tangled after | Build before | Build after |
|---|---|---|---|---|---|---|
| Engine chamber, 45 degree seat | 33,652 | 79 | 34,050 (+1.2 %) | 0 | 5.8 s | 6.9 s |
| Engine chamber, flat valve | 34,017 | 56 | 34,242 (+0.7 %) | 0 | 5.4 s | 6.4 s |
| Elbow, bare STL, level fine | 14,771 | 11 | 14,797 (+0.2 %) | 0 | 2.2 s | 2.6 s |
| Manifold, bare STL, level coarse | 59,012 | 57 | 59,580 (+1.0 %) | 0 | 17.7 s | 17.8 s |

The elbow at the default level (with its patch map, the mesh of the fast tests) goes from 5,307 cells with 4 tangled to 5,319 with none.

Gallery and ladder meshes, same machine, 2026-12-04 (after the maintainer's decision). "Tangled before" is the count of the check on the mesh of main; the self-overlap named the same cells wherever it was run (all but the three largest).

| Mesh | Cells before | Tangled before | Cells after | Tangled after |
|---|---|---|---|---|
| Box with local sizes (gallery M2) | 13,831 | 17 | 13,911 (+0.6 %) | 0 |
| Manifold with its settings (gallery 26) | 137,682 | not counted | 138,115 (+0.3 %) | 0 |
| Furnace, one tube (gallery 57) | 16,458 | 80 | 16,917 (+2.8 %) | 0 |
| Furnace, yielding side walls (gallery 60) | 38,276 | 19 | 38,441 (+0.4 %) | 0 |
| Furnace, hex core (gallery 60) | 17,753 | 132 | 18,930 (+6.6 %) | 0 |
| Pipe with baffle and plate (gallery 70) | 34,368 | 321 | 36,311 (+5.7 %) | 0 |
| Seven-tube furnace (ladder) | 222,715 | not counted | 223,340 (+0.3 %) | 0 |
| Heat exchanger shell side (ladder) | 178,135 | not counted | 179,946 (+1.0 %) | 0 |

The cost per tangled cell is five to six cells on the chamber, the box and the furnace and about nine on the hex-core furnace and the yielding variant; the pipe with shells has the most tangled cells (0.9 % of its cells, six new cells for each) and the hex-core furnace the largest gain in cells. The seven-tube furnace and the heat exchanger stay inside their ladder bands (5 %).

The tangle rule only in the repeat pass (and not when a cell is first parted) gave 35,058 cells on the chamber in 20 rounds, each split tangling a neighbour; with the rule in both places it was 34,123 in 7 rounds, and it is 34,050 since rounding no longer counts as a tangle (point 4 of the method; before, parts with flat faces that are not convex were split for nothing). Leaving the faces towards the not yet parted rest of a cell out of the tangle test changed the counts by less than 0.3 % either way and was dropped.

## Limits

- The split costs about five cells per tangled cell on the chamber; one cell of the valve region became eight. An optimiser that moves points would avoid that.
- A part of a split cell has the cell's site as a corner. Where neither a step into the part nor the mean of its nodes sees every face, the Gmsh export (which fans a cell from a point) fans the part from that corner, of which it is a cone; before, such a part got a new point at the corner's place and tetrahedra of zero volume (one part on the coarse elbow).
- A cell whose layer prism is tangled and cannot be split further squeezes the layers under it (the existing retry) and, if that does not help, the build stops with the count of tangled cells.
- Contact without crossing is not reported; a crossing shallower than the rounding allowance is not reported.
- Not run here: the T-junction, the Voronoi core, and the regression ladder as such (its cases were built one by one with their scripts, without its time and memory budgets). A mesh that keeps a tangled cell after the splits is now refused where it was written before.
- The split leaves small parts: the smallest core cell of the box with local sizes went from 0.0087 to 0.0024 in size (cube root of the volume).

## Sources

- P. Guigue, O. Devillers, *Fast and robust triangle-triangle overlap test using orientation predicates*, Journal of Graphics Tools 8(1), 2003, 25–32.
- T. Möller, *A fast triangle-triangle intersection test*, Journal of Graphics Tools 2(2), 1997, 25–30.
- M. Campen, L. Kobbelt, *Exact and robust (self-)intersections for polygonal meshes*, Computer Graphics Forum 29(2), 2010, 397–406.
- B. Lévy, *Exact predicates, exact constructions and combinatorics for mesh CSG*, 2025 (requirements section 9a).
- A. Jacobson, L. Kavan, O. Sorkine-Hornung, *Robust inside-outside segmentation using generalized winding numbers*, ACM Transactions on Graphics 32(4), 2013.
- V. Garanzha, I. Kaporin, L. Kudryavtseva, F. Protais, N. Ray, D. Sokolov, *Foldover-free maps in 50 lines of code*, ACM Transactions on Graphics 40(4), 2021, [arXiv:2102.03069](https://arxiv.org/abs/2102.03069).
- R. V. Garimella, J. Kim, M. Berndt, *Polyhedral mesh generation and optimization for non-manifold domains*, Proceedings of the 22nd International Meshing Roundtable, Springer 2013, 313–330 ([abstract](http://imr.sandia.gov/papers/abstracts/Ga680.html)).
- J. R. Shewchuk, *Adaptive precision floating-point arithmetic and fast robust geometric predicates*, Discrete & Computational Geometry 18, 1997.
