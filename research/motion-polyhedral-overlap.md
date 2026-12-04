# MOT-14: the overlap of two polyhedral meshes with exact side decisions

Design note of ALG-16 for stage KE1 of the engine plan (moving meshes for FoehnCraft, requirements section 16a). Question: when the mesh of a motion bundle changes, how does every new cell learn which old cells it is made of, as overlap volumes V_ij and overlap centroids c_ij, so that the hand-over conserves to round-off, for cells of any shape and for two meshes whose faces lie in the same planes almost everywhere? The outcome is built in [`mesh_algorithms::overlap`](../crates/mesh-algorithms/src/overlap.rs) (the clipping) and [`mesh_engine::motion`](../crates/mesh-engine/src/motion/transfer.rs) (the operator, `motion.transfer`, events of kind `polyhedral`).

## What is hard about it

Two meshes of one domain are the degenerate case of clipping, not the general one. Their boundary faces lie in the same wall planes; in a KE0 bundle every side face of a column lies in a side face of the other mesh; shared corners and edges are the rule. A clipping whose side decisions come from rounded coordinates decides these cases by noise. The usual remedies are a tolerance (which then has to fit every cell size in the mesh) or a small perturbation (which gives slivers and loses the exact zero between cells that only touch).

The second difficulty is the shape of a cell. A polyhedral cell has warped faces, and a cell cut at a wall need not be convex. Its volume is defined by a convention (FoehnCraft: the sum of tetrahedra over the triangles from each face's node average to its edges), and the overlaps must fill exactly that volume.

## Candidates

**Graphics first (OBJ-19).**

- *Exact mesh arrangements with indirect predicates.* Cherchi, Livesu, Scateni & Attene (2020) resolve all intersections of a triangle soup exactly; Cherchi, Pellacini, Attene & Livesu (2022) build interactive mesh Booleans on it; Attene (2020) gives the indirect predicates: a point that is the intersection of a line and a plane, or of three planes, is never computed; its side of a plane is decided from the input coordinates with a filter and exact arithmetic behind it. From Kobbelt's group, Trettner, Nehring-Wirxel & Kobbelt (2022, EMBER) do the same with plane-based integer geometry. Read: the papers only. No source of these projects was opened (LIC-13).
- What this gives for the task: the idea that decides the design, *a constructed point is kept as its construction and tested through its inputs*. What it does not give directly: an arrangement is the overlay of two surfaces; the hand-over needs the volumes of the overlay of two *cell complexes*, pair by pair.

**Classical.**

- *Supermesh by clipping.* Farrell, Piggott, Pain, Gorman & Wilson (2009) and Farrell & Maddison (2011) intersect the elements of two tetrahedral meshes pair by pair and integrate over the pieces, which makes the Galerkin projection conservative; Menon & Schmidt (2011) extend it to cell-centred finite-volume variables on polyhedral meshes; Grandy (1999) is the early form for tetrahedra. Clipping is that of Sutherland & Hodgman (1974), in floating point.
- *Clipping of convex polyhedra with exact moments.* Powell & Abel (2015): a convex polyhedron clipped by planes one after the other, the volume and the higher moments by closed sums over the result. "Exact" there means exact integration of the clipped body, not exact arithmetic; for robustness they keep the clipped body a valid planar graph.

## The method

1. **A cell is a signed sum of tetrahedra** ([`TetSoup`]). Every face is the fan of triangles from its node average, and the cell is the sum of the tetrahedra from its centroid over those triangles, each with the sign of its orientation, decided exactly. A tetrahedron with a negative sign is taken off. This is the cell of the volume convention whatever its shape: a warped face and a cell that is not convex need no special case. Two cells that share a face share its triangles, so the cells of a mesh fill the domain without gap by construction. The centroid as the common corner (instead of a point of the cell) keeps the tetrahedra of a flat face away from zero volume.
2. **V_ij is a sum over pairs of tetrahedra:** V_ij = Σ s_a s_b · vol(T_a ∩ T_b), the same for the first moment. Two convex bodies, so one clipping kernel suffices.
3. **Two tetrahedra are clipped with exact side decisions on input points only** ([`Clipper`]). The first is clipped by the four face planes of the second (Sutherland & Hodgman, on face loops). A vertex of the body is a corner of the first, a corner of the second, an edge of the first through a face of the second, or an edge of the second through a face of the first, and is kept as that. Its side of a further plane is then:
   - a corner: one orientation determinant of four input points;
   - an edge of the first through plane k of the second, against plane m: planes k and m meet in the line of two corners of the second, and the side is the sign of the orientation of the two edge ends and those two corners (how two lines pass each other), times a parity;
   - an edge of the second through a face of the first, against a face of the second that holds one of its ends: decided by the signs of the two ends, or, when both ends lie on one side, by one *step* determinant det[b − a, c − a, q − p], which compares the distances of two points from a plane without either being a point of it.

   These are degree-3 polynomials of the input coordinates, as the plain orientation test, evaluated with a floating-point filter and Shewchuk's (1997) expansions behind it. No constructed point is tested, so nothing is perturbed, and zero is an answer: a vertex on a plane is known to lie on it, and two cells that only touch get no pair at all. That two tetrahedra were chosen as the bodies is what makes the indirect predicates this cheap: the general line-plane and three-plane points of an arrangement need polynomials of higher degree.
4. **Coordinates last.** The surviving vertices get coordinates from their input points; volume and first moment are closed sums over the faces of the body. Two details proved necessary, both found by tests and not by thought:
   - Where an edge passes a plane it almost lies in, the rounded determinants that place the vertex on the edge are noise. The exact decisions were made for the true vertex, the coordinates then describe another body, and the next plane cuts it wrongly: the closure of two layerings of one column was 4·10⁻³ for heights like 1/3. A determinant below 10⁻³ of the sum of its terms is therefore computed exactly and rounded once, value included ([`orient3d_value`]).
   - Coordinates are taken relative to the centroid of the new cell, so a vertex is rounded at the size of the cell and not at its distance from zero.
5. **Candidates** come from a uniform grid of bounding boxes. A box test never drops a pair with a volume in common (ALG-13).
6. **Identity cells.** A cell with the same points (to 10⁻¹² of its size) and, with the points matched, the same faces in both meshes is an identity cell and is not clipped; the solver copies its value.
7. **Measured, not assumed.** The operator is written only when the four closure measures of the format and the difference of the two domain volumes are below the limit (10⁻¹⁰ by default).

## Benchmark

`cargo run --release -p mesh-engine --example overlap_benchmark [-- --large]`, Linux x86_64 (Xeon 2.3 GHz, 4 threads), release build, 2026-12-04. The classical method is the same clipping with the signs of rounded determinants of computed coordinates, without tolerance or perturbation (coordinates local to the cell, as for the method). "Open": clipped bodies whose faces did not close. Rows, columns, moments: the closure measures of [motion-bundle.md](../docs/motion-bundle.md), section 6. "Closed form": the largest difference of a V_ij to cross-section times common height, relative to the cell.

| Meshes (`--large`) | Old, new cells | Method | Open | Rows | Columns | Moments | Closed form | Time (s) |
|---|---|---|---|---|---|---|---|---|
| layers: the same 576 columns, 6 and 9 layers | 3,456, 5,184 | exact | 0 | 1.8·10⁻¹⁵ | 1.4·10⁻¹⁵ | 3.3·10⁻¹⁴ | 2.1·10⁻¹⁵ | 1.97 |
| | | floating point | 2,328 | 1.4·10⁻¹ | 9.8·10⁻² | 2.0 | 1.4·10⁻¹ | 0.61 |
| sections: two cross-sections between the same walls, 6 and 9 layers | 3,456, 8,100 | exact | 0 | 8.1·10⁻¹⁵ | 3.0·10⁻¹⁵ | 7.8·10⁻¹⁴ | – | 1.41 |
| | | floating point | 39 | 4.9·10⁻² | 1.8·10⁻² | 3.3·10⁻¹ | – | 0.97 |
| warped: hexahedra with warped faces in a cube, 20³ and 25³ | 8,000, 15,625 | exact | 0 | 1.3·10⁻¹⁵ | 1.0·10⁻¹⁵ | 2.4·10⁻¹⁴ | – | 3.05 |
| | | floating point | 1 | 1.6·10⁻³ | 9.6·10⁻⁴ | 3.4·10⁻² | – | 2.39 |

Without `--large` (576 to 1,000 new cells) the picture is the same: exact 0 open and 1.4·10⁻¹⁵, floating point 230, 18 and 1 open and 9.6·10⁻², 4.8·10⁻² and 6.1·10⁻³.

Validity first: the floating-point clipping does not give a usable operator on any of the three, not even on the warped meshes, whose only coincident planes are the six walls. The exact method closes to round-off on all. Speed: exact costs 1.3 to 3.2 times the floating-point time; the factor is largest where most determinants are zero (the layers), since those are the ones computed exactly. On the warped meshes 0.4 million determinants were computed exactly for 20 million clipped pairs, on the layers 3.2 million for 10 million.

On real meshes (the elbow fixture, polyhedra with wall layers from `kofl mesh`, coarse 5,307 cells to medium 8,903 cells, 2026-12-04, same machine): 54,638 pairs, rows 3.7·10⁻¹⁵, columns 2.9·10⁻¹⁵, moments 2.8·10⁻¹³, domain volumes equal to 6.4·10⁻¹⁵, 6.4 s with the operator back. 768 and 1,497 tetrahedra of the two meshes are taken off their cells: these meshes have cells that are not convex or not star-shaped about their centroid, and they close like the others. The swept mesh of the same elbow (`--mesher auto`) is refused: its volume differs by 3.8·10⁻⁵, because no node of the sweep lies on the two corner edges of the bend, so its cells cut the corners (wall nodes up to 1.5·10⁻³ beside the edge).

Against the exact layer rule of KE0: the small cylinder and valve of the tests, built with `transfer` = `polyhedral`, give the identity cells, rows and pairs of the layer rule with volumes equal to 5·10⁻¹⁵ of the cell and centroids to 3·10⁻¹⁵ of its size (test `polyhedral_events_find_the_exact_layer_overlaps`). The cylinder of gallery 134 built that way closes to 2·10⁻¹⁴ in its 10 events.

What was not run: an arrangement code. Cherchi et al.'s and EMBER's implementations exist, but running one would need an overlay of cell complexes built on top of it, and their sources are not read here. The comparison with arrangements is on paper only, in the next section.

## Arrangements are not needed for cells that are not convex

The plan expected exact arrangements to be slower than convex clipping but necessary for the clipped, non-convex wall cells. With cells as signed sums of tetrahedra that case does not arise: a cell that is not convex is a sum with some negative terms, and the kernel only ever sees two tetrahedra. Measured on a U-shaped cell (test `a_cell_that_is_not_convex_keeps_its_shape`) and on the elbow meshes above. What arrangements do better is resolving many surfaces in one pass with shared vertices; here every pair of tetrahedra is clipped on its own, which costs time (about 2,000 clipped pairs per new hexahedron in the layer case) but not correctness, since every decision is exact and every piece closes.

## The same domain

Two meshes close to round-off only when they bound the same polyhedral domain. Planar walls do; two different triangulations of a curved wall do not, and their operator misses the difference of the two volumes. The engine plan already requires one surface triangulation of every wall for all epochs of a bundle (its section 8.3 and risk R4). KE1 measures and refuses; it does not repair. Meshes whose wall points differ in the last bits are the same domain for this purpose: the slivers between them are real overlaps of about 10⁻¹⁵ of a cell and are kept as pairs, since leaving them out is what limits the closure (it was 3·10⁻¹³ on the elbow with a cut-off at 10⁻¹² and is 4·10⁻¹⁵ with the cut-off at 10⁻¹⁵).

## Boundary faces later

`/faces/<patch>` of the transfer file is reserved (a new format version, to be agreed with the solver side). The clipping was designed so that it carries over: a boundary face is the fan of triangles the cells already use, two patches of the same wall lie in one plane, and the overlap of two triangles in a plane is the two-dimensional form of the same kernel (three edges clip, a vertex is a corner or an edge through an edge, the side decisions are `orient2d` of input points, which the block face overlay already uses). On a curved wall the two triangulations differ, and a rule for it (projection or a common surface triangulation) belongs to that format decision.

## Decision

Tetrahedron clipping with exact, indirect side decisions is the method of `motion.transfer` and of events of kind `polyhedral`. The floating-point clipping stays in the kernel as `Options { exact: false }` for this benchmark only; no tool offers it.

## Limits

- Time: about 2,600 to 5,100 new cells per second on 4 threads for hexahedra, about 1,400 for the polyhedral elbow meshes. A million cells is a matter of minutes to a quarter of an hour, not seconds. A cell-level test before the tetrahedron pairs (most candidate pairs of convex cells could be decided as a whole) is the first thing to do about it.
- Memory: both meshes as tetrahedra (24 per hexahedron, about 70 per polyhedron of the elbow meshes) and the whole operator are held in memory.
- The closure measure `moments` is taken about zero, so it grows with the distance of a cell from zero over its size (2.8·10⁻¹³ on the elbow against 4·10⁻¹⁵ for the volumes). It stayed far below the limit here; a very fine mesh far from zero would come nearer.
- Volumes only: no boundary faces (see above), no seals or regions (stage KE3).

## References

- Attene (2020), *Indirect predicates for geometric constructions*, Computer-Aided Design 126, doi:10.1016/j.cad.2020.102856.
- Cherchi, Livesu, Scateni & Attene (2020), *Fast and robust mesh arrangements using floating-point arithmetic*, ACM Transactions on Graphics 39(6).
- Cherchi, Pellacini, Attene & Livesu (2022), *Interactive and robust mesh Booleans*, SIGGRAPH Asia 2022, arXiv:2205.14151 (the journal issue was not checked).
- Farrell, Piggott, Pain, Gorman & Wilson (2009), *Conservative interpolation between unstructured meshes via supermesh construction*, Computer Methods in Applied Mechanics and Engineering 198(33), 2632–2642, doi:10.1016/j.cma.2009.03.004.
- Farrell & Maddison (2011), *Conservative interpolation between volume meshes by local Galerkin projection*, Computer Methods in Applied Mechanics and Engineering 200, 89–100.
- Grandy (1999), *Conservative remapping and region overlays by intersecting arbitrary polyhedra*, Journal of Computational Physics 148(2).
- Menon & Schmidt (2011), *Conservative interpolation on unstructured polyhedral meshes: an extension of the supermesh approach to cell-centered finite-volume variables*, Computer Methods in Applied Mechanics and Engineering 200, 2797–2804, doi:10.1016/j.cma.2011.04.025.
- Powell & Abel (2015), *An exact general remeshing scheme applied to physically conservative voxelization*, Journal of Computational Physics 297, doi:10.1016/j.jcp.2015.05.022 (pages not checked).
- Shewchuk (1997), *Adaptive precision floating-point arithmetic and fast robust geometric predicates*, Discrete & Computational Geometry 18.
- Sutherland & Hodgman (1974), *Reentrant polygon clipping*, Communications of the ACM 17(1).
- Trettner, Nehring-Wirxel & Kobbelt (2022), *EMBER: exact mesh Booleans via efficient and robust local arrangements*, ACM Transactions on Graphics 41(4), doi:10.1145/3528223.3530181.

Titles, authors, journals and the identifiers given were checked online on 2026-12-04; what could not be checked says so.

[`TetSoup`]: ../crates/mesh-algorithms/src/overlap.rs
[`Clipper`]: ../crates/mesh-algorithms/src/overlap.rs
[`orient3d_value`]: ../crates/mesh-algorithms/src/predicates.rs
