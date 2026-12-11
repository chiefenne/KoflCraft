# Merging cells across poor faces (CORE-11)

Status: built 2026-12-11, opt-in (`advanced.merge_cells_above`).

## Problem

The polyhedral mesher splits every cell that breaks a solver rule
(CORE-09), so every written mesh is valid. Valid is not always good: in
narrow dead-end pockets (on the maintainer's confidential case, the
clearance grooves at two valve stem guides) the core cells are squeezed and
interior faces reach 89.8 degrees of non-orthogonality. FoehnCraft diverges
there. A deeper cap of the pocket did not mesh (the layer fronts collide at
the cap rim), so the maintainer chose on a card (2026-12-11) to merge the
cells across such faces in the mesher.

## Prior art

- **Fluent** converts skewed tetrahedra to polyhedra: for each tetrahedron
  above a skewness threshold it picks an edge that best matches its
  agglomeration criteria and merges all the cells around that edge into one
  polyhedron (Ansys Fluent User's Guide, "Converting the Mesh to a
  Polyhedral Mesh", section on converting skewed cells). The criteria are
  not published.
- **Sorgente, Vicini, Berrone, Biasotti, Manzini, Spagnuolo**, "Mesh
  optimization for the virtual element method: How small can an
  agglomerated mesh become?", J. Comput. Phys. 521 (2025) 113552,
  arXiv:2404.11484. Polytopes are merged by a quality score; vertices never
  move; a merge whose cell is not a manifold is skipped. Written for VEM,
  not finite volumes.
- The geometry-processing names of the screen (Crane, Lévy, Kobbelt) have
  no cell agglomeration for finite-volume quality; their remeshing work
  moves points, which the dual mesh cannot do without breaking the layer
  structure.

## Method

After the last split pass of the median-dual (and hex-core) build, on the
mesh as exported (the faces between two cells merged into one polygon, as
the hand-off does):

1. Scan every interior face once; queue the faces above the angle, worst
   first.
2. For the face's two cells, the merged shell is their faces without the
   shared ones. It must be a sphere: every edge twice in opposite
   directions and V - E + F = 2 (two cells that share two separate faces
   would give a torus, which the solver rules do not see).
3. The merged cell replaces the first cell in the face table; the cell and
   all its neighbours are checked against the solver rules as exported.
   Kept when they pass, no face points back, the sum of the degrees above
   the angle over the faces around drops and the worst face there is no
   worse than before.
4. When one cell makes the try fail (a neighbour whose two faces to the
   merged cell make a bent polygon that tangles, the cell across a face the
   merged centre does not see, or the cell across the worst face), it joins
   the group and the merge is tried again, up to four cells: Fluent's
   "all cells around an edge" in effect.
5. Faces of a kept merge still above the angle go back into the queue.

Two wall layer cells are not merged with each other (the layers stay
whole), a layer cell with a face on an inlet or outlet is never merged (a
layer must reach both ports), and the count of faces between layer and
core cells that the final check expects follows the merges.

## Benchmark against no merge

Elbow fixture (public, 5,319 cells): at 50 degrees 10 merges, interior faces
above 50 degrees 45 to 40, worst 83.3 to 76.8 degrees; at 60 degrees 7
merges, 14 to 11; every merged cell covers its own space once (the overlap
operator of MOT-14 hands the mesh over to itself exactly).

Maintainer's confidential case (241,947 cells without merge, 80 degrees):

| | merges | faces above 80° | worst | refused | merge time |
|---|---:|---:|---:|---:|---:|
| no merge | – | 1,473 | 89.79° | – | – |
| pairs only | 616 | 731 | 88.82° | 960 | 27 s |
| with joining cells (up to 4) | 673 | 655 | 88.66° | 890 | 20 s |

All variants pass the solver rules. Of the 655 faces left, 402 sit at the
two stem guide pockets (380 between two core cells), about 1,000 before.
Refusals: the merged cell's centre does not see one of its faces (526), no
improvement around it (259), the merged cell tangles where two faces to one
neighbour become one bent polygon (180), the size limit or a layer cell at
a port (159), the two faces to one neighbour are not one polygon (139).

FoehnCraft (laminar, default settings) on the merged mesh diverges at
iteration 71 (73 with velocity relaxation 0.49), without merge at 60, in
both cases at a stem pocket.

## Limits

- Merging removes poor faces; in a pocket full of squeezed cells many stay,
  mostly because the merged cell is not star-shaped from its centre.
- Off by default until a flow run shows the benefit.
- The Voronoi core has no merge (refused).
