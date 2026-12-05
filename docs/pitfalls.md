# Pitfalls: lessons and experiments not to repeat

This page keeps what earlier work found out the hard way (PROC-02), so that
nobody spends time finding it again. The rules that follow from it are in
[AGENTS.md](../AGENTS.md). Add a lesson in the pull request that learns it:
what was tried, what it measured, and what to do instead.

## Clipping against nonconvex domains

Clipping Voronoi cells against a nonconvex domain or a triangle soup does
not give valid CFD cells. The M1 clipper assumes a convex box or a convex
validated STL shell. For nonconvex shapes, use the partitioned path
([nonconvex-duct.md](nonconvex-duct.md)) or a boundary-conforming method
(section 13.3 of the requirements).

## Local cells are not a global mesh

A set of locally valid convex polyhedra is not a conforming mesh. Shared
faces and vertices must be reconciled, and conservation checked, after
construction (ALG-12). GPU papers that skip this report volume errors up to
0.2 % (Liu et al. 2022): not acceptable here.

## A fine cell size does not mean a fine wall

The polyhedral duct takes its wall from the volume scaffold, not from the
STL. The Gmsh scaffold of Manifold remeshed the 1-unit STL wall into
triangles of about 6 units (curvature sizing off), and every finer core or
layer cell sits on those flat triangles: 0.54 units off the STL, about seven
first-layer thicknesses. Gmsh's curvature sizing had no effect on the
discrete charts, and a chord size field made it worse (0.72: the
reparametrisation of long pipe charts stretches triangles to 12 units). Using
the STL triangles directly inverts tetrahedra at the wall offset (28-unit
slivers). Measure the wall against the source both ways
(`report.scaffold.wall_deviation`) and bound it with
`max_wall_deviation`; build the scaffold in Rust (`volume_scaffold.build`),
which remeshes the wall to a chord tolerance.

## Delaunay wall slivers survive refinement

A Delaunay tetrahedralization of a curved, finely remeshed wall has flat
tetrahedra whose four corners are all on the wall (two wall triangles and
the opposite diagonal). Their circumspheres bulge outward, so no interior
point removes them, and inserting points just inside the wall only adds
points. Remove them by edge removal around their diagonal (best
triangulation of the ring by dynamic programming); on Manifold that takes
the worst mean ratio from 0.002 to 0.05.

## Fitted volume differs from the STL

The polyhedral duct mode remeshes the wall along curved pipes and fillets.
On the Manifold fixture the fitted fluid volume is 0.183 % below the STL
volume. Report both values and the difference as a limitation; never call
the fitted mesh "volume conserving" with respect to the STL.

## Gmsh format versions

FoehnCraft reads only MSH 4.1, so KoflCraft writes 4.1 by default and 2.2
only on request (`gmsh-2.2`). A file that Gmsh itself opens is not proof
that FoehnCraft will. Test the hand-off with FoehnCraft's reader (FC-06).
In 4.1 every element belongs to an entity and each entity names one
physical group; a writer that gives one entity elements of two groups
gets an error, not a silently regrouped file.

## Counts a file declares

A reader that allocates from a count declared in the header can abort on a
broken file. FoehnCraft found this in four of its mesh readers. Compare the
declared count with the remaining file size before allocating.

## Whole files in memory

The writers once built each file in a `Vec<u8>` and the bundle wrote them
all at the end, so a 2.5 million cell sweep held its 3.4 GB of files next
to its meshes (peak 6.5 GB; about 12 GB of `foehncraft.vtu` alone at 10
million polyhedra). Hashing for the evidence wanted the bytes, which is why
they were kept. Stream instead: `MeshDirectory::stream_new` and
`Bundle::stream` hash while writing and return the digest. Inside a writer,
gather a line in a buffer and write it at once: a `write!` per number into
a `&mut dyn Write` costs more than the number. Keep per-cell data flat
(`HandoffMesh::cell_face_list`), not a `Vec` per cell.

## VTK reads collection blocks in link creation order

`vtkHDFReader` walks the blocks of a `PartitionedDataSetCollection` (and its
`Assembly`) by link creation order. An HDF5 group that does not track it
reads fine with h5py, but VTK stops with "creation order not tracked for
links in group" and then runs out of memory. `mesh_io::hdf5` therefore
tracks and indexes the creation order of every group (Link Info flags 3,
a creation order in each Link message). Check a new HDF5 layout with
`vtkHDFReader`, not only with h5py.

## Tetrahedral subdivision is not the polyhedral mesh

The Gmsh export subdivides polyhedra into tetrahedra (and the duct export
into pyramids and tetrahedra). A solver reading it sees a different cell
count and different face connectivity. To hand true polyhedra to a solver,
use VTU or OpenFOAM `polyMesh` (OPEN-12).

## Hash iteration order makes a mesh differ between runs

`std::collections::HashMap` and `HashSet` seed their hasher randomly per process. Code that iterates one (a Delaunay cavity, a set of faces to split) and lets the order decide tetrahedron indices or insertion order gives a different mesh on every run of the same input. The Manifold scaffold's smallest core sphericity moved between 0.03 and 0.17 that way. The scaffold modules use the fixed-hasher aliases `delaunay::HashMap` and `delaunay::HashSet`; use them, or a `BTreeMap`, wherever iteration order reaches the output.

## Exact signs do not place a clipped vertex

Clipping with exact side decisions is not enough when the new vertex on an edge is placed by the ratio of two rounded orientation determinants. Where the edge almost lies in the plane (two meshes whose side faces are the same plane up to the last bit, layer heights like 1/3), both determinants are rounding noise, the vertex lands anywhere on its edge, and the coordinates contradict the exact decisions: the overlap of two columns of prisms closed to 4e-3 instead of 1e-15, while lattices with exact zeros and meshes in general position both passed. `mesh_algorithms::overlap` therefore takes the exact determinant, rounded once (`predicates::orient3d_value`), wherever the rounded one is below 1e-3 of its term sizes. Test a clipping kernel on nearly coincident planes, not only on exactly coincident and general ones (`layered_columns_hand_over_as_in_closed_form`). The second trap of the same work: a threshold that drops small overlaps is itself the closure error (pairs up to 1e-12 of a cell dropped: closure 3e-13; 1e-15: closure 4e-15).

## A valid cell can still be tangled

Closed, of positive volume, every pyramid positive on some centre, no inverted face: a cell can pass all of these and still have two faces that pass through each other, so it covers a piece of space twice and another piece with the opposite sign. The solver's face is not the polygon the mesher built but the fan of triangles from the face's node average, and all pieces between two cells are one face: where two pieces of a median-dual face meet at a sharp angle (on top of wall layers at a convex wall edge), the fan of the merged face cuts the corner and comes out through a neighbouring face. The engine chamber had 79 such cells in 33,652, the elbow 11, the Manifold 57, and the overlap of two such meshes had negative pairs. Check the shell the solver uses, pair by pair (`mesh_algorithms::tangle`, `summary.tangled_cells`); the cheap rule "every fan triangle faces the centroid" is only a sieve (3,091 cells fail it on the chamber, 79 are tangled).

The second trap of the same work: exact side decisions call a face tangled that is flat only up to rounding. A flat face that is not convex has fan triangles that overlap in its plane; after a rotation its points are off the plane by one rounding step, and then two of those triangles cross by 1e-16. The check therefore takes a point within 256 rounding steps of the cell's largest coordinate as lying on the plane or line, and a contact is no crossing. Test a new geometric rule on turned and shifted copies of flat cases, not only on axis-aligned ones (`a_turned_cell_with_flat_faces_is_not_tangled_by_rounding`).

## Point arrays of a mesh file are in GlobalPointIds order

The points of a mesh file that `kofl mesh` writes are not in the order of the nodes inside the engine: a point value exported per node lands on the wrong point unless it is mapped through `PointData/GlobalPointIds`. A weights picture that looks like noise is this, not a bad solve.

## The facets of a surface of revolution are Delaunay ties

Every planar facet of a CAD surface of revolution lies between two rings of the same count: a rectangle on a cylinder, an isosceles trapezoid on a cone or a flat annulus. Its four corners lie on one circle, so both diagonals are Delaunay edges, and the tetrahedralization picks one by the rounding of the coordinates, whatever the STL picked. Exact predicates make that pick consistent, not equal to the wall's. Three things went wrong on the engine chamber (research/flat-wall-recovery.md). First, a recovery that only splits made new ties with every split: halving a rectangle gives rectangles, and the valve stem was split down to 10⁻⁸ m. Second, a tetrahedron with both diagonals of one wall facet had no volume, and the flood put it inside. Third, a tetrahedron between matching rings of two parallel cones (valve and seat) also had no volume. When a wall made of facets fails in the recovery, look for ties before you look at the sizes. A flip that resolves a tie leaves the wall exact; a flip of every non-Delaunay pair changed the furnace mesh enough that its wall layers collided.
