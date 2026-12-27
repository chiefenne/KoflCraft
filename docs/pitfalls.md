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

## One ray does not say what is inside

The nesting of closed shells was decided by the crossings of one skewed ray.
A ray that runs into an edge meets both triangles there or, rounded, none, so
the count is wrong by one: of 200 sound cavities in line with an edge of the
body 116 were called inward, and `kofl mesh` turned or refused them. Ask the
winding number (`mesh_query::Surface::inside`), which no edge fools and which
holes only blur.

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

## A node can slide off its wall without any limit noticing

A node of a sliding wall moves in the plane of the wall, so the boundary deviation stays zero, and the cells around it can keep positive volumes. In the engine cycle of KE2b the valve's weights reached the liner (a sliding wall it does not touch): liner nodes next to the head slid with the closing valve along the liner and out past the head. Every limit of the certificate held; the hand-over at the next event did not close (columns 1e-2), because the folded liner faces made the overlaps of the cells there negative, and a negative overlap was then left out as rounding (format 0.2; see the next section). Two rules came of it (KE2b): a sliding wall stays for a body that does not reach it (weight 0; a valve does not slide the liner, a piston not the stem), and a moved mesh where a fan triangle of a sliding face turns over breaks the limits. Also: a liner is a wall at rest (`sliding_patches`), not a sliding patch of the piston (`bodies[].sliding_patches` moves with the body: the solver would give the liner the piston's velocity).

## A moved mesh tangles from the first step, and its negative overlaps are real

The mesher refuses tangled cells (CORE-09), but the motion does not keep them out: nodes that move by their weights tangle a few cells near steep wall faces from the first 2° step on (KE2b flat valve on a Mac: 1 cell after 2°, 13 after 32°, the self-overlap of the worst 1e-4 of the cell). A guard against them would end every epoch at once. Such a cell counts a sliver of space negatively and a neighbour counts it twice, so the cells still fill the domain once, and the overlap with a new cell that meets only the sliver is negative. The overlap operator used to drop every pair below 1e-15 of a cell, the negative ones included, as rounding: on the Mac this opened a hand-over by 8.3e-7 (one pair), while the same meshes closed on Linux only because they came out a little different. Keep a negative pair that is larger than rounding (format 0.3); then that hand-over closes to 1.1e-14. The centroid of a pair is no longer bounded either: a pair with a negative piece can have its centroid outside both cells, and clamping it into their boxes (the guard against rounded slivers) opened the moments of a seat chamber hand-over (lift 2.6 to 2.2 mm) by 2e-9; only a pair of positive pieces is clamped now (`a_pair_with_pieces_of_both_signs_keeps_its_moment`). Test the hand-over of a tangled cell (`a_tangled_cell_hands_over_with_negative_pairs`), and read a failure that appears on one machine only as a sign of a borderline case, not of noise.

## The allocator of macOS can abort under small allocations from many threads

The exact determinants of the orientation predicates once built their expansions in heap vectors: several hundred allocations for one 3 × 3 determinant. The overlap of two meshes evaluates tens of millions of exact determinants for one hand-over (29 million for the flat valve), on every thread. On a 16-thread Intel Mac (macOS 15) `kofl motion build` was stopped by SIGABRT inside `free`, in two overlap threads at the same moment, with nothing on stderr (macOS writes its malloc message only to a terminal; the crash report in `~/Library/Logs/DiagnosticReports` names the frames). The same meshes ran through on Linux. KoflCraft has no `unsafe` code, so this was not a corrupted heap of ours; the load on the allocator was the trigger. The orientation predicates now hold their expansions on the stack (`predicates::Fixed`), with the same steps in the same order, so the components are the same bit for bit (`the_stack_determinants_are_the_heap_ones_bit_for_bit`) and the exact path is four times faster. Keep hot exact arithmetic free of heap allocations, and when a run dies by a signal with an empty log on a Mac, read the crash report first (the check scripts copy it beside their logs).

## The facets of a surface of revolution are Delaunay ties

Every planar facet of a CAD surface of revolution lies between two rings of the same count: a rectangle on a cylinder, an isosceles trapezoid on a cone or a flat annulus. Its four corners lie on one circle, so both diagonals are Delaunay edges, and the tetrahedralization picks one by the rounding of the coordinates, whatever the STL picked. Exact predicates make that pick consistent, not equal to the wall's. Three things went wrong on the engine chamber (research/flat-wall-recovery.md). First, a recovery that only splits made new ties with every split: halving a rectangle gives rectangles, and the valve stem was split down to 10⁻⁸ m. Second, a tetrahedron with both diagonals of one wall facet had no volume, and the flood put it inside. Third, a tetrahedron between matching rings of two parallel cones (valve and seat) also had no volume. When a wall made of facets fails in the recovery, look for ties before you look at the sizes. A flip that resolves a tie leaves the wall exact; a flip of every non-Delaunay pair changed the furnace mesh enough that its wall layers collided. A recovery that splits a missing edge must not split what the split leaves: the halves and the lines to the opposite corners are not Delaunay in the plane either, and on a box with two plates across it the splits fed each other up to the budget (2026-12-23). Flip those in the plane instead; they are the recovery's own triangles, so the wall's triangles stay.

## A closed curve or surface has its seam at both ends of its parameters

A full circle, a swept circle (a B-spline tube) or a revolved profile starts and ends at the same place: parameter values at both ends of its domain name one seam. Three things went wrong there on the B3 engine head (STEP from OpenCASCADE). First, the closest point of a full circle: the nearest sample was the start, the foot lay just before the end, Newton stepped below the start and was clamped there, and every point within one sample of the seam on that side projected onto the seam (a liner node 2.8 mm off). Second, the same for a NURBS surface closed in one direction, when the start (the nearest sample of a trimmed face) lay on the other side of the seam. Third, the loops of a trimmed face put each loop point on the surface and keep the previous angle where the surface does not move with the angle (a pole); the test stepped the angle forward only, past the end of a closed B-spline's domain, where evaluation clamps back onto the point itself, so a seam point counted as a pole and the loop's second seam kept the previous sample's angle: a sliver one sample wide (3.75°) fell off the face, 0.8 mm off on an engine port. Newton now goes on through the seam of a closed curve or surface, and a pole is a point that moves neither way (`closest_point_crosses_the_seam_of_a_closed_curve`, `…_of_a_closed_surface`, `a_swept_b_spline_tube_holds_both_sides_of_its_seam`). When a node is off a CAD surface by about one sample spacing next to a seam, suspect the seam first.
