# MOT-21 to MOT-23: the epoch planner

Design note of ALG-16 for stage KE2b of the engine plan (moving meshes for FoehnCraft, requirements section 16a). Question: given one closed STL of a domain with moving bodies and their motion laws, at which angles of the cycle should KoflCraft store a mesh, so that every mesh keeps the limits of the certificate over its epoch, the cycle needs few events (each event smears the solution a little and costs a hand-over), and the meshes of two neighbouring epochs bound the same domain at their event? The outcome is built in [`mesh_engine::motion::plan`](../crates/mesh-engine/src/motion/plan.rs) (the planner) and [`mesh_engine::motion::stl`](../crates/mesh-engine/src/motion/stl.rs) (the STL of an epoch); the tool layer gives the planner `kofl mesh` as its mesher.

## The parts

1. **The STL of an epoch** (MOT-22). The planner never asks the engineer for a second geometry: it moves the one STL by the motion rule of the format, `x + Σ_b w_b (s_b(θ) − s_b(rest)) a_b`, with a weight per corner. The weights follow the four patch lists as the node weights do (MOT-19): 1 on a body's own patches, 0 on fixed ones, free on sliding walls whose facets contain the axis. A free corner gets the weight that runs linearly along the axis between the corners that stay and those that move with the body. For a prism wall (a liner, a stem) this keeps every facet in its plane, so the moved STL bounds exactly the polyhedron that the earlier mesh, moved to the same angle by its own (different) weights, bounds: the nodes of both lie on the same planes, and the rims are moved rigidly. That is what lets two meshes made by `kofl mesh` from two STLs hand over to round-off.
2. **The guard.** A mesh keeps the limits of the certificate raised to its own stored state (MOT-20, decided with the maintainer on 2026-12-04: stored non-orthogonality plus 2°, aspect ratio times 1.25, volume ratio 0.2).
3. **The march.** The mesh is moved in steps of `plan.step` degrees, each step one evaluation of the certificate numbers (cell volumes and centroids, the non-orthogonality of every interior face, aspect ratio, clearance); the epoch ends at the last angle that keeps the limits.
4. **The placement**: where in its epoch the mesh is stored. This is the open choice and the benchmark below.

## Candidates

**Classical (engine meshing).** Lucchini, Fiocco, Torelli & D'Errico (2014) generate the meshes of a full engine cycle sequentially with an automatic hexahedral mesher (snappyHexMesh) from STL surfaces: each grid is made at a target crank angle and used until a user-set maximum validity interval or a quality limit (non-orthogonality, skewness, aspect ratio) is reached; the next grid starts there, and the solution is mapped from grid to grid. This is `placement` = `start`: every mesh is stored at the start of its epoch and serves forward. Simple, one mesh per epoch, but a mesh lives only in one direction: a mesh made at the start of a phase where the gap closes has the short life of a closing gap.

**Graphics first (OBJ-19).** The graphics literature meets the same question as *when to remesh* a deforming simulation mesh, and *how far a map can be moved before an element flips*:

- Klingner, Feldman, Chentanez & O'Brien (2006), *Fluid animation with dynamic meshes*, remesh every step and map the state; Wicke, Ritchie, Klingner, Burke, Shewchuk & O'Brien (2010), *Dynamic local remeshing for elastoplastic simulation*, remesh only where a quality measure falls below a bound, which is the guard above applied locally. A local remesh would keep most cells of an epoch as identity cells of the event; `kofl mesh` remeshes the whole domain, but a deterministic mesher already gives identical cells far from the moving body (1,600 to 6,600 of 34,000 per event below).
- Smith & Schaefer (2015), *Bijective parameterization with free boundaries*, bound the step of a map along a direction exactly so that no triangle flips: the signed area is a polynomial in the step, its smallest positive root is the bound. In 3D the volume of a tetrahedron whose corners move linearly in one parameter is a cubic in it. Here the nodes move linearly in the displacement of a body, so for one body the travel at which any tetrahedron of the solver's decomposition first inverts is the smallest positive root of a cubic per tetrahedron: an exact life against inversion, between the angles the march looks at. Not built for the plan: the guard that ends the epochs in every measured case is the non-orthogonality (a rational function of the travel, not a polynomial), not the inversion. Kept as the way to certify the angles between two rows of the certificate (a follow-up).
- Lévy (2022), Lagrangian meshes by partial optimal transport, and de Goes et al. (2015), power-diagram fluids, move the cells with the flow and never remesh; they need the cell positions per step, which format 0.2 does not carry (as in the weights note).

**The candidate: store a mesh both ways** (`placement` = `both_ways`). A mesh stored at θ_r serves an interval [θ_r − b, θ_r + f] where b and f are its lives backwards and forwards. The sequential method uses only f. If a mesh is stored ahead of where its epoch must start, at θ_s + a with a ≤ b − overlap, it serves from θ_s to θ_s + a + f. b is not known before the mesh exists; the planner guesses a from the measured back life of the last mesh, marches the new mesh back to θ_s − overlap, and when it does not reach, builds it again nearer (at most twice) and then at θ_s. This is the interval-covering greedy (pick, among the intervals that cover the current point, the one that reaches farthest), with the intervals discovered by meshing.

## Benchmark

To be filled with the measured runs (flat-valve chamber, valve lift 8 → 2 → 8 mm over 360°; piston and valve over 720°).

## Limits

- `kofl mesh` fails on the seat chamber at 13 of 23 valve lifts between 2 and 8 mm (the wall at the stem cannot be recovered; or one or two cells keep a face that points inwards). The planner steps around a failure by at most three steps, which does not cross ranges of failures as wide as 6.0 to 6.4 mm; the mesher is fixed in its own thread (decided with the maintainer on 2026-12-05). The benchmark therefore uses the flat valve.
- The weights of two epochs are not related; the transfer maps cells, not nodes, so this is not needed.
- A hand-over of two meshes of 34,000 polyhedra takes about 75 s on four threads: for a cycle with many events this dominates the build, not the plan.

## References

- Klingner, Feldman, Chentanez & O'Brien (2006), *Fluid animation with dynamic meshes*, ACM Transactions on Graphics 25(3) (SIGGRAPH 2006) (not checked online).
- Lucchini, Fiocco, Torelli & D'Errico (2014), *Automatic mesh generation for full-cycle CFD modeling of IC engines: application to the TCC test case*, SAE Technical Paper 2014-01-1131, doi:10.4271/2014-01-1131.
- Smith & Schaefer (2015), *Bijective parameterization with free boundaries*, ACM Transactions on Graphics 34(4), doi:10.1145/2766947.
- Wicke, Ritchie, Klingner, Burke, Shewchuk & O'Brien (2010), *Dynamic local remeshing for elastoplastic simulation*, ACM Transactions on Graphics 29(4) (SIGGRAPH 2010).
- de Goes, Wallez, Huang, Pavlov & Desbrun (2015), *Power particles: an incompressible fluid solver based on power diagrams*, ACM Transactions on Graphics 34(4) (not checked online).
- Lévy (2022), *Partial optimal transport for a constant-volume Lagrangian mesh with free boundaries*, Journal of Computational Physics 451 (not checked online).

Lucchini et al. (SAE abstract), Smith & Schaefer and Wicke et al. were checked online on 2026-12-05; the others are from the engine plan and the weights note.
