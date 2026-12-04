# MOT-19: node weights that carry the motion of a body into any mesh

Design note of ALG-16 for stage KE2 of the engine plan (moving meshes for FoehnCraft, requirements section 16a). Question: in a motion bundle every node moves by `x = x0 + Σ_b w_b (s_b(θ) − s_b(rest)) a_b` (format page, section 4). For a mesh that `kofl mesh` built from any geometry, which weights w_b in 0..1 make a body's motion fade into the mesh so that the mesh stays usable for the longest travel, and how fast are they? KE0 had only the analytic weights of a cylinder. The outcome is built in [`mesh_algorithms::node_weights`](../crates/mesh-algorithms/src/node_weights.rs) (the five methods), [`mesh_algorithms::fields::multigrid`](../crates/mesh-algorithms/src/fields/multigrid.rs) (the solver) and [`mesh_engine::motion`](../crates/mesh-engine/src/motion/weights.rs) (the boundary rule and the quality guard).

## The boundary rule

The weight of body b is held on the walls and free inside. Per boundary node: on a patch of b it is 1; on a patch of another body or a fixed patch 0; on a sliding patch it is free when the axis of b lies in the wall (|a_b·n| ≤ 10⁻⁶ on every face of the node) and held 0 otherwise; on a patch that slides with a body c (a valve stem) free when the axis lies in the wall, else held at c = b. Two different held values at one node are a configuration error. A boundary face centre is held when all its nodes are. The rule is the same for every geometry and needs no names beyond the four patch lists of the format.

## Candidates

**Graphics first (OBJ-19).**

- *Harmonic and k-harmonic fields.* Botsch & Kobbelt (2004) and the survey of Botsch & Sorkine (2008) deform a region between a fixed part and a handle by the solution of Δᵏ d = 0: k = 1 (harmonic) is continuous at the boundary but has a kink there, k = 2 (biharmonic) leaves the boundary flat, k = 3 smoother still. Harmonic coordinates (Joshi, Meyer, DeRose, Green & Sanocki 2007) and bounded biharmonic weights (Jacobson, Baran, Popović & Sorkine 2011) are the same fields as weights in 0..1 per handle. That is exactly the shape of the task.
- *A Laplacian for polyhedral cells.* Bunge, Herholz, Kazhdan & Botsch (2020) build the Laplacian of a polygon mesh from a virtual vertex per face, placed to minimise the sum of squared triangle areas, and refine every polygon into triangles. Used here in 3D: a virtual vertex per face and per cell (the node average), the cell refined into tetrahedra, P1 finite elements on them, the virtual unknowns kept in the solve.
- *Grid-free Laplace.* Sawhney & Crane (2020) evaluate a harmonic function at any point by walk on spheres, without a volume mesh; Miller, Sawhney, Crane & Gkioulekas (2023) cache boundary values to cut the noise. The weight then depends only on the position, not on the mesh, so the meshes of all epochs would get one weight field. Not built: noise in the weights is noise in the node motion, and at 167,000 nodes with the accuracy the guard needs (a weight error of 10⁻³ is 8 μm at the valve, about the first layer height) the walks cost more than the sparse solve.
- *Maps without fold-over.* Garanzha, Kaporin, Kudryavtseva, Protais, Ray & Sokolov (2021, the group that grew out of Lévy's at Inria Nancy) untangle and optimise a mesh map so that no cell inverts. Not a weight: the node positions are no longer linear in the travel, which format 0.2 requires (positions at each angle would have to be stored). Kept for a later format.
- *Others named in the plan.* As-rigid-as-possible (Sorkine & Alexa 2007) and Kelvinlets (de Goes & James 2017) are not linear in the travel either; locally injective maps (Schüller, Kavan, Panozzo & Sorkine-Hornung 2013) need an optimisation per state. Not built for the same reason.

**Classical (mesh motion in flow solvers).**

- *Laplace with variable diffusivity.* Jasak & Tuković (2006): the motion solves ∇·(γ∇u) = 0 with γ = 1/dⁿ (d the distance from the moving wall), so the cells near the wall move almost rigidly. Built as *graded* with n = 1 and 2 (d the distance to the nearest held node).
- *Radial basis functions.* de Boer, van der Schoot & Bijl (2007); Rendall & Allen (2008) with greedy selection of centres. Built with Wendland's C2 function, 2,000 centres picked farthest-point from the held nodes, a dense Cholesky solve and a correction near the walls so the held values are met exactly.
- *Inverse distance weighting.* Witteveen & Bijl (2009); Luke, Collins & Blades (2012) with the two-term weight (L/r)³ + (αL/r)⁵ and area weights. Built with the held wall nodes as sources (their share of the wall area). With the face centres as sources the weight jumped by 0.04 within the first layer, which a node 0.2 mm above the wall turns into a flipped face at once.

## The solver

The Laplace systems of a polyhedral mesh with wall layers are badly conditioned: Jacobi-preconditioned CG did not reach 10⁻¹⁰ in 2,000 iterations on the chamber. Built: smoothed aggregation algebraic multigrid (Vaněk, Mandel & Brezina 1996) as the preconditioner of CG, symmetric V-cycle. The harmonic weights of the chamber (289,000 unknowns with the virtual vertices) take 227 to 276 iterations, the graded 56 to 244. The hierarchy is still too dense on its coarse levels (one V-cycle costs about nine matrix products); that is the first thing to improve. The biharmonic system (the operator L M⁻¹ L, started from the harmonic weights) does not converge even on the 3,171 cells of the cylinder (residual 1.3·10⁻⁶ after 5,000 iterations, 2 minutes); a mixed form with two Laplace solves would be the next attempt.

## The quality guard

The bundle certificate holds every mesh against limits (format page, section 7): volume ratio 0.2, non-orthogonality 75°, aspect ratio 200. The polyhedral meshes of `kofl mesh` already break the second at rest: the chamber has 208 of 96,337 interior faces above 75° and one at 88.3°; the cylinder 5 of 13,760 and one at 87.3°. Decided with the maintainer (2026-12-04): a general mesh is held against its stored state. Where the stored mesh is beyond a limit, the limit rises to the stored value plus 2° (never above 89.9°), the aspect ratio to 1.25 times the stored one. A mesh that FoehnCraft runs at rest may not get clearly worse while it moves.

Where those faces are: almost all of them sit on top of the wall layers at convex edges, the valve rim and the port edge. A thin layer cell meets a large core cell that wraps around the corner, and the line between their centres runs almost along the face. Picture: `ke2-02-valve-rim-faces.png` of the thread.

## Benchmark

`cargo run --release -p mesh-engine --example weights_benchmark -- CHAMBER CYLINDER`, Linux x86_64 (Xeon 2.3 GHz, 4 threads), release build, 2026-12-04. Meshes: [test-fixtures/engine-chamber](../test-fixtures/engine-chamber/README.md) built by `kofl mesh` with `settings.json` (the chamber 20,730 cells and 167,088 nodes, the cylinder 3,171 cells; three wall layers). One body moves in steps (0.25 mm for the valve, 1 mm for the piston) until the guard above breaks; the other bodies stay. *Life*: the travel before that, in each direction (*room*: the end of the travel was reached). *Smallest cell*: volume against the stored mesh at the probe travel; *wall cells*: the range of that ratio over the cells at the held walls (1 to 1: the wall layers keep their shape).

| Case | Method | Time (s) | Life back / ahead (mm) | Broken by | Smallest cell at probe | Wall cells at probe |
|---|---|---|---|---|---|---|
| valve, lift 8 mm, probe 4 mm closed | harmonic | 37.7 | 1.25 / 1.5 | angle / angle | inverted | inverted to 1.92 |
| | graded 1/d | 43.3 | 1.0 / 2.0 | angle / angle | 0.26 | 0.85 to 1.06 |
| | graded 1/d² | 40.8 | 1.25 / 3.5 | angle / angle | 0.06 | 0.98 to 1.00 |
| | RBF | 3.9 | 1.75 / 7.75 | angle / angle | 0.35 | 0.60 to 1.19 |
| | IDW | 1.0 | 0.75 / 1.0 | angle / angle | 0.28 | 1.00 to 1.00 |
| piston at 40 mm, probe 14 mm up | harmonic | 33.4 | 13 / 4 | angle / angle | inverted | inverted to 1.33 |
| | graded 1/d | 25.5 | room 60 / 6 | – / angle | 0.19 | 0.92 to 1.01 |
| | graded 1/d² | 27.2 | room 60 / 10 | – / volume | inverted | 1.00 to 1.00 |
| | RBF | 3.7 | room 60 / 14 | – / volume | 0.23 | 0.26 to 1.01 |
| | IDW | 1.0 | 15 / 4 | angle / angle | 0.30 | 1.00 to 1.00 |
| cylinder alone, piston at 40 mm, probe 20 mm up | harmonic | 2.0 | room 60 / 25 | – / angle | 0.48 | 0.49 to 0.50 |
| | graded 1/d | 2.2 | 30 / 16 | aspect / volume | 0.05 | 0.96 to 0.99 |
| | graded 1/d² | 2.6 | 15 / 11 | aspect / volume | inverted | 1.00 to 1.00 |
| | RBF | 0.19 | room 60 / 26 | – / volume | 0.41 | 0.52 to 0.77 |
| | IDW | 0.03 | 18 / 19 | aspect / volume | 0.16 | 1.00 to 1.00 |

With the 45 degree seat (measured before the rounds at the stem corners were added to the fixture; 19,322 cells, lift 8 mm, probe 4 mm closed): harmonic 29.4 s, life 1.0 / 1.75 mm, wall cells 0.06 to 2.05; graded 1/d² 61.3 s, 0.5 / 7.5 mm, 0.99 to 1.00; RBF 3.5 s, 0.75 / 3.75 mm, 0.45 to 1.22; IDW 1.2 s, 0.5 / 1.5 mm, 1.00 to 1.00. All end at the non-orthogonality of faces that have up to 85.2° in the stored mesh. The table above is the flat valve (`make_chamber.py --flat`, default size).

Biharmonic: no result (does not converge, see the solver). The valve lives 0.75 to 7.75 mm, the piston 4 to 60 mm: at the valve every method ends at the rim faces of the stored mesh, in 1 to 4 steps.

## What the numbers say

- No method keeps the wall layers and lives long. Methods that move the layers rigidly with their wall (graded 1/d², IDW) put the whole squeeze into the first core cells, which then break; methods that spread the squeeze evenly (harmonic, RBF) live longer on a plain cylinder but squeeze or stretch the layers (the first layer height at the piston then changes with the travel).
- On a plain cylinder harmonic and RBF do best (the exact answer there is the linear weight, which the harmonic field is). With an offset valve the harmonic weight drops sharply at the valve and inverts the layers: its kink at the boundary (k = 1) is what Botsch & Kobbelt describe.
- RBF has the longest life in all three cases and costs 0.2 to 4 s. IDW is the cheapest and keeps the layers exactly, at the shortest life.
- The life at the valve is set by the stored mesh more than by the method. Longer epochs at a valve need a mesh whose layer cells at convex edges do not wrap the corner (a mesher change), not another weight.

## Decision

RBF is the default (decided with the maintainer, 2026-12-04): the longest life in all three cases at 0.2 to 4 s. The stretch or squeeze of the wall layers it causes shows in the certificate. The other four stay selectable in the configuration (`weights.method`); the benchmark is the evidence.

## Limits

- One mesh, coarse on purpose (three layers). The trends were the same on a 3 mm mesh of the chamber (34,017 cells; IDW valve life 0.5 / 1.0 mm, stored maximum 85.4°), but the table above is one geometry.
- The weights are computed per epoch mesh; nothing makes the weights of two epochs agree. The transfer does not need it (it maps cells, not nodes).
- The Laplace solves take 25 to 45 s on 167,000 nodes; a planner that tries many epochs needs the faster ones or a better coarse hierarchy.
- The seat is a plain 45 degree cone: no seat insert, no pocket in the liner, one valve.
- Two meshes of `kofl mesh` do not yet hand over. On the seat chamber `kofl mesh` leaves about 80 cells per mesh whose face fans cross each other (at the valve rim, the seat edge and the stem); its validation does not see them. The overlap of a cell with itself shows it (`cargo run --release -p mesh-engine --example overlap_self -- MESH`: the self-overlap of such a cell differs from its volume). Between two such meshes the overlap gets negative pairs (up to 6·10⁻³ of a cell), which format 0.2 forbids, and leaving them out leaves rows open by 2·10⁻³ to 6·10⁻³, so `motion.build` refuses the event. At 90 degree reentrant corners (stem into valve top, stem into port roof) the tangled cells even crossed the wall; the fixture now has rounds there and 32 stem facets, which stops that but not the inner tangles. The fix belongs to the mesher; the epoch planner (KE2b) waits for it. Bundles of one mesh, and of meshes that are free of such cells (the generated cases, the tests), are not affected.

## References

- Botsch & Kobbelt (2004), *An intuitive framework for real-time freeform modeling*, ACM Transactions on Graphics 23(3) (SIGGRAPH 2004).
- Botsch & Sorkine (2008), *On linear variational surface deformation methods*, IEEE Transactions on Visualization and Computer Graphics 14(1).
- Bunge, Herholz, Kazhdan & Botsch (2020), *Polygon Laplacian made simple*, Computer Graphics Forum 39(2), doi:10.1111/cgf.13931.
- de Boer, van der Schoot & Bijl (2007), *Mesh deformation based on radial basis function interpolation*, Computers & Structures 85 (pages not checked).
- de Goes & James (2017), *Regularized Kelvinlets*, ACM Transactions on Graphics 36(4) (not checked online).
- Garanzha, Kaporin, Kudryavtseva, Protais, Ray & Sokolov (2021), *Foldover-free maps in 50 lines of code*, ACM Transactions on Graphics 40(4), arXiv:2102.03069.
- Jacobson, Baran, Popović & Sorkine (2011), *Bounded biharmonic weights for real-time deformation*, ACM Transactions on Graphics 30(4) (not checked online).
- Jasak & Tuković (2006), *Automatic mesh motion for the unstructured finite volume method*, Transactions of FAMENA 30(2).
- Joshi, Meyer, DeRose, Green & Sanocki (2007), *Harmonic coordinates for character articulation*, ACM Transactions on Graphics 26(3).
- Luke, Collins & Blades (2012), *A fast mesh deformation method using explicit interpolation*, Journal of Computational Physics 231(2).
- Miller, Sawhney, Crane & Gkioulekas (2023), *Boundary value caching for walk on spheres*, ACM Transactions on Graphics 42(4).
- Rendall & Allen (2008), *Unified fluid–structure interpolation and mesh motion using radial basis functions*, International Journal for Numerical Methods in Engineering 74 (not checked online).
- Sawhney & Crane (2020), *Monte Carlo geometry processing: a grid-free approach to PDE-based methods on volumetric domains*, ACM Transactions on Graphics 39(4).
- Schüller, Kavan, Panozzo & Sorkine-Hornung (2013), *Locally injective mappings*, Computer Graphics Forum 32(5) (not checked online).
- Sorkine & Alexa (2007), *As-rigid-as-possible surface modeling*, Symposium on Geometry Processing (not checked online).
- Vaněk, Mandel & Brezina (1996), *Algebraic multigrid by smoothed aggregation for second and fourth order elliptic problems*, Computing 56 (not checked online).
- Witteveen & Bijl (2009), *Explicit mesh deformation using inverse distance weighting interpolation*, AIAA paper 2009-3996 (not checked online).

Titles, authors and venues marked otherwise were checked online on 2026-12-04; Kelvinlets, bounded biharmonic weights and the entries marked "not checked" are from the engine plan and were not.
