# General block-structured meshing: GridPro-class gap analysis and plan

**Status:** assessment and plan, 2026-12-05. No code. Requested by the
maintainer: "a thread where we focus on block-structured meshes once more.
It can have templates in it as our triangle/tet split but the general path
is block-structured. GridPro is the testimonial. ... Quality is key over
speed, still runs on CPU and GPU."

Builds on, and does not repeat:
[block-structured-concept.md](block-structured-concept.md) (MB1, BS-01..19),
[block-layout-optimisation.md](block-layout-optimisation.md) (MB1g),
[block-triangle-split.md](block-triangle-split.md) (MB1h),
[non-conformal-block-join.md](non-conformal-block-join.md) (BS-16),
[sweep-fill.md](sweep-fill.md), [field-region-proposal.md](field-region-proposal.md)
and the 3D blocking survey of 2026-11-27 (Claude Doc, project memory).

Clean room (LIC-03, LIC-09): GridPro is closed source. Only its public
pages, press material and published papers were read; nothing here copies
its code, file formats, user interface or wording.

## 1. What GridPro does (public material only)

GridPro (Program Development Company, origin: NASA Glenn SBIR 1989,
Eiseman) is the reference for *quality-first* multi-block hexahedral
meshing. From its public material:

| # | Capability | What is public |
|---|---|---|
| G1 | **Topology first, geometry second** | The user draws a coarse hexahedral *wireframe*; each wireframe cell is one block. Corners only need to be "in general position". Corners are *assigned* to surfaces: a block face whose four corners sit on one surface lies on it; a block edge whose two corners sit on two surfaces lies on their intersection. The topology does not depend on geometric detail, so one topology serves many design variants ("block mapping", shape optimisation with 500 to 2,000 variants and under 1 % failure, vendor figures). |
| G2 | **Floating blocks** ("dynamic boundary conforming") | Block corners, block edges, surface grids and surface intersections are *part of the solution*, not inputs: the solver relaxes all grid points, corners included, to the equilibrium of one variational scheme. Surfaces are fixed, periodic (the periodic surface "seeks its own position to optimise grid quality") or floating (only carry clustering). |
| G3 | **One multi-objective smoother** | Elliptic smoothing with source terms balances orthogonality, smoothness and clustering together, improves the worst cells without spoiling their neighbours, and clusters anisotropically (layers, wakes, shear layers). |
| G4 | **Coarse-to-fine schedule** | A schedule file runs the relaxation on a coarse density first, then finer ones, each stage resuming from the last (multigrid-like). |
| G5 | **Clustering from physics inputs** | First cell height in, layer count and growth derived from the neighbouring blocks, smooth hand-over to them; curvature clustering on walls. |
| G6 | **Local repair** | "Topology block smoother" moves badly placed blocks before meshing (claimed ~10x faster generation); local block smoothing (TFI or PDE) removes folds in chosen blocks. |
| G7 | **Topology tools** | Copy, 3D array, axisymmetric macro, holes/pipes/ducts, O-grid style wraps, nesting and "clamped nesting" (fine near a body, coarse outside, LES), compact enrichment that does not spread to the far field, shock-aligned splits. |
| G8 | **Templates and vertical apps** | Turbomachinery with staggered periodic blocks, volutes and nuclear rod bundles fully automatic (v9). General geometry stays user-blocked. |
| G9 | **Scripting** | Topology input language (components like subroutines), batch mode, Python API. |
| G10 | **Output** | Structured and unstructured formats, higher-order (P2..P4) with Jacobian checks. |

What GridPro does **not** claim: fully automatic blocking of arbitrary
geometry. That matches the 2026-11-27 survey: no vendor or paper offers it
reliably for general CFD geometry with layers.

The lesson for KoflCraft: GridPro's quality does not come from clever
templates. It comes from **G1 + G2 + G3**: a rough topology the engineer
can draw quickly, and one strong optimiser that places *everything* (block
corners, edges, face grids, volume grid) on the geometry at once.

## 2. What KoflCraft's block path has today (main at 20a1c20)

About 19,000 lines in `mesh-core::block`, `mesh-algorithms::block`,
`mesh-engine::block*`, `mesh-io::block*`, 16 `block.*` tools.

| Area | Built | Where |
|---|---|---|
| Topology model | `koflcraft.block-topology` JSON: vertices, hex blocks with counts, edges (line, arc, spline) with uniform/geometric/tanh laws, patches, surfaces, T-junctions, non-conformal interfaces | `mesh-core/src/block.rs` |
| Check | One count per chain of opposite edges, handedness, face sharing, patches; HNF count solve for T-junctions | `block/mod.rs`, `counts.rs` |
| Templates | channel, pipe O-grid, elbow, airfoil C-grid, multi-element airfoil (rings + cove), revolved, triangle, tetrahedron | `templates.rs`, `multi_element.rs`, `revolved.rs`, `tri_center.rs` |
| Edit tools | list, set_count, set_distribution, set_edge_curve, move/add/remove vertex, add/remove block, split_block, split_triangle, split_tet, optimize_layout | `mesh-engine/src/block_edit.rs` |
| Grid | TFI; elliptic TTM with Steger-Sorenson wall control and frozen TFI residual; symmetry sliding; line Gauss-Seidel; wall sliding on section contours, cylinders, tori | `grid.rs`, `smooth.rs` |
| Layout | Hooke-Jeeves optimiser of vertex positions, edge bends and end spacings, **extruded 2D only** | `layout.rs` |
| Special pieces | tri-center triangle (3 quads), prism (3 hexes), tet (4 hexes), automatic 2D and 3D trigger with a measured trial | `block_triangle.rs`, `block_tet.rs`, `block_insert.rs` |
| Non-matching | T-junctions; non-conformal faces joined into polyhedra by an exact overlay | `overlay.rs`, `mesh-io/src/block_join.rs` |
| Output | `kofl mesh TOPOLOGY.json`, VTKHDF/VTU/MSH, evidence, FoehnCraft read-back in acceptance | `mesh-engine/src/block.rs` |
| Neighbours | Sweep fill (`regions.fill`) and `--mesher auto` give hexahedra in ducts, but through **their own** model, not the block topology; field region proposal (heat distance, potential, skeleton) | `fields/`, `mesh-engine/src/fill.rs` |

Measured quality so far (FoehnCraft max non-orthogonality): pipe 23.3°,
elbow 23.6°, NACA 2412 C-grid 44.7°, multi-element 47-68° after layout
optimisation, wedge 61.9° → 26.2° with the tri-center split.

## 3. Gaps against GridPro-class blocking

Ordered by how much each one limits quality on general geometry.

| # | Gap | GridPro | KoflCraft today | Requirement |
|---|---|---|---|---|
| 1 | **Geometry association** | Corners, edges and faces assigned to any surface and intersection curve | Only analytic cylinders/tori and extruded section contours. No STL patch, STEP face or feature-curve association, so no general geometry | BS-07 (L, not built) |
| 2 | **Floating corners in 3D** | Corners and edges are unknowns of the smoother | Corners are fixed unless a person moves them; the layout optimiser works only on extruded 2D topologies, by derivative-free search | BS-09, MB1g |
| 3 | **Smoother strength** | One variational smoother for orthogonality, smoothness, clustering, worst cells | TTM with the TFI residual frozen: TFI interior skew stays (pipe 23.3° where an unfrozen run reached 19.3°); no fold-free guarantee; 2,500 sweeps / 35 s for 11,520 cells on the C-grid; serial | BS-09, BS-11 |
| 4 | **Coarse-to-fine** | Schedule of densities | One density, one run | new |
| 5 | **Counts from sizes** | Layer count and growth from first cell height and the neighbours | Counts set by hand or by template parameters; no size field to integer count per chain | BS-06, GRD-xx |
| 6 | **One topology model** | Everything is blocks | Sweep fill has its own model (R1 "unify" decided 2026-11-28, not built); templates are hard-coded generators, not macros of edit operations | R1, R3 |
| 7 | **Topology operations** | Copy, array, mirror, wrap (O-grid insert), collapse, nesting | split, tri/tet split, add/remove only. No O-grid insert around a face set, no collapsed (degenerate) blocks, no copy/mirror/array/rotate, no periodic | BS-04 |
| 8 | **Local refinement** | Nesting, clamped nesting, compact enrichment | Non-conformal overlay join exists (BS-16) but is only used for tet pieces | BS-16 |
| 9 | **Quality gate** | Orthogonality, skew, warpage, Jacobian; worst cells first | Scaled Jacobian (3D trigger), non-orthogonality via FoehnCraft; no per-block warpage/skew/growth gate in the evidence | BS-13 |
| 10 | **Topology proposal** | Vertical apps only | Region proposal finds sweeps/junctions but writes no block topology | BS-18 (P), R5 |
| 11 | **CPU threads and GPU** | Not public (vendor claims faster smoothing in v9) | Block smoothing is single-threaded; no GPU code anywhere (SW-07/08: Rust-authored kernels, CPU reference) | GPU-01..09 |
| 12 | **Interactive editing** | GUI with wireframe drawing | Tools only; editor decided (R2) but waits for the shared GUI project | R2 |

Gaps 1 to 3 are the core. Without them every new geometry needs a new
template; with them, templates become what they are in GridPro: quick ways
to draw a rough wireframe.

## 4. Literature to build the core from (OBJ-19 first)

| Need | Candidate | Group | Use |
|---|---|---|---|
| Fold-free, quality-maximising smoother over the whole multi-block grid, corners included | *Foldover-free maps in 50 lines of code* (Garanzha, Kaporin, Kudryavtseva, Protais, Ray, Sokolov, SIGGRAPH 2021, [arXiv 2102.03069](https://arxiv.org/abs/2102.03069)) | Lévy / Sokolov (INRIA) | Untangling + quasi-isometric energy, per-cell terms, Newton/L-BFGS. A variational form of Winslow; terms for wall orthogonality and target spacing added on top |
| Fast robust hex optimisation | *Fast and Robust Hexahedral Mesh Optimization via Augmented Lagrangian, L-BFGS, and Line Search* ([arXiv 2410.11656](https://arxiv.org/abs/2410.11656)) | outside key groups | Constraint handling (min scaled Jacobian as a hard bound), cheap iterations |
| Classical reference (ALG-16) | Thompson-Thames-Mastin, Steger-Sorenson, Winslow; Eiseman's multi-block work (NASA CP-3291, 1995) | classical | Benchmark baseline, already built |
| Integer counts from sizes and T-junctions | Quad layouts via constrained T-mesh quantization (Lyon, Campen, Kobbelt, EG 2021); integer-sheet pump (SGP 2024) | Kobbelt / Campen | Count solve per chain from a size field and first cell heights; already used for T-junctions |
| Surface association | Closest point on triangle meshes with a BVH, feature curves from dihedral angle and STEP edges; projection with tangential sliding as in our wall sliding | classical + own | Points live on their entity during optimisation (G2) |
| Topology proposal (later) | Motorcycle complex (Brückler, Gupta, Campen 2022), heat-method fields (Crane), HexIt (Narayanan, Persson, Nov 2026) | Kobbelt/Campen, Crane | Proposals the engineer confirms (R5) |
| GPU | Coloured Gauss-Seidel / Jacobi on structured blocks; per-cell energy and gradient as independent kernels; `rust-gpu` + `wgpu` (SW-08) | classical | Same energy on CPU threads first |

## 5. Staged plan

Every stage ends with a measured table on the benchmark set and a card.
Quality before speed: a stage is kept only if no benchmark gets worse in
max non-orthogonality (FoehnCraft), min scaled Jacobian or folds.

**Benchmark set (proposal).** 2D extruded: NACA 2412 C-grid, 3-element
airfoil, wedge triangle. 3D: pipe O-grid, elbow, analytic T-junction,
square-to-round, cylinder in a duct (O-grid + H). Metrics: max and mean
non-orthogonality (FoehnCraft), min scaled Jacobian, max skew, max growth,
max wall angle, folds, cells, wall time (CPU, threads).

| Stage | Content | Closes gaps | Size |
|---|---|---|---|
| **B0** | This note, benchmark set fixed, baseline table of today's TFI and TTM | 9 | this PR + 1 small PR |
| **B1** | **Variational smoother** on the whole multi-block grid (fold-free barrier + quasi-isometric + wall orthogonality + target spacing), corners and edge nodes free inside their entity; CPU threads; benchmark against TTM (ALG-16) | 2, 3, 4 | 2-3 PRs |
| **B2** | **Geometry association**: vertices/edges/faces tied to STL patches, feature curves and STEP faces; nodes slide on their entity during B1; rough wireframe in, fitted grid out | 1, 2 | 2-3 PRs |
| **B3** | **Counts from sizes**: size field and first cell height to one integer per chain (quantisation), growth checks | 5 | 1-2 PRs |
| **B4** | **One topology model**: O-grid insert around a face set, collapse, copy/mirror/array/rotate, periodic; templates rewritten as macros of these operations; sweep fill writes a block topology (R1) | 6, 7 | 3-4 PRs |
| **B5** | **Proposal + confirm**: region proposal writes a rough block topology (sweep, O-grid, junction pieces); the engineer confirms; remainder per the path chosen on card 1 | 10 | 2 PRs |
| **B6** | **GPU backend** of the B1 energy (`rust-gpu`, `wgpu`), CPU reference identical, adopted only at 2x end-to-end (GPU-05/09) | 11 | 2 PRs |
| **B7** | Local refinement by nesting through the non-conformal join; editor design note for the shared GUI | 8, 12 | later |

Why B1 first: every later stage (floating corners, geometry association,
sizes, proposals) hands a rough topology to the optimiser. If the
optimiser cannot turn a rough wireframe into a good grid, nothing above it
reaches GridPro quality. It is also the part that runs on the GPU.

## 6. Open choices (cards, 2026-12-05)

1. General path: full block-structured with a polyhedral fallback, or the
   block-dominant direction of 2026-11-27 (polyhedral remainder by design).
2. First build step: B1 smoother, B2 geometry association, or B3 counts.
3. Smoother benchmark: variational vs TTM side by side, or one of them.
4. CPU/GPU timing: CPU threads now and GPU after the smoother is chosen, or
   a GPU prototype at once.

Answers are recorded here.

- Card 1 (2026-12-05 15:56 UTC): **full blocks, polyhedral as fallback.** The goal is GridPro-class all-hex blocking; the polyhedral remainder is used only where blocking fails, and the report says so. This replaces the block-dominant direction of 2026-11-27 as the general path.
- Card 2 (2026-12-05 15:56 UTC): **B1 variational smoother first.**
- Card 3 (2026-12-05 15:56 UTC): **variational and elliptic side by side** on the benchmark set; the better one is kept (ALG-16).
- Card 4 (2026-12-05 15:56 UTC): **CPU threads now, GPU after B1**; the GPU kernel follows the chosen energy, adopted only at 2x end to end (GPU-05/09).

## 7. Goal set by the maintainer (2026-12-05 15:59 UTC)

"We can do at least a rough blocking with computer graphics algorithms,
also those whose main direction was not blocking (e.g. a 3D heat map).
Since we allow template elements such as the tet split into four
structured blocks, we get far more freedom to fill remaining voids before
stepping back to polyhedra. This should be our goal."

Recorded as the goal of the general path:

1. **Fields propose the large blocks.** Heat-method distance, flow
   potential and their skeleton (`regions.propose`): unbranched skeleton
   to a sweep, loop around an obstacle to an O-grid, distance level sets
   to wall shells. Leads: heat method (Crane, Weischedel, Wardetzky 2013),
   frame fields (Sokolov, Ray, Untereiner, Lévy 2016), field-guided
   hex-dominant meshing (Gao, Jakob, Tarini, Panozzo 2017).
2. **Template pieces fill the voids.** A void with no block is meshed by a
   coarse tet/prism mesh; each tet becomes 4 hexahedra and each prism 3
   (tri-center split, BS-20). Midpoint subdivision keeps the pieces
   conformal with each other, so the result stays all-hex.
3. **Polyhedra last.** Only where a piece cannot reach a scaled Jacobian
   of 0.4 after B1 smoothing; joined through the overlay (BS-16).
4. **The engineer confirms** the proposed blocking (R5).

Known limit: split tets are valid but skewed, so the B1 smoother is the
precondition for judging this path.

**Order (card 2026-12-05 16:01 UTC):** automatic rough blocking (fields + tet/prism void fill, items 1-4 above) is the stage right after B1, ahead of geometry association. New order: B0, B1 smoother, **B2 rough blocking**, B3 geometry association, B4 counts from sizes, B5 one topology model, B6 GPU, B7 nesting and editor. Proposal + confirm (old B5) is part of the new B2.

## 8. Flagship target (card 2026-12-05 16:37 UTC)

The maintainer showed an ideal block-structured in-cylinder mesh (engine
head seen from outside): each port one swept O-grid with continuous wall
clustering, an O-grid collar where every port meets the roof so the wall
layers turn the corner unbroken, 3- and 5-block points on the roof (spark
plug, between the valves), smooth near-orthogonal cells on doubly curved
walls. Decided: the **engine chamber fixture** (`test-fixtures/engine-chamber/`,
not confidential) joins the benchmark set as the **flagship of B2 and B3**;
those stages are judged by how close they get to that picture. Reference
image in the project files (`koflcraft-block-plan/ideal-in-cylinder-block-mesh.png`);
it is not copied into the repository.

The maintainer added that this mesh was made **by hand** in a commercial
pre-processor (Altair HyperMesh, manual mode). So it marks the quality
ceiling of expert manual blocking, not what any tool does automatically.
Realistic bar for B2: the automatic proposal gets the topology (port
sweeps, collars, roof singular points) right and the engineer only
adjusts it; the remaining distance to the picture is measured, not hidden.

## 9. Engine template with block mapping (card 2026-12-05 16:40 UTC)

The maintainer asked for a template blocking for engines (it may be made
by hand) with an interactive blocking tool, so that blockings can be
adapted or extended. This is block mapping as GridPro offers it (G1):

1. **Template** = a saved block topology whose vertices, edges and faces
   are tied to patch names (ports, valve faces, seats, liner, roof,
   piston), made once by hand on the engine chamber fixture.
2. **Mapping** puts it on a new engine STL by those patch names plus a few
   landmarks (bore axis, valve axes); the B1 smoother lets every corner
   float onto its entity.
3. **Adapt and extend** with the `block.*` edit tools (split, add, move,
   tri/tet pieces); the result can be saved as a new template.
4. **Interactive tool** = the block editor (R2) on top of the same tools,
   in the shared egui GUI project; the tool/JSON layer comes first.

Decided: map before automatic blocking. **Order now:** B0 baseline,
**B1** smoother, **B2** geometry attachment (STL patches, STEP faces),
**B3** engine template + block mapping, **B4** automatic rough blocking
(fields + tet/prism void fill + proposal/confirm), **B5** counts from
sizes, **B6** one topology model, then GPU, nesting and the editor.
This order replaces the one in section 7.

**Mapping parked (maintainer, 2026-12-08).** B3 ends with the hand-made
engine head template (`test-fixtures/engine-head/`, ports and stem
collars included), the smoother's warm start and its check; the mapping
onto another head waits until a second real head is at hand. Next is
B4.

**B4 started (maintainer, 2026-12-14).** Method, scope and gate were
decided on twelve cards: skeleton, sections, sweep; requirements BS-22 to
BS-36; note [automatic-rough-blocking.md](automatic-rough-blocking.md).
The block operations of B6 (O-grid insert, copy, rotate, periodic) are
built with B4 where a proposal needs them (BS-27).

## 10. Flagship fixture (card 2026-12-05 16:46 UTC)

The full reference picture is a 4-valve head: two siamese ports, each a
rounded-rectangle inlet that splits (Y-junction) into two branches; a
valve-guide boss (small O-grid collar) where each stem passes the port
wall; stacked seat collars where each branch meets the roof; a central
spark plug with an O-grid butterfly and 3/5-block points between the
valves. The motion fixture `test-fixtures/engine-chamber/` (one straight
port, flat head, deliberately faceted walls) cannot stand for it.

Decided: a **new scripted 4-valve pent-roof head fixture** (siamese
ports, stem bosses, seats, spark plug, smooth walls), made from round
numbers, belonging to no real engine (LIC-10), built as part of B2
(geometry attachment), and the flagship of B2 to B4 instead of the motion
fixture. The motion fixture stays as it is for the moving-mesh line.
Reference: `koflcraft-block-plan/ideal-engine-head-hypermesh-full.gif` in
the project files (not in the repository).

**Valve seats and valves (maintainer, 2026-12-05 16:48 UTC).** Look at the
complex seat-to-cylinder shape: in the picture each seat is a stack of
rings (seat cone, chamfers, the recess cut into the roof) and the recess
runs into the roof and, at the outer valves, into the liner edge.
Requirement: **valve and seat grids are rotationally symmetric about the
valve axis as far as their shapes allow.**
- Blocks around a valve and its seat are a revolved O-grid (`revolved`
  topology): every azimuthal station carries the same nodes in the
  meridian plane, so wall spacing and layers are equal all round, and a
  valve that moves along its axis keeps its grid (motion line).
- The asymmetry where the recess meets the pent roof, the other valves
  and the liner is taken by one transition ring of blocks outside the
  symmetric part; the smoother may not move the symmetric part's nodes
  off their meridian planes (a constraint, not a weight).
- Check: azimuthal deviation of every symmetric ring (spread of node
  radius and height over the stations), reported per valve.
- The 4-valve fixture models this: seat cone with chamfers, the valve
  recess in the roof, and recesses that cut into the liner edge.
