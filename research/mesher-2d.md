# The 2D mesher: methods, papers and what they guarantee

PL-01 to PL-42 of [the requirements](../docs/requirements.md) (section 4h),
2026-12-28. This note records where each method of the 2D mesher comes from,
what its paper proves and what it does not, and the rule of the clean room for
each source (LIC-12 to LIC-15): KoflCraft is built from the papers, never from
their software, and no copyleft source is read.

## The question

The maintainer asked for the latest publications "which guarantee our goals",
the computer graphics groups first (OBJ-19). The goals are: any planar domain
with holes is meshed; quads sit on blocks; no cell is folded; the wall has
layers; a body can move and the mesh follows.

## What the papers guarantee

| Source | What it gives | What is proved | What is not |
|---|---|---|---|
| Cheny, Corman, Ledoux, Ray, Sokolov, "Planar quad meshing with guarantees", preprint, SSRN 6773959 (May 2026), read in full | Blocks from the medial axis: boundary sampling, Voronoi medial axis, four quad templates chosen by the medial angle (switch at 135°), a T-mesh, integer lengths, smoothing | Proposition 1: for one material with holes a conforming quad connectivity always exists; the integer lengths keep every hole and every boundary feature apart | That no cell is folded or concave is a conjecture under refinement. Lines fixed inside the domain lose the proof. No wall layers. More blocks than a field method (99 against 55 in its own comparison) |
| Campen, Bommes, Kobbelt, "Quantized global parametrization", SIGGRAPH Asia 2015 | Integer lengths on a T-mesh whose opposite sides sum equal | A valid quantisation exists when the T-mesh has no fatal cycle | The geometry of the cells |
| Lyon, Campen, Kobbelt, "Quad layouts via constrained T-mesh quantization", Eurographics 2021 (abstract only) | Layouts from a T-mesh with a bound on the angle deviation | Always a valid layout | Read in abstract only; details not used |
| Garanzha, Kaporin, Kudryavtseva, Protais, Ray, Sokolov, "Foldover-free maps in 50 lines of code", SIGGRAPH 2021 (arXiv 2102.03069) | Untangling and smoothing by a penalised energy | The minimiser has no folded element when one exists | That one exists for a given connectivity. Already in `block-smoother` (BS-10) |
| Couplet, Chemin, Remacle, "Size-controlled quadrilateral meshing using integrable odeco fields", CAD 190 (2026) 103974 | Sizes prescribed on curves through the field | None for existence: an integrable field does not exist in general | Speed: 9 s to 23 min for the field, 12 min on a three-part wing. Idea source for size control only |
| Corman, Crane, "Rectangular surface parameterization", SIGGRAPH 2025 | Anisotropic orthogonal quads | Locally injective in the smooth setting | No discrete guarantee; a nonconvex solve |
| Couplet, Bommes, odeco fields on surfaces, arXiv 2604.03889 | Size control on surfaces | | The paper calls it not fully robust |
| Narayanan, Persson, arXiv 2609.32146 | Blocks by a learned agent | A lower bound on the irregular nodes of any quad mesh of a domain, from the discrete Gauss-Bonnet sum | The agent itself is not guaranteed to finish. The bound is used for PL-20 |
| Bishop, "Quadrilateral meshes for PSLGs", DCG 2016 | Quads for any planar straight line graph | New angles between 60° and 120° | O(n²) cells: a proof of existence, not a mesher |
| Roche, Ledoux et al., block layers at walls, IMR 2023 | Rings of layer blocks by an advancing front | | Checks of its own |
| Kowalski, Ledoux, Frey 2012; Fogg, Armstrong, Robinson 2015; Viertel, Osting 2019 | Boundary-aligned cross field, already built for one wall loop (BS-25, [automatic-rough-blocking.md](automatic-rough-blocking.md)) | | Holes are not built yet |

## What follows for KoflCraft

1. **No paper guarantees an unfolded block mesh.** The strongest result proves
   the connectivity. KoflCraft therefore grids every blocking once, checks every
   cell, refines the sampling and tries again, and falls back to free quads in
   the regions that still fail (PL-17, PL-21). The report says where.
2. **No paper gives wall layers with the blocks.** Each wall and each inner
   body gets its own ring of layer blocks first, and the centre-line method
   blocks what is left (PL-18).
3. **Two methods compete (ALG-16).** Centre-line blocks are the base because
   they always exist; the cross field gives fewer blocks where it works. Both
   are gridded and the better one is proposed (PL-19, PL-20).
4. **Triangles with quad layers come first** (step 1), because they are robust
   on any outline and are the backup of everything after: constrained Delaunay
   triangulation with exact orientation signs (`mesh_algorithms::planar`,
   `mesh-query` predicates), Delaunay refinement to a size field (Chew 1993,
   Ruppert 1995, Shewchuk 2002 for the bounds on the angles), layers grown
   along the wall normals.
5. **Moving bodies**: the foldover-free energy that smooths the block grids
   also moves a mesh with its cells kept (PL-28); when the quality falls below
   the limit the design is remeshed (PL-29).

## Benchmark rule

Each choice between a candidate and the classical method is measured on the
test outlines of the requirements and recorded here with its outcome: kept,
partly kept or rejected (ALG-16). The first table comes with step 1.
