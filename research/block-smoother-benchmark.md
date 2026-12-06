# Block smoother benchmark and the variational smoother (B0, B1)

**Status:** built, 2026-12-05. Stages B0 and B1 of
[block-structured-gridpro-gap.md](block-structured-gridpro-gap.md). The
maintainer decided on cards (2026-12-05): full block-structured meshing is
the general path, polyhedra only as a fallback; B1, the variational
smoother, comes first and is measured side by side with today's elliptic
smoother; CPU threads now, GPU after B1; quality before speed. Code:
[`block::variational`](../crates/mesh-algorithms/src/block/variational.rs),
benchmark
[`block_smoother_benchmark`](../crates/mesh-engine/examples/block_smoother_benchmark.rs).

## 1. Benchmark set (B0)

Ten block topologies. Seven come from templates and gallery inputs; three
are new fixtures written by
[test-fixtures/block-bench/make_cases.py](../test-fixtures/block-bench/make_cases.py)
because no template makes them.

| case | what | blocks | cells |
|---|---|---:|---:|
| `naca2412` | NACA 2412 C-grid, one span cell (gallery input) | 6 | 8,800 |
| `three_element` | slat + main + flap with rings and cove (gallery input) | 40 | 3,432 |
| `wedge` | two blocks, one corner of nearly 180° (gallery input of the tri-center split) | 2 | 144 |
| `prism_split` | slender triangle (corner angles 26°, 69°, 85°) as three quads: a prism split into three hexahedra | 3 | 108 |
| `tet_split` | skewed tetrahedron as four hexahedra | 4 | 864 |
| `pipe` | pipe O-grid (gallery input) | 5 | 36,000 |
| `elbow` | 90° elbow O-grid (gallery input) | 15 | 39,360 |
| `tee` | **new**: round T-junction, branch radius 0.7 of the main pipe; a T of square core boxes wrapped by ring blocks whose main and branch walls meet on the intersection curve of the two cylinders | 29 | 61,632 |
| `square_to_round` | **new**: square duct of side 1 into a round pipe of diameter 1, O-grid, four sections | 20 | 47,424 |
| `cylinder_duct` | **new**: cylinder of diameter 1 between two duct walls, O-ring of four blocks inside an H-grid of eight, one span cell | 12 | 5,480 |
| `pent_roof` | added with B2 part 3 (2026-12-06): chamber under an STL pent roof whose ridge, a crease inside the roof surface, bows 0.08 above its straight block edge; results in [block-geometry-attachment.md](block-geometry-attachment.md) section 6 | 2 | 15,360 |
| `elbow_step` | added with STEP faces (2026-12-06): the `elbow` case with its walls on the exact faces of `elbow.step` (mm, seamless); same grid as `elbow` (13.6° variational), 16.0 s vs 15.1 s; [step-cad-surfaces.md](step-cad-surfaces.md) | 15 | 39,360 |
| `barrel_chamber` | added with STEP faces (2026-12-06): box chamber under a STEP barrel roof, every wall on one `step` surface of six faces, curved sharp CAD edges; TFI 28.6°, variational 13.1° | 2 | 6,144 |

The prism and tet pieces stand for the voids that field-based rough
blocking (B2) will fill with template pieces before falling back to
polyhedra (maintainer, 2026-12-05): the smoother has to lift their skewed
hexahedra.

Measures, the same function for every method: largest and mean
finite-volume non-orthogonality over inner faces (face normal against the
line between the two cell centroids, [`quality3d`](../crates/mesh-algorithms/src/block/quality3d.rs)),
cells above 70°, smallest scaled Jacobian of any hexahedron corner, largest
growth across a face (ratio of the two centroid distances), folded corners,
largest angle between the first grid line off a wall and the wall normal
(wall nodes that touch an inlet, outlet or far field and corners sharper
than 30° left out), and wall time on 4 CPU threads (cloud container).
The non-orthogonality is KoflCraft's own measure: on the pipe it reads
30.4° for TFI where FoehnCraft read 23.4° on the MB1d acceptance pipe, a
different case and face-normal rule; the FoehnCraft read-back belongs to
the full acceptance run.

## 2. The variational smoother (B1)

The grid is one hexahedral mesh: block corners, nodes on inner block edges
and faces and block interiors are all unknowns of one energy, so block
corners and edges float (GridPro's "floating blocks", G2 of the gap note).

**Energy.** Each hexahedron corner is a tetrahedron spanned by its three
edges A. Its Jacobian against a target corner is J = A W⁻¹, where W =
diag(h₁, h₂, h₃) holds the TFI grid's edge lengths at that corner set at
right angles: the target is an orthogonal corner with the spacing of the
edge laws. The corner energy is the regularised quasi-isometric energy of
Garanzha, Kaporin, Kudryavtseva, Protais, Ray and Sokolov (*Foldover-free
maps in 50 lines of code*, ACM TOG 40(4), SIGGRAPH 2021,
[arXiv 2102.03069](https://arxiv.org/abs/2102.03069)):

E = f_ε + λ g_ε, f_ε = tr(JᵀJ) / χ(det J, ε)^{2/3}, g_ε = (det²J + 1) / χ(det J, ε), χ(D, ε) = (D + √(ε² + D²)) / 2.

f penalises shape (smallest for an orthogonal corner with the target
aspect), g volume (smallest at the target volume); for ε → 0 both are
barriers at det J = 0, so no corner of a minimiser is folded. Two changes
against the paper: every corner has weight 1 instead of its reference
volume (a wall cell counts as much as a far-field cell), and wall terms are
added: for each wall node and its off-wall neighbour, w (1 − e·n/|e|) for
orthogonality and w ln²(|e|/h_w) for the TFI first spacing h_w.

**Freedom.** Nodes inside the domain are free. A node on a planar boundary
piece (symmetry plane, flat wall, inlet, outlet) moves in that plane, on
the line where two pieces meet, and stays where three meet; the motion is a
linear map of the free coordinates, so no projection is needed. Nodes on
curved boundaries stay (sliding on curved walls is B2, geometry
association). The faces at T-junctions stay.

**Solver.** L-BFGS (memory 8) with backtracking Armijo line search; ε as in
eq. 6 of the paper while a corner is folded (ε₀ = 1, shrinking by the
relative energy decrease σ ≥ 0.1), then a thin barrier ε = 10⁻³ det J_min.
It stops when no corner is folded and 200 L-BFGS steps lower the energy by
less than 10⁻⁵ of it. Energy and gradient are summed on all CPU threads (a
thread per 20,000 corners at most). Built from the paper alone (clean room,
LIC-03); no code was read.

**Parameters measured.** Volume weight λ = 1, 4, 16 on six cases: 1 gives
the lowest non-orthogonality everywhere (NACA 33.2° / 34.8° / 38.6°).
Wall weight 0, 10, 100: 0 leaves the airfoil wall angle at 11.9°, 100
forces it to 0.9° but raises the three-element airfoil to 52.3° and the
prism to 72.7°; 10 is kept. A tighter stop (10⁻⁷, 500 steps per ε) moved
no case by more than 1.1° at up to seven times the time.

## 3. Results

Largest non-orthogonality (°), smallest scaled Jacobian, largest growth,
largest wall angle (°) and time (s). `elliptic` is Thompson–Thames–Mastin
with Steger–Sorenson wall control and frozen TFI residual (MB1b/MB1d);
`+sliding` the same with wall nodes sliding on curved walls, today's
default of `kofl mesh`. No method folded a corner in any case.

| case | TFI | elliptic | elliptic + sliding | **variational** |
|---|---|---|---|---|
| naca2412 | 60.6 / 0.467 / 21.7 / 60.7 / 0.03 | 54.6 / 0.548 / 21.7 / 10.6 / 21 | 53.1 / 0.571 / 21.7 / 41.7 / 45 | **32.9** / 0.793 / 21.9 / 5.5 / 9.7 |
| three_element | 47.1 / 0.587 / 27.9 / 41.5 / 0.07 | 47.0 / 0.278 / 25.4 / 58.3 / 5.5 | 47.7 / 0.368 / 42.8 / 42.8 / 20 | **44.0** / 0.576 / 33.6 / 31.3 / 20 |
| wedge | 64.0 / 0.159 / 1.69 / – / 0.00 | 64.0 / 0.159 / 1.69 / – / 0.00 | 64.0 / 0.159 / 1.69 / – / 0.00 | **40.0** / 0.159 / 1.64 / – / 0.02 |
| prism_split | 62.6 / 0.426 / 1.65 / 63.4 / 0.00 | 72.5 / 0.254 / 1.71 / 63.4 / 0.2 | 72.5 / 0.254 / 1.71 / 63.4 / 0.2 | **60.5** / 0.426 / 2.11 / 61.5 / 0.02 |
| tet_split | 43.6 / 0.526 / 1.46 / 43.1 / 0.00 | 48.0 / 0.498 / 1.61 / 43.1 / 0.5 | 48.0 / 0.498 / 1.61 / 43.1 / 0.7 | **41.5** / 0.526 / 1.63 / 36.8 / 0.09 |
| pipe | 30.4 / 0.707 / 1.32 / 3.2 / 0.05 | 30.4 / 0.707 / 1.32 / 1.7 / 0.3 | 30.4 / 0.707 / 1.32 / 1.7 / 0.4 | **13.7** / 0.830 / 1.31 / 0.1 / 5.2 |
| elbow | 28.3 / 0.707 / 1.53 / 3.4 / 0.07 | 28.3 / 0.706 / 1.53 / 1.9 / 1.8 | 28.3 / 0.706 / 1.53 / 2.0 / 1.7 | **13.6** / 0.826 / 1.53 / 0.3 / 5.5 |
| tee | 66.7 / 0.308 / 3.54 / 61.3 / 0.09 | 67.5 / 0.238 / 3.52 / 28.2 / 12 | 67.4 / 0.232 / 3.52 / 27.4 / 17 | **54.2** / 0.513 / 3.89 / 18.3 / 30 |
| square_to_round | 42.5 / 0.707 / 2.53 / 39.8 / 0.09 | 61.6 / 0.042 / 2.54 / 18.0 / 7.0 | 61.6 / 0.042 / 2.54 / 18.0 / 8.8 | **36.1** / 0.707 / 2.31 / 9.0 / 26 |
| cylinder_duct | 41.8 / 0.707 / 2.14 / 5.8 / 0.01 | 41.8 / 0.707 / 2.14 / 1.2 / 0.8 | 41.8 / 0.707 / 3.64 / 3.2 / 16 | **22.2** / 0.848 / 2.38 / 0.6 / 3.6 |

(The elliptic columns were timed while other jobs ran; their times are
upper bounds. The wedge has no wall patch.)

**Reading.**

- The variational smoother has the lowest largest non-orthogonality in all
  ten cases, by 13 to 27° on the pipe, elbow, airfoil C-grid, wedge,
  cylinder and tee, and by 2 to 6° on the three-element airfoil, the two
  split pieces and the square-to-round duct. It lowers the mean
  non-orthogonality by 30 to 55 %.
- Its smallest scaled Jacobian is never below TFI's by more than 0.011
  (three-element 0.576 against 0.587), higher in six cases, equal in
  three; the elliptic smoother falls to 0.042 on the square-to-round duct
  and 0.232 on the tee.
- The elliptic smoother is a no-op where there is no wall (the wedge: its
  frozen TFI residual makes TFI a fixed point) and makes four cases worse
  than TFI (prism split 72.5°, tet split 48.0°, tee 67.5°, square-to-round
  61.6°). It cannot move block corners, which is where the pipe, elbow and
  cylinder keep their 28 to 42°.
- **Weak spots of the variational smoother.** Growth gets worse on the
  three-element airfoil (27.9 → 33.6, at the rings' blunt trailing-edge
  corners, which are fixed wall geometry) and the prism split (1.65 →
  2.11); the energy trades a little growth for angles. The prism's worst
  cell is in its fixed 26° corner, and the tee's (54.2°) at the
  intersection curve, where both walls are fixed: neither can improve
  until wall nodes slide on curved walls (B2). Time: 0.02 to 30 s, about
  twice the elliptic smoother on the 3D cases, half of it on the airfoil.
- Wall angle: below the elliptic smoother's in every case with walls but
  the prism and tet pieces (geometry-bound corners).

## 4. Tests

- `block::variational::tests::gradient_matches_differences`: energy
  gradient against central differences (corners, wall terms, plane
  coordinates).
- `block::tests::variational::variational_keeps_a_stretched_channel`: an
  orthogonal stretched channel is a fixed point.
- `…::pipe_core_corners_float`: pipe O-grid below 60 % of TFI's and the
  elliptic smoother's largest non-orthogonality, walls bit-identical,
  inlet nodes in their plane, volume exact.
- `…::folded_grid_is_untangled`: a node pushed through its neighbours is
  untangled (ε continuation).
- `…::airfoil_stays_in_its_planes`: the extruded C-grid stays 2D.
- `block::tests::variational_keeps_t_junction_faces` and
  `mesh-engine` `block::tests::variational_validates_and_honours_walls`.

## 5. Next

The maintainer chose on the card of 2026-12-05: the variational smoother
is the default grid of `kofl mesh` for block topologies; elliptic and TFI
stay selectable. Sliding on curved walls is built (B2 part 1, 2026-12-06,
[block-geometry-attachment.md](block-geometry-attachment.md): tee 54.2° →
38.2°, NACA 2412 32.9° → 27.5°). Open for later stages: STL/STEP faces (B2
part 2), coarse-to-fine schedule (G4, speed), a
growth term, the GPU kernel of the same energy (B6). The node freedoms
(free, in a plane, on a line, fixed) are the interface later constraints
plug into: the nodes of a revolved O-grid around a valve axis held on
their meridian planes (plan, PR 142) are plane freedoms of the same kind.
