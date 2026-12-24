# Porous structures: methods and sources (stages 1, 3 and 4)

Design: [docs/porous.md](../docs/porous.md); requirements PS-01 to PS-56.
Everything is built from the papers below; no source code was read.

## TPMS nodal approximations

- H. G. von Schnering, R. Nesper, "Nodal surfaces of Fourier series:
  fundamental invariants of structured matter", Z. Phys. B 83 (1991)
  407–412. The trigonometric (nodal) forms of the gyroid, P, D, I-WP,
  Neovius, F-RD and the Fischer–Koch S used in the lattice literature.
- Lidinoid and Split P coefficients: the forms in common use in the TPMS
  lattice literature (for example the surveys of TPMS heat exchangers and
  scaffolds). They are approximations; the tests check periodicity and
  that each has a surface, not a published area.
- Wall thickness in length units: the field divided by its gradient
  length, the first-order distance to the zero set (G. Taubin, "Distance
  approximations for rasterizing implicit curves", ACM TOG 13 (1994)
  3–42). The measured mean wall of a thin sheet is within 5 % of the set
  wall for all nine types; at 0.4 mm in a 5 mm gyroid it is −3.6 %. A
  calibration per type (PS-08 "reports the achieved values") is in the
  report; an exact distance (a few Newton steps along the gradient) is a
  candidate for the grading stage if the error matters.

Literature areas of the exact minimal surfaces (Schoen's values per unit
cell) could not be confirmed from a source opened during the work, and the
nodal forms differ from the exact surfaces by about a percent. So PS-43's
area check is two independent measurements that must agree (the mid
surface triangulated, and half the wetted area of a thin sheet). Numbers
measured on the nodal forms, 1 mm cell: gyroid 3.09, Schwarz P 2.35,
Schwarz D 3.84 (mid-surface area at resolution 64).

## Honeycombs

- Exact signed distance to a convex polygon with rounded corners: the
  polygon shrunk by the radius r, its distance minus r (Minkowski sum
  with a disc).
- Closed forms: Steiner's formula for a convex set grown by a disc,
  A = A_s + P_s r + πr², P = P_s + 2πr.
- Units of the industry: cells per square inch and wall in mil
  (0.0254 mm); 400/4 gives pitch 1.27 mm, open frontal area 0.8464,
  hydraulic diameter 1.1684 mm (the textbook substrate).
- Folding into the cell: square and rectangular lattices by rounding;
  hexagons by the nearer of two rectangular sublattices; triangles by the
  rhombus of the lattice split into an upward and a downward triangle.
  The reflection across a shared cell edge maps one channel onto the
  other, so the channel of a point's own cell is its nearest.

## Unit-cell extraction

- Marching tetrahedra: A. Doi, A. Koide, "An efficient method of
  triangulating equi-valued surfaces by using tetrahedral cells", IEICE
  Trans. E74 (1991) 214–224. Chosen over marching cubes because it has no
  ambiguous cases and, with a conforming split, is watertight by
  construction.
- The cube split: Kuhn (Freudenthal) triangulation, six tetrahedra along
  the main diagonal; on every cube face the split runs from the lowest to
  the highest corner, so neighbouring cubes and the box caps agree.
- Orientation from the edge midpoints (where the crossing would be for a
  field of ±1), never from the actual crossings: a crossing on a grid node
  gives a zero-area triangle whose geometric normal is undefined. The
  gyroid is zero at the origin, a grid node, and the network test caught
  this.
- Caps: each box-face triangle clipped to the solid with the same shared
  edge vertices; volume by the divergence theorem over the closed surface.

Benchmark against the classical method (ALG-16): marching cubes was not
built; the tetrahedral method's closedness is a hard requirement here
(volumes and the later mesh), and the adaptive dual contouring of the
meshing stage (PS-44) replaces this extraction for surfaces that go to the
mesher. The unit cell's role is the report and a quick look.

## Grading

- Cells of a changing size: the structure is a function of three phases
  φ_a, and a cell of size L along the unit direction e_a needs
  ∇φ_a = (2π / L) e_a. When L changes along e_a only, that is a gradient
  field and φ_a the integral of 2π / L (kept as a table of 129 values and
  slopes, read by cubic Hermite pieces). Otherwise it is not, and φ_a is
  the minimum of ∫ |∇φ_a − (2π / L_a) e_a|², that is Δφ_a = ∇·((2π / L_a)
  e_a) with ∂φ_a/∂n = (2π / L_a) e_a · n on the boundary (S. Kawabe, N.
  Ohtani, M. Yang, M. Al Ali, K. Yaji, "Distortion-minimized
  de-homogenization for optimization of cell-size distribution in TPMS
  structures", arXiv 2605.06011, equations 7 and 8; opened during the
  work). The same least-squares phase per grating is used for spatially
  variant photonic lattices (R. C. Rumpf, J. Pazos, "Synthesis of
  spatially variant lattices", Optics Express 20 (2012) 15263; found by
  search, not opened).
- Its solution, as in the paper, by the discrete cosine transform: on a
  grid of cell-centred nodes the five-point (here seven-point) Laplacian
  with the natural boundary is diagonal with eigenvalues
  (2 − 2 cos(π q / N)) / h² per axis. The grid has at most 96 nodes an
  axis, so the transforms are plain matrix products. Between the nodes the
  phase is a quadratic B-spline, so its gradient, which the wall thickness
  divides by, has no jumps.
- What is solved is the difference from the even phase of the mean size,
  so an even size is met exactly. In a cylindrical frame the radial phase
  uses the wave number at the axis as its mean: with another one the
  difference would be a cone with its tip on the axis, which no smooth
  function follows.
- Wall thickness: the field over the length of its gradient in *space*,
  the chain rule through the phases included (Taubin, as above). A
  honeycomb's channel is an exact rounded polygon in the metric JJᵀ of the
  phases' Jacobian at the point, so its webs keep their thickness where
  cells are sheared or stretched; the wall is taken once per cell, at its
  middle.
- Blend of two types: f = (1 − w) f₁ / c₁ + w f₂ / c₂ with c the root mean
  square of |∇f| over a cell, and the gradient of f with ∇w in it.
- Distances: to a point, a line and a plane in closed form, to the
  housing by the same exact distance as the join.

Checked against closed forms, not against published pictures; see the
tests named in `docs/features.toml` (porous-grading).

## Structures in a housing

- Side of a housing's surface: the generalized winding number (A.
  Jacobson, L. Kavan, O. Sorkine-Hornung, "Robust inside-outside
  segmentation using generalized winding numbers", ACM TOG 32 (2013)),
  with far clusters of triangles as dipoles in a bounding volume tree (G.
  Barill, N. G. Dickson, R. Schmidt, D. I. W. Levin, A. Jacobson, "Fast
  winding numbers for soups and clouds", ACM TOG 37 (2018)). It stays
  meaningful across small gaps, where counting ray crossings fails.
- The inside of a housing given as metal: a walk over the free nodes of a
  grid from outside; a port's disc is not passed, and between two nodes a
  ray against the triangles sees metal thinner than the grid. The field
  "how far into the metal" is half the difference of the distances to the
  surface's inner and outer triangles, so the structure ends in the middle
  of the wall, never on its far side.
- Fillet between housing and structure: the union of two distance fields
  rounded by a circle, max(r, min(a, b)) − |(max(r − a, 0), max(r − b, 0))|,
  exact where the two walls are planes at a right angle (in common use for
  solid modelling with distance fields; the formula is the circle's
  equation).
- Fused surface: marching tetrahedra as for the unit cell, then the
  vertices nearest to the same grid node merged when the triangles round
  them form a disk (G. M. Treece, R. W. Prager, A. H. Gee, "Regularised
  marching tetrahedra: improved iso-surface extraction", Computers &
  Graphics 23 (1999) 583–598). Measured on a gyroid in a can: 22.9 million
  triangles become 6.2 million, the volume changes by 0.05 %, the surface
  stays closed.
- Separate solids, passages and pockets: union-find on the edges of the
  same tetrahedra, so the count belongs to the surface written.
