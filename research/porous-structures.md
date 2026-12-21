# Porous structures: methods and sources (stage 1)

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
