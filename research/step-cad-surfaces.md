# Block grids on exact CAD surfaces from STEP (B2 part 4)

**Status:** step 1 built, 2026-12-06. The maintainer chose this route on a
card that day: attach block grid nodes to the **exact** CAD surfaces of a
STEP file. The alternatives were tessellating the STEP faces first and
attaching to the triangles, or exporting STL from CAD. Requirements: BS-07,
STP-01 to STP-04, STP-07 to STP-10. Plan:
[block-structured-gridpro-gap.md](block-structured-gridpro-gap.md) (B2),
[block-geometry-attachment.md](block-geometry-attachment.md) (parts 1 to 3).

## Why exact surfaces

A GridPro-class mesher ties its topology to the CAD model, and its nodes
sit on the CAD surfaces themselves, not on a tessellation of them. With
exact surfaces, a wall node is on the wall to rounding. Curvature comes
from the surface (STP-07), and no tessellation tolerance is added to the
STEP file's own uncertainty. The heat exchanger (MD-18) has 41 planes,
64 cylinders, 4 cones, 4 tori and 4 B-spline faces, and every one of
them has an exact closest point.

## Step 1: reader and exact geometry (PR 153)

- **`mesh_geometry::step`**, the project-owned B-rep interface (OPEN-13). It
  reads a STEP file through `step-io` (pinned `=0.4.0`) and returns
  bodies, faces and edges in metres:
  - The unit comes from the file (STP-02), with the modelling uncertainty.
  - The product structure is flattened (STP-03). Each part's solids and
    surface models are placed by the composed occurrence placements, so a
    part used twice gives two bodies. Body names are made unique with
    `[k]`.
  - Faces carry their name, body, exact surface and sense. Edges carry their
    exact bounded curve, their ends and the faces they bound (STP-04).
  - A face on a surface kind without an exact form, or an edge without a
    curve, is listed in `skipped`, never dropped silently (STP-01). Files
    over 1 GiB are refused before parsing, and the assembly walk stops at
    64 levels (STP-08).
- **`mesh_geometry::cad`**, exact geometry written from the literature:
  - Planes, cylinders, cones, spheres and tori stay in their STEP form
    (ISO 10303-42 `elementary_surface`: a frame plus radii), with closed-form
    closest points. A cone's foot is the nearest point of its generator in
    the meridian half-plane, not the radial one.
  - Every other surface, and every edge curve, is a rational B-spline:
    basis functions and derivatives by A2.1 and A2.3 of Piegl and Tiller,
    *The NURBS Book* (1997), rational derivatives by the quotient rule (4.2,
    4.5), and point inversion (6.1) by Newton steps from the best of a grid
    of samples, clamped to the domain.
- **Tests.**
  - A rational quarter circle sits on its circle to 1e-14 and finds feet at
    the right angle.
  - A bicubic plane and a rational cylinder patch find exact feet.
  - The analytic feet are normal projections, and they move with a placement
    (rotation, translation, scale 1e-3).
  - The heat exchanger reads as its README lists it: mm (1e-3), uncertainty
    1e-5 m, 13 bodies, 117 faces of the kinds above. Every edge, at its ends
    and at 7 points between, lies on the faces it bounds within the file's
    uncertainty (worst 5.9 µm, on a cylinder: Fusion's curves are within
    its 0.01 mm). The closed file adds the four caps as surface bodies on
    their planes.

## LIC-13 note: what was read of `step-io`

STEP parsing is format work: the ISO 10303-21 syntax and the EXPRESS
schemas. Papers do not cover it, and OPEN-13 decided on a permissive Rust
reader as a dependency. To call it, the following was read: its README;
the signatures and doc comments of the public `scene` API (`Scene`,
`ProductDef`, `Occurrence`, `Transform::matrix`, `Solid`, `SurfaceModel`,
`Face`, `Bound` (with `orientation` and `oriented_edges`, read for step
2), `Edge`, `Surface::kind`/`to_nurbs`, `Edge::to_nurbs`,
`units`); the `SurfaceKind` and `CurveKind` enums; the field names of the
generated entity structs (`Plane`, `CylindricalSurface`, `ConicalSurface`,
`SphericalSurface`, `ToroidalSurface`, `Axis2Placement3d`,
`CartesianPoint`, `Direction`, `Reals3`); and the public `NurbsCurve` and
`NurbsSurface` structs. No algorithm of the crate was read, ported or
translated. Its conversion of edges and B-spline kinds to NURBS is called
as a library function. Evaluation, closest points and placements are our
own, from the book above.

## Step 2: block grids on trimmed STEP faces

A `surfaces` entry of kind `step` puts block faces on the exact faces of a
STEP file:

```json
{"name": "wall", "shape": {"kind": "step", "file": "elbow.step",
                           "bodies": ["elbow"], "faces": [0, 1, 2]},
 "faces": [[...block face...], ...]}
```

`bodies` and `faces` are optional (all bodies, all their faces); `faces`
are the file's face numbers in reading order, which `step.inspect` lists
with kind, size, a point on each face and its box. `block.set_surface`
takes the same shape. The file is read relative to the topology's folder,
like an STL.

- **Trimmed faces** (`mesh_geometry::trimmed`). A face is its surface
  inside its loops. The loops come from the file as the face runs them
  (`oriented_edges` and the bound's flag), sampled and put on the
  surface's parameters, angles unwrapped along each loop. A closed edge (a
  full circle) starts where the loop meets it, not at its curve's
  parameter origin. A loop either closes in the parameter plane or wraps
  once around a periodic direction (seamless cylinder bands, sphere caps,
  torus segments between tube circles, the closed B-spline fillets of the
  heat exchanger). A point is classified by the signed crossings of a ray
  along the direction its loops do not wrap around (the winding number of
  Hormann and Agathos, CGTA 2001, written for wrapping loops), with the
  winding number at the ray's end read from the loop at the extreme point.
  Every parameterisation is right-handed about the surface normal
  (`cad::CadSurface::at`, tested), so the face is left of its loops for
  `same_sense` faces and right of them otherwise. A ray through a loop
  vertex (a point on a seam at ±π) is shifted by 1e-9 of the loop extent.
- **Closest point.** The foot on the surface when it is inside the
  loops, else the nearest point of the face's boundary curves; over a set,
  the nearest face (boxes prune). A B-spline face starts its inversion at
  the nearest of its inside samples, and a loop point whose start ends off
  the surface (across a closed B-spline's seam) starts again from the
  full sample grid.
- **Creases.** Edges between two faces of the set whose outward normals
  differ by more than 30° (`attach::SHARP_DEG`) at any of 7 points are
  chained between corners. Each chain is a feature curve of exact edges
  (`FeatureCurve::exact`: segment i is edge i), so nodes slide along the
  exact CAD edge and a straight block edge with both ends on it follows it
  (report: `follows: cad_edge`; a straight edge on a face is projected,
  `cad_surface`).
- **In the grid.** The exact faces stand in for the triangles of an STL
  surface (`mesh_core::block::ExactSurface` behind `TriSurface`), so TFI,
  the variational smoother's sliding, the crease handling and the check
  work unchanged. The mesh report gives `surface_deviation` of kind `step`
  (`from_exact_faces`).
- **Refusals.** An unknown body, a face outside the named bodies and a
  face whose loops cannot be classified (a loop that does not close, loops
  wrapping both directions) are refused with what the file has.

Results (fixtures written by `test-fixtures/block-bench/make_step_cases.py`):

| Case | Grid | max non-ortho ° | wall nodes off the exact faces | time |
|---|---|---:|---:|---:|
| elbow, analytic cylinders and torus | TFI / variational | 28.3 / 13.6 | 0 (analytic) | 15.1 s |
| elbow on `elbow.step` (mm, seamless faces) | TFI / variational | 28.3 / 13.6 | 1e-16 m | 16.0 s |
| barrel chamber on `barrel_chamber.step` (6 faces, 12 sharp edges) | TFI / variational | 28.6 / 13.1 | 9e-15 m | 3.6 s |

The elbow's TFI grid is the analytic one node for node (1e-12 m). In the
barrel chamber 124 nodes slide along the sharp edges (two of them circular
arcs where the roof meets the end walls) and the 8 box corners hold.
On the heat exchanger every face holds exactly one side of each of its
edges (a point just across the edge's middle, on the surface).

## Step 3: keep or relax edges (virtual topology)

The maintainer's idea (card, 2026-12-06: automatic proposal, the engineer
confirms): some CAD edges must be kept exact, others matter little to the
flow, and the grid may cross them. The sliver rule is the recommended option
of a second card the same day (smaller than one cell there).

- **Facts per edge** (`ExactSurface::edges`, `mesh_geometry::trimmed`):
  the file's edge number, its two faces, the largest angle between their
  outward normals at seven points along it, its length, whether both faces
  lie on one surface (points of each on the other's untrimmed surface
  within 1e-7 of its size, same kind), and the width of each face, 2 ×
  area / perimeter. The area is the loops' area in the parameter plane by
  Green's theorem (−∮ v du along a direction the loops wrap, so a seamless
  band counts) times the mean area element |S_u × S_v| at the loop points
  and samples; a periodic B-spline's unwrapped parameters are put back
  into its domain first (the closed fillets of the heat exchanger read
  3.8 mm wide, not 0). The width is exact for strips (the split chamber's
  chamfer: 14.04 mm by formula and measured) and the radius for a disc.
- **Rules** (`mesh_algorithms::block::edges::propose`), in order: seam,
  split line, tangent (below 1°), shallow (up to 30°, the smoothers' sharp
  angle) are relaxed; a sharper edge is relaxed when its chain of sharp
  edges is shorter than the cell there (sliver) or a face beside it is
  narrower than the cell (narrow face); otherwise kept. The cell is the
  mean spacing of the nearest block face on the surface (edge chords over
  their counts). STL creases (all sharper than 30° by construction) only
  meet the sliver rule. Feature edges by dihedral angle: Hubeli and Gross,
  *Multiresolution feature extraction for unstructured meshes*, IEEE Vis
  2001. Treating faces across unresolvable edges as one surface is the
  virtual topology of CAD meshers: Sheffer, Blacker, Bercovier, *Virtual
  topology operators for meshing*, IJCGA 10(3), 2000 (read as a paper
  only; the per-edge rules are our own).
- **Engineer's choice**: the surface entry's `edges` `{keep, relax}`
  (STEP edge numbers or STL crease numbers), written by `block.set_edges`
  for edges or a face group (every edge between two of the faces);
  `auto` removes the choice; the check refuses unknown numbers and an edge
  in both lists; a new shape drops the lists.
- **Effect**: the kept edges, chained through vertices where exactly two
  meet, are the surface's feature curves. A straight block edge with both
  ends on one follows it (as before); an arc or spline lying on one (7
  points within the vertex tolerance) keeps its own nodes, put onto it.
  The nodes of such block edges are recorded (`BlockGrid::curve_nodes`)
  and slide only along the curve in the variational grid, also where the
  edge is tangent and the grid does not bend (before, only nodes on a
  bend of the grid found a crease). Relaxed edges are no feature curves:
  nodes cross them. Nodes on a bend of the grid with no kept edge stay
  where TFI put them (unchanged).
- **Reports**: `block.check` `surface_edges` lists every edge (class,
  set by, automatic class, reason, angle, length, faces, cell, a point,
  the share of each kept chain that block edges run along) and warns
  about kept edges block edges do not cover; the mesh report's
  `surface_deviation.grid_faces` gives the quad-centre distance from the
  surface overall and beside each relaxed edge with an angle.

Numbers (split chamber, `test-fixtures/block-bench/split_chamber.step`,
2 blocks, 6,144 cells): 21 edges, 14 kept, 7 relaxed (2 split lines, 3
narrow face, 2 sliver), warnings for the two floor edges of the end walls
(the block corners sit at the chamfer's top). Relaxed chamfer: grid faces
5.0 mm off it (half its 10 mm), 39 crease nodes held; chamfer top kept by
the engineer: 31 of them slide along it (held 8), the same quality
(smallest scaled Jacobian 0.848). Elbow STEP with its tangent seams kept:
the 40 ring nodes are curve nodes on the circles (1e-12 m), quality as
before (the plane-across-seam rule held them there already). Barrel
chamber and pent roof: classes keep every sharp edge; results unchanged.

Open: a relaxed sliver between two kept edges is not collapsed (a block
corner at its one end leaves the kept edge at its other end uncovered, as
the split chamber's warnings show); no deviation limit refuses a relax.

## Next steps

2. Block surfaces of kind `step`: built, see above.
3. Keep or relax edges: built, see above.
4. The 4-valve pent-roof head on STEP (B3 flagship).
