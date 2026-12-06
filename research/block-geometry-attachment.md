# Block grid nodes attached to the geometry (B2, part 1)

**Status:** built, 2026-12-06. Stage B2 of
[block-structured-gridpro-gap.md](block-structured-gridpro-gap.md)
(section 9 order: B0 baseline, B1 smoother, **B2 geometry attachment**).
Part 1 covers the geometry a block topology carries itself: planes,
analytic cylinders and tori, and curved faces defined by edge curves
(section contours, Coons faces). STL patches and STEP faces come next
through the same entity interface. Code:
[`block::attach`](../crates/mesh-algorithms/src/block/attach.rs),
[`block::variational`](../crates/mesh-algorithms/src/block/variational.rs),
[`grid::fine_faces`](../crates/mesh-algorithms/src/block/grid.rs).

## 1. Why

After B1 the variational smoother moved every node off the boundary and
let nodes on flat boundary pieces slide in their plane, but nodes on curved
walls stayed where TFI put them. The worst cells of the benchmark sat
exactly there: the tee's intersection curve (54.2°), where both walls are
fixed, the airfoil's trailing-edge region, and the slender corners of the
split pieces. GridPro's lesson (gap note, G2) is that boundary nodes are
unknowns too, held only on the entity they belong to.

## 2. Method

**Entities.** Every boundary quad of the grid gets one entity:

- the topology's analytic surface of its block face (cylinder, torus),
  projected exactly;
- otherwise its *piece*: the quads of one patch, joined across shared
  edges where neighbouring quads meet at less than 30°. A planar piece is a
  plane (as in B1, now also for flat walls that meet at sharp edges, such
  as the sides of a square duct); a curved piece is a smooth triangle
  surface (below).

**Node constraints.** A node collects the distinct entities of its quads.
On one it slides on the surface; on two that cross (normals more than 30°
apart) it slides along their intersection curve: the rim of a pipe at its
inlet, the intersection of the tee's two cylinders, an airfoil section on
the symmetry plane; on three or more it stays. Two entities that meet
tangentially (the seam between an elbow's straight cylinder and its
torus) cannot be intersected: the node slides on the first and in the
plane through its start across the seam. A node on a sharp crease inside
one piece (the closed trailing edge of an airfoil, which the piece reaches
around the leading edge without crossing the crease) stays; crease curves
as entities of their own come with feature curves of STL and STEP input.
T-junction faces stay, as in B1.

**Moving on curved entities.** The variational solver keeps its linear
coordinates: a node moves in the tangent plane of its surface (or along the
tangent of its curve) at an anchor, and after every move it is put back by
Newton steps of the least-norm correction x ← x − N(NᵀN)⁻¹φ, φ the signed
distances to its entities and N their normals; a node on a plane and a
curved entity moves in the plane only, so an extruded grid stays 2D to the
bit. Its gradient is the tangent part of the node gradient at the
projected point, which is the exact derivative at the anchor (the energy
gradient test checks this against central differences on a pipe). Anchors
and tangent frames are renewed at every outer step and after a failed line
search; this is retraction-based Riemannian optimisation (Absil, Mahony,
Sepulchre, *Optimization Algorithms on Matrix Manifolds*, 2008) in its
simplest form.

**The curved surface.** The first version slid curved nodes on the TFI
wall itself, made smooth by Phong tessellation. On the NACA 2412 C-grid
that left wall nodes up to 0.23 first spacings off the section, for two
reasons, both fixed:

1. The trailing edge was not a crease of its own: the node slid along the
   tangent plane of the piece past the edge (2.2e-4 chords). Now creases
   inside a piece hold their nodes, and the surface keeps one normal per
   side there.
2. A coarse wall is a poor sample of the section near the leading edge.
   Now each curved block face is gridded **four times finer** from the
   topology's own edge curves and laws by the same TFI as the grid
   (`grid::fine_faces`; the topology's definition of the face), welded
   across shared edges, and the nodes slide on that.

The triangles are curved by Phong tessellation (Boubekeur and Alexa, ACM
TOG 27(5), SIGGRAPH Asia 2008) with α = 1/2, not their 3/4: on a circular
arc with exact normals the Phong offset over the chord is 4α t(1−t) h² R
and the arc's 2 t(1−t) h² R, so 1/2 reproduces arcs to second order (3/4
overshoots by half the sag; the attach test checks a 16-gon cylinder within
a tenth of its sag). Vertex normals use Max's weights e₁×e₂/(|e₁|²|e₂|²)
(J. Graphics Tools 4(2), 1999), exact on spheres and second order on
cylinders whatever the ratio of neighbouring cells, where area weights are
first order; on the coarse 40-cell test airfoil this alone took the error
from 4.0e-5 to 2.7e-5 chords, the fine faces then below 1e-5.

Topologies with T-junctions get no fine faces yet (their edges are pieces
of others); their curved pieces slide on the grid's own wall.

Built from the cited papers and textbook geometry (clean room, LIC-03);
no code was read.

## 3. Results

Ten-case benchmark of B0/B1 (`cargo run --release -p mesh-engine --example
block_smoother_benchmark`), 4 threads in the cloud container. `B1` is main
before this change (walls fixed); `B2` the new default. Largest
non-orthogonality (°) / smallest scaled Jacobian / largest growth /
largest wall angle (°) / wall nodes off the wall in first spacings / time
(s). The last measure is new: the largest distance of a wall node from the
wall, with cylinders and tori exact and other wall faces gridded sixteen
times finer than the topology (four times finer than the faces the nodes
slide on) and Phong-smoothed, divided by the smallest first spacing.

| case | TFI | B1 | **B2** |
|---|---|---|---|
| naca2412 | 60.6 / 0.467 / 21.7 / 60.7 / 0.001 / 0.04 | 32.9 / 0.793 / 21.9 / 5.5 / 0.001 / 10.7 | **27.5** / 0.844 / 22.0 / 0.9 / 0.000 / 13.1 |
| three_element | 47.1 / 0.587 / 27.9 / 41.5 / 0.001 / 0.1 | 44.0 / 0.576 / 33.6 / 31.3 / 0.001 / 22.8 | **40.3** / 0.571 / 33.9 / 31.2 / 0.005 / 49.7 |
| wedge | 64.0 / 0.159 / 1.69 / – / – / 0.00 | 40.0 / 0.159 / 1.64 / – / – / 0.02 | **30.7** / 0.158 / 1.58 / – / – / 0.16 |
| prism_split | 62.6 / 0.426 / 1.65 / 63.4 / 0 / 0.00 | 60.5 / 0.426 / 2.11 / 61.5 / 0 / 0.04 | **36.5** / 0.426 / 1.77 / 25.0 / 0 / 0.04 |
| tet_split | 43.6 / 0.526 / 1.46 / 43.1 / 0 / 0.00 | 41.5 / 0.526 / 1.63 / 36.8 / 0 / 0.11 | **17.9** / 0.526 / 1.53 / 15.5 / 0 / 0.20 |
| pipe | 30.4 / 0.707 / 1.32 / 3.2 / 0 / 0.08 | 13.7 / 0.830 / 1.31 / 0.1 / 0 / 5.8 | 13.7 / 0.830 / 1.31 / 0.0 / 0.000 / 6.6 |
| elbow | 28.3 / 0.707 / 1.53 / 3.4 / 0 / 0.07 | 13.6 / 0.826 / 1.53 / 0.3 / 0 / 5.9 | 13.6 / 0.826 / 1.52 / 0.3 / 0.000 / 15.2 |
| tee | 66.7 / 0.308 / 3.54 / 61.3 / 0.345 / 0.1 | 54.2 / 0.513 / 3.89 / 18.3 / 0.355 / 41.5 | **38.2** / 0.562 / 3.76 / 2.3 / 0.000 / 36.9 |
| square_to_round | 42.5 / 0.707 / 2.53 / 39.8 / 0.298 / 0.1 | 36.1 / 0.707 / 2.31 / 9.0 / 0.302 / 39.9 | **31.1** / 0.707 / 2.30 / 0.5 / 0.034 / 20.1 |
| cylinder_duct | 41.8 / 0.707 / 2.14 / 5.8 / 0 / 0.02 | 22.2 / 0.848 / 2.38 / 0.6 / 0 / 4.3 | 22.3 / 0.848 / 2.38 / 0.1 / 0.000 / 4.4 |

(The B1 column is main at 1445150, rerun here; its wall distances come
from this branch with `wall_sliding: false`, which keeps curved walls fixed
as B1 does. That run also splits flat walls at sharp edges, so it differs
from B1 by at most 0.4° in max non-orthogonality.)

**Reading.**

- Largest non-orthogonality drops in six cases, by 16° on the tee (the
  intersection curve now floats), 24° on the prism piece, 24° on the tet
  piece, 9° on the wedge, 5° on the NACA C-grid and the square-to-round
  duct, 4° on the three-element airfoil. Pipe, elbow and cylinder were
  already orthogonal at their walls and stay within 0.1°.
- Geometry fidelity improves where TFI was off the geometry: on the tee
  and the square-to-round duct, TFI's edge and face nodes next to the
  cylinders are up to 0.35 first spacings off them (edges given as splines
  through sample points, faces between curved edges); B2 puts every node
  of a cylinder face on the cylinder (0.000) and the transition within
  0.034. Airfoil wall nodes stay within 0.0005 (NACA) and 0.005
  (three-element, 24 surface cells) first spacings of the section.
- Smallest scaled Jacobian: never below B1 by more than 0.005
  (three-element 0.576 → 0.571; wedge 0.159 → 0.158); higher on the tee and
  NACA. Growth: better on four cases, three-element 33.6 → 33.9 (the ring's
  fixed blunt trailing-edge corners, still the B1 weak spot).
- Wall angle: 0.0 to 2.3° wherever the wall is smooth (tee 18.3° → 2.3°,
  square-to-round 9.0° → 0.5°); the three-element airfoil keeps 31° at its
  blunt trailing-edge corners.
- Time: the same or less on 3D cases with analytic walls (tee 41 → 37 s),
  about twice B1 on the three-element airfoil (23 → 50 s) and the elbow
  (6 → 15 s): more unknowns and a fresh tangent frame every outer step.
  Coarse-to-fine and the GPU kernel (B6) are the speed levers.
- No folded corner in any case.

**FoehnCraft read-back (by hand, 2026-12-06).** FoehnCraft (main at
e5f658d, built in the cloud) read the `kofl mesh` VTU of the acceptance
block cases and the tee with TFI, B1 (`wall_sliding: false`) and B2; every
grid with 0 inverted faces and 0 negative volumes. Its largest
non-orthogonality (°):

| case | cells | TFI | B1 | B2 |
|---|---:|---:|---:|---:|
| pipe (acceptance) | 15,360 | 23.39 | 19.94 | 19.91 |
| elbow (acceptance) | 15,360 | 23.77 | 19.94 | 19.91 |
| NACA 2412 C-grid (acceptance, 40 surface cells) | 2,400 | 60.54 | 31.97 | 27.13 |
| tee (benchmark) | 61,632 | 66.66 | 54.28 | 42.68 |

(FoehnCraft's measure differs from KoflCraft's own: 42.7° against 38.2° on
the tee.) This is the first read-back of variational grids by FoehnCraft:
the full CI run on main (run 47640672604) stopped before the block cases,
at the auto-manifold check of the sweep fill (0.57 % unmeshed against
0.5 %), which this change does not touch.

## 4. Tests

- `attach::tests::phong_follows_a_cylinder_closer_than_its_chords`.
- `variational::tests::gradient_on_curved_walls_matches_differences`:
  tangent-coordinate gradient on a pipe with sliding wall and rim nodes.
- `block::tests::variational::pipe_walls_slide_on_the_cylinder`: wall
  nodes on the cylinder to 1e-12 R, inlet nodes in their plane, no worse
  than fixed walls.
- `block::tests::variational::airfoil_wall_slides_on_its_section`: 2D to
  the bit, trailing edge fixed, wall nodes within 1e-5 chords of a fine
  section, better than fixed walls.
- The B1 tests keep the B1 path (`slide_curved: false`) and its
  invariants (curved walls bit-identical).
- Acceptance: the block cases (pipe, elbow, NACA 2412) now also mesh with
  the variational grid, FoehnCraft reads it back, and it may not raise
  FoehnCraft's largest non-orthogonality above TFI's.

## 5. Part 2: STL patches (2026-12-06)

The maintainer chose, on a card, a `surfaces` entry of kind `stl` next to
cylinder and torus: `{"kind": "stl", "file": ..., "patches": [...]}` with
an optional `patch_map`, files relative to the topology. Nothing else in
the block model changes: a surface is still a set of boundary faces and a
shape, so the check, TFI and the smoother see one more shape.

- Reading. The STL's facets are read without the closed-shell check (a
  wall patch alone is open); a patch map still needs the closed shell,
  whose facet order it names. The named patches' facets are welded and
  kept as a mesh surface of the topology (`BlockTopology::meshes`).
- Shape. The facets become the same `TriSurface` as the curved pieces of
  part 1: Phong tessellation with α = 1/2 on vertex normals with Max's
  weights, split into corner normals at edges sharper than 30°, so a
  faceted cylinder is followed to second order between its facets.
- TFI projects every grid node of a face on the surface onto it (closest
  point on the Phong surface); the variational grid gives the faces the
  entity `Mesh` and slides their nodes in the tangent frame with the same
  least-norm Newton projection as on analytic surfaces.
- Check. A block vertex may lie 1e-4 of the STL's bounding-box diagonal
  off the facets (STL coordinates are single precision); the message
  gives the distance and points to `block.move_vertex`. An unread STL, an
  STL without facets in the patches, and a missing patch (with the
  patches the STL has) are refused before any grid.
- Tool. `block.set_surface` sets a surface's shape and puts a block
  patch's faces (or given faces) on it, taking them off any other surface.

Result. The pipe O-grid (6 + 6 cells around a radius of 0.5) on a 64 × 8
facet STL of its cylinder: max non-orthogonality 11.09°, the same as on
the analytic cylinder; wall nodes 1e-6 off the true radius where the
facet sag is 6e-4, because the Phong surface of a regular polygon prism
is the circle to second order.

## 6. Part 3: feature curves (2026-12-06)

A crease inside one surface (the ridge of a pent roof, a chamfer, the
closed trailing edge of a wing) held its nodes in parts 1 and 2. Part 3
makes it an entity of its own, a curve.

- Detection. An edge of a surface's triangles (STL facets, or the
  triangles of a curved piece of the grid) is a feature edge when its two
  triangles meet at more than 30° (the angle at which the Phong surface
  already keeps a normal per side), or when more than two share it.
  Feature edges are chained through the vertices with two of them; a
  vertex with one or three and more, or where the chain turns by more
  than 30°, ends it; a chain that returns to its start is closed (dihedral
  feature edges as in Hubeli and Gross, *Multiresolution feature
  extraction for unstructured meshes*, IEEE Visualization 2001).
- Shape. Between the chain's vertices the curve is a cubic with the
  tangents of the circles through three neighbouring vertices and handles
  of (2/3) L tan(θ/4) / sin(θ/2), the standard cubic of a circular arc, so
  a circular crease is followed to fourth order: a quarter circle through
  6 points is within 1e-6 of its radius where the chords are 1.2e-2 off.
  This is the curve counterpart of the Phong surfaces (second order on
  arcs).
- Nodes. A grid node is on a crease when two of its wall quads on one
  surface meet at more than 30°; it slides along the nearest feature curve
  of that surface when its two crease edges run straight through it, the
  curve runs along them within twice its longest wall edge, and the
  closest point is not an end of the curve. Its constraint is the curve:
  the closest point is its projection, the curve tangent its one freedom
  (the variational solver's `Line` freedom, two normals whose cross
  product is the tangent). A corner of creases, the end of a crease, a
  crease that meets another entity (a symmetry plane) and a grid crease
  with no feature curve near it hold, as before.
- Edges. A straight block edge whose boundary faces all lie on one STL
  surface is put on the feature curve that passes through both its
  vertices (within the check tolerance; the way round whose midpoint is
  nearest the chord's, at most three chords long), its nodes spaced by the
  curve's arc length with the edge's law; otherwise its nodes are
  projected onto the smooth surface. So TFI starts on the STL and the
  smoother does not have to pull a whole edge onto it. Edges with an
  explicit arc or spline keep it.
- Report. `kofl mesh` writes `surface_deviation` per surface: for an STL
  the largest and mean distance of the grid's nodes on it from the facets
  as read and from the smooth surface (largest also per bounding-box
  diagonal), for a cylinder or torus the largest and mean distance. The
  variational report counts `on_creases` and `held_on_creases`.

Result. Bench case `pent_roof` (test-fixtures/block-bench, a chamber under
an STL pent roof whose ridge bows 0.08 above the straight block edge
between its ends; 2 blocks, 15,360 cells):

| | main TFI | main variational | part 3 TFI | part 3 variational |
|---|---:|---:|---:|---:|
| max non-orthogonality ° | 30.0 | 27.5 | 30.2 | 18.1 |
| min scaled Jacobian | 0.865 | 0.617 | 0.859 | 0.865 |
| wall off / first spacing | 8.65 | 10.1 | 0.001 | 0.003 |
| time s | 0.03 | 6.8 | 0.03 | 4.1 |

23 ridge nodes slide, 2 (the ridge's ends on the end walls) hold. The
nine other bench cases give the same numbers as main; square-to-round
goes from 31.1° to 31.2° (wall off 0.034 → 0.042 first spacings, 42 →
51 s): its corner creases fade into the round section, and 96 nodes on
them slide now. The unit test (`crease_nodes_slide_along_the_ridge`, 10 ×
16 × 8 cells per block) reads main 23.8°, part 3 12.8°, ridge on the roof
to 1e-6.

## 7. Next

- STEP faces and STEP edges as entities: built on the route the maintainer
  picked (card of 2026-12-06: exact CAD surfaces), see
  [step-cad-surfaces.md](step-cad-surfaces.md) (reader PR 153; surfaces of
  kind `step` with trimmed faces and sharp CAD edges as creases next);
  keep/relax edge classes (virtual topology) after that.
- The 4-valve pent-roof head fixture on STL patches (B3 flagship).
- Coarse-to-fine schedule and a growth term (B1 leftovers); fine faces for
  topologies with T-junctions.
- Meridian-plane constraints for revolved valve and seat grids (plan
  section 10) are plane entities of the same kind.
