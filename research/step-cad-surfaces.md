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

## Step 1: reader and exact geometry (this change)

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
`Face`, `Bound`, `Edge`, `Surface::kind`/`to_nurbs`, `Edge::to_nurbs`,
`units`); the `SurfaceKind` and `CurveKind` enums; the field names of the
generated entity structs (`Plane`, `CylindricalSurface`, `ConicalSurface`,
`SphericalSurface`, `ToroidalSurface`, `Axis2Placement3d`,
`CartesianPoint`, `Direction`, `Reals3`); and the public `NurbsCurve` and
`NurbsSurface` structs. No algorithm of the crate was read, ported or
translated. Its conversion of edges and B-spline kinds to NURBS is called
as a library function. Evaluation, closest points and placements are our
own, from the book above.

## Next steps

2. **Block surfaces of kind `step`.** A `surfaces` entry
   `{"kind": "step", "file": ..., "bodies": [...], "faces": [...]}` puts
   block faces on CAD faces. A node goes to the closest **trimmed** face:
   the face's loops are classified in its surface's parameter space,
   periodic where the surface is. CAD edges become exact curve entities,
   as STL creases did in part 3. TFI projects onto the faces, straight
   block edges follow the CAD edge through their ends, and `block.check`
   and the mesh report give the deviation per surface. A `step.inspect`
   tool lists bodies, faces (id, name, kind, area) and edges, so an
   engineer can pick them.
3. **Keep or relax edges** (maintainer card, 2026-12-06: automatic
   proposal, engineer confirms). Every CAD edge and STL crease gets a class
   from its dihedral angle and length:
   - **keep:** exact; a block edge must lie on it, and nodes slide along it.
   - **relax:** the two faces act as one surface and nodes cross the edge.
     Typical cases are split lines on cylinders, tangent fillet borders and
     sliver edges.

   `block.check` lists each class with its reason, and a tool flips edges
   or face groups (virtual topology).
4. The 4-valve pent-roof head on STEP (B3 flagship).
