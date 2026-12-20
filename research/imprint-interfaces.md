# Imprinting two part meshes on a surface of revolution

Status: built 2026-12-20 for `mesh.connect` (MD-28, requirements v1.47),
`join = "imprint"` and `join = "sliding"`. Module
`crates/mesh-engine/src/connect_imprint.rs`.

## Why

The Francis-99 workshop meshes come as parts (casing, one guide vane
passage, one runner passage, draft tube). Where two parts meet, their faces
do not match. FoehnCraft runs a rotor with `[[mrf]]` only on a conformal
mesh, and a fixed interface whose faces do not match needs its D58, which
it does not have. So KoflCraft cuts the two sides into each other: every
overlap of a face of one side and a face of the other becomes an interior
face between their two cells, and every face that touches a cut edge gets
the new points on that edge. The result is one conformal mesh.

For a transient run FoehnCraft imprints the rotor–stator surface itself at
every time step (`[[sliding]]`, its D182 variant B). It asks that both
sides lie on one surface of revolution whose meridian is made of straight
pieces (within 1e-6 of the largest radius) and that the two sides' areas
match to 1e-8. `join = "sliding"` therefore does only the first step below
and writes the two sides as `<rotor>_rotor_interface` and
`<rotor>_stator_interface`.

## Method

1. **One surface.** The nodes of both sides are binned by their meridian
   point (r, z). A straight line is fitted to each side by its principal
   axis; the side that lies closer to its line is the reference, and its
   line is the surface (a cylinder, a cone or a disc about the axis). The
   rim nodes of both sides are put onto the ends of the reference; the
   other side is stretched along the line so its rims meet them. Nodes move
   by what the files differ (2e-5 m for the Francis-99 casing, whose
   outlet ring is written to 5 digits; 1e-10 m for the guide vane to runner
   pair). A side that does not cover whole rings is refused.
2. **Chart.** Each face goes into the plane (u, m), u = θ r̄ along the
   circle of mean radius r̄ (wrapped at 2π r̄), m along the meridian.
3. **Pre-snap.** Two independent mesh generators put nodes on the same
   circle or the same meridian line to within rounding (1e-11 r̄ on the
   Francis-99 files). Near-equal u values and near-equal m values within
   1e-8 r̄ are made equal (clusters at most 100 times that wide), and a
   node within that distance of a node or an edge of the other side is put
   on it. Without it, edges that cross at angles near zero gave points
   that two overlaps placed differently, and one overlap named a point
   twice (a tangled cell).
4. **Clip.** Each face of one side is clipped against every face of the
   other side that its box meets (Sutherland and Hodgman 1974), both convex
   in the chart. A corner is inside, outside or on a clip edge (three
   states with a tolerance of 1e-11 r̄); a crossing is made only between a
   corner clearly inside and one clearly outside. Every corner of an
   overlap carries a label: a node of either side, or the crossing of a
   named edge of one side with a named edge of the other. Overlaps that
   share a label share the point, so no point is made twice by rounding.
5. **Edge points.** Each label records which mesh edges it lies on. Every
   overlap edge, and every edge of a face that touches the interface, is
   given the points that lie on it in order (no hanging nodes); the
   interior and boundary face lists grow in place.
6. **Pieces.** Overlaps below 1e-12 of the smaller face are dropped (their
   corners merge). The rest become interior faces wound from the first
   side's cell to the second's. The two sides' boundary faces go.

Every cell is then checked as in every export: each edge used twice, once
in each direction, positive volumes, no tangled cell.

## Results (Francis-99 workshop 2, part load, GV 6.72°)

| interface | surface | pieces | largest node move |
|---|---|---|---|
| casing to guide vanes | cylinder r = 0.3822 | 275,303 | 2e-5 m |
| guide vanes to runner | cylinder r = 0.32 | 187,960 | 1.2e-10 m |
| runner to draft tube | cone r 0.041..0.175 | 88,091 | 3.7e-6 m |

22,984,188 cells, 0 open, inverted or tangled, closure 9.2e-14; about 2
minutes and 10 GB on one machine. With the two runner interfaces sliding,
FoehnCraft's `Interface::new` reads the rotor and stator boundaries
(103,200 and 111,360 faces) as one surface of revolution of two straight
pieces in two parts, areas equal within its 1e-8.

## Limits

- Surfaces of revolution with straight meridian pieces only; faces convex
  in the chart (true for the quads and triangles of these meshes).
- Both sides must cover the same band (the uncovered share of a face above
  1e-3 is refused). Partial rings are refused.
- A mutation check found that leaving out the points on overlap edges is
  not caught by the test rings (their faces never meet mid-edge); the
  guard stays for the turbine, where it is needed.

## Sources

- I. E. Sutherland, G. W. Hodgman, *Reentrant polygon clipping*,
  Communications of the ACM 17(1), 32–42, 1974.
- P. E. Farrell, J. R. Maddison, *Conservative interpolation between volume
  meshes by local Galerkin projection*, Computer Methods in Applied
  Mechanics and Engineering 200, 89–100, 2011 (the supermesh: the common
  refinement of two meshes by clipping element pairs found by boxes).
- X. Jiao, M. T. Heath, *Overlaying surface meshes, part I: algorithms*,
  International Journal of Computational Geometry and Applications 14(6),
  379–402, 2004 (common refinement of two surface meshes; labelled
  intersection points shared between neighbouring faces).
- Francis-99 workshop 2 test case: https://www.ntnu.edu/nvks/f99-test-case2

Written from these publications; no code was taken from any of them.
