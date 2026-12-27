# Heal: what is broken in a triangle soup

Design note for `mesh_features::heal` (requirements HEAL-01 to HEAL-12,
section 4e of [requirements](../docs/requirements.md)), 2026-12-11. The
MurmelCraft project asked for it in its hand-over of 2026-12-11 (its
PM-14 to PM-20): MurmelCraft shows a Heal panel before "Prepare for
meshing", and both tools must find the same problems with one code.
Test shapes are made up only (the unit box, broken on purpose:
`crates/mesh-features/src/fixtures.rs`, STL files in
`crates/mesh-features/fixtures/heal/`).

## Calls

`heal::check(points, triangles, &HealOptions) -> HealReport` takes the
input as it was read, borrowed: open, non-manifold, unwelded or inward
input is welcome (`Surface::new` refuses non-manifold input). The report
has one list per check; every item carries its number, kind, size, the
cell size it was judged against, a point and a box, its triangles, points
and lines in input numbering, the default repair, the repair a person
took, whether it stops the mesh, a stable code (`HEAL01` to `HEAL13`)
with the numbers that fill its words (`HealItem::words`), and the CAD
face and edge numbers for STEP input. Every call over 200 ms takes a
cancel flag and a progress callback (`Control`). The result is the same
on every platform and for every run (all orders come from sorting, never
from a hash map's iteration order).

## Methods

| Check | Method | Source |
|---|---|---|
| near-equal points | exactly equal points joined by hashing their bits; then a uniform grid of cells of the tolerance, each pair of neighbouring cells looked at once, joined by union-find so a chain of near points is one place | vertex clustering, Rossignac and Borrel 1993 ("Multi-resolution 3D approximations for rendering complex scenes"); union-find, Tarjan 1975 |
| duplicates | the three welded points of every triangle sorted, then the triangles sorted by them | |
| zero area, needles | height under 1e-6 of the longest edge; a needle has an edge under 1e-3 of the cell size; neighbours grouped into one place | |
| borders, non-manifold edges | edge uses sorted by their two points: one use is a border, three or more non-manifold | the half-edge build of Botsch, Kobbelt, Pauly, Alliez and Lévy, *Polygon Mesh Processing* (2010), ch. 2 |
| winding | a breadth-first walk across manifold edges gives every triangle a side; the smaller side of a sheet is the one to flip; a walk that meets itself the other way round is one-sided (no flip helps) | same, ch. 2; Attene, "A lightweight approach to repairing digitized polygon meshes" (Visual Computer 2010), section 3 |
| inward shells | volume sign of every closed, oriented sheet against the parity of the shells around it; a shell is around a point where its winding number there is not 0 (`mesh-query`). Until 2026-12-26 one ray counted the crossings: where it ran into an edge of the body it counted both triangles or none, and a sound cavity was called inward (116 of 200 places in line with an edge) | the nesting rule of the generalized winding number, Jacobson, Kavan and Sorkine-Hornung (SIGGRAPH 2013) |
| holes, open borders | border edges chained; a loop is a hole, a chain that does not close an open border; plane of a loop by Newell's method, its largest distance from it | Newell's method (Sutherland, Sproull and Schumacker 1974) |
| fins | a sheet with a border that hangs on a non-manifold edge | |
| loose pieces | triangles joined by shared welded points; all but the largest are listed, under 1 % of its area removed by default | |
| self-intersections | box pairs from the tree of `mesh-query`, on all threads; the triangle test of Möller ("A fast triangle-triangle intersection test", JGT 1997); coplanar pairs in the plane; neighbours across an edge never count, across a point only when an edge away from it crosses (the exact segment-triangle test); the sides of a needle's plane come from the exact orientation determinant, since its rounded normal points anywhere; closer than 1e-10 of the longest edge is a touch, not a crossing; crossing triangles that touch are one place | |
| almost planar patches | least-squares plane of each patch (Jacobi rotations on the covariance), largest distance between 1e-9 and 1 % of the patch size | |

## Repairs

`mesh_features::repair`: each call returns `Repaired` (the new points and
triangles, `point_from` and `triangle_from`, [`NONE`] for what the repair
made).

| Repair | Method | Source |
|---|---|---|
| weld | the check's clustering; collapsed triangles dropped | |
| remove, remove_fin, remove_pieces, flip | by triangle number | |
| orient_outward | the check's winding walk and nesting rule, applied | Jacobson, Kavan and Sorkine-Hornung 2013 |
| opening, fill_hole (flat) | ear clipping of the loop projected on its Newell plane, then Lawson's flips to a constrained Delaunay cap; the loop turned so the cap is wound like the walls | Lawson 1977; Newell's method |
| fill_hole (smooth) | the flat cap refined by centroid splits where a triangle is larger than the edge lengths around ask (Liepa's density rule, factor sqrt 2), Delaunay flips in 3D (opposite angles), then the new points moved to a thin-plate surface (bi-Laplacian with Liepa's scale-dependent umbrella weights) with the loop and its ring of walls held | Liepa, "Filling holes in meshes", SGP 2003 |
| split_non_manifold | triangles around the edge in angular order; one that runs the edge backward is paired with the next counter-clockwise that runs it forward (the solid between them); every fan around an end point gets its own copy of the point | Guéziec, Taubin, Lazarus and Horn, "Cutting and stitching", IEEE TVCG 2001 |
| flatten | points of the patch projected on its least-squares plane | |
| repair_intersections | maintainer's card of 2026-12-11, "cut first, fill if the cut fails". Cut: crossing segments (Möller's test), their ends shared by every triangle they lie on (neighbours across an edge too), each crossing triangle triangulated again in its plane (points inserted one by one, Lawson's flips, the segments recovered by flips as in Sloan 1993, a check that the parts tile the triangle); then a triangle of a crossing piece is kept when the winding number (`mesh-query`) is 0 just outside it and at least 1 just inside: the union of the solids. The check runs again on the cut; a place that still crosses, has a hole or a non-manifold edge, or whose piece is open or whose triangles overlap in one plane, is removed and filled smoothly instead, and the report says why | Zhou, Grinspun, Zorin and Jacobson, "Mesh arrangements for solid geometry", SIGGRAPH 2016; Sloan, Computers and Structures 47 (1993) |

## Gap width, feature triangles, funnels

`GapWidth` measures along the inward normal of every triangle to the
first facing triangle: the shape diameter function of Shapira, Shamir and
Cohen-Or (Visual Computer 2008) on the fluid side. By default it uses the
one central ray that the gap caps use, and `cap_gaps` now measures with
this same code, so a width map and the caps agree; with `cone_rays` the
paper's cone is used (the median of the facing hits, scaled to the
distance across). `update` refits the tree after points moved and
measures again every triangle within reach of a moved one.

Small features carry their triangles (the walls of a thin gap or wall,
the face of a narrow face). A funnel is a set of triangles narrower than
two local cells that starts within two cells of a seed (the points of the
caps, the kept lines of resolved rings), joined where they touch or face
each other; its length is the longest extent along the directions the
walls' normals hardly spread in (as `cap.rs` finds a groove's axis).
`Cap::wall` names the input triangle the first removed triangle is part of,
the wall whose patch the cap takes in `kofl mesh`.

## Per-zone min size, stored JSON

A `SizeZone` is a ball or a box with its own smallest cell size; the
smallest size at a point is the smallest of `min_size` and of every zone
that holds it, so a zone only lowers it ("allow smaller cells here").
The finder compares a gap's resolving size with the smallest size at the
gap's thinnest place.

`stored.rs` holds the JSON strings of the surface file, once for both
tools: `FeatureSettings` (with the zones), `StoredSmall` (with `cap`, or
`not_capped` and its stable reason) and `HealLog` (one entry per repair:
the `Repair`, the item and kind it fixed, where, points and triangles
before and after, by hand or Auto). Every new field has a default, so a
file written before reads unchanged. The HDF5 layer stays with each tool.

## Speed

`cargo run --release --example heal_bench` on a made-up torus soup of
998,284 triangles (2,994,852 points, three per triangle as in an STL), one
core of the cloud machine, after the speed step of 2026-12-11:

| Call | Cloud core | Target (one iMac core) |
|---|---|---|
| every check but self-intersections | 0.85 to 0.91 s (was 1.10) | under 1 s |
| self-intersections, more | 1.8 s; since 2026-12-26 on all threads, 0.8 s on four | under 3 s |
| weld | 0.37 s (was 0.62) | under 300 ms |
| remove, flip 10 % | under 10 ms | under 300 ms |
| flat fill, hole of 1,000 points | 3 ms | under 200 ms |
| smooth fill, same hole | 0.21 s (was 0.51) | under 200 ms |
| gap width | 2.05 s (was 2.26) | under 2 s |
| gap width after 200 points moved | 0.03 to 0.04 s | under 200 ms |
| `cap_gaps` + `apply_caps` for 20 gaps, `small_features` with caps | not timed on 1 M triangles | 500 ms, 2 s |

What changed: the near-point weld uses cells of 16 tolerances and looks
into a neighbouring cell only when the point lies within the tolerance of
its wall (most points look at one cell; the cells are runs of one sorted
list, no hash map). The smooth fill minimises the scale-dependent
thin-plate energy sum K_v |L(x)_v|^2 (Liepa 2003's umbrella with 1/length
weights) by Jacobi-preconditioned conjugate gradients, all three
coordinates in one sweep over a compressed neighbour list, to a relative
residual of 1e-6; Gauss-Seidel on the umbrella bi-Laplacian needed up to
2000 sweeps. The ray queries of the gap width visit the nearer child box
first and keep their stack on the stack. Intersection repair of two
crossing spheres of 249,000 triangles each: 5.5 s (no target; an explicit
call with progress and cancel).

A lesson from the spheres: two coplanar triangles that share one point
were reported as crossing (the ray test of an edge lying in the other's
plane divides by almost zero). Coplanar pairs are now tested in the
plane, and an edge that ends in the other's plane (within 1e-10 of the
longest edge) touches it and does not cross.

## Defaults: what stops the mesh

Duplicates, winding, inward shells, holes, open borders, non-manifold
edges, fins and self-intersections stop the mesh (each needs a repair or
a person); near points, zero-area triangles, needles, loose pieces and
almost planar patches do not (the default repair or the mesher deals with
them).

## The order of repairs (`Healing`, 2026-12-26)

Both programs repair in one order. **Safe**, what cannot change the shape:
the weld first, because every later check follows edges; duplicates; then
triangles without area; the winding last, when the neighbours are known.
Taking a flat triangle out of a closed surface leaves a slit, so it is not
removed: its longest edge is flipped, and it and its neighbour become two
triangles with area in the neighbour's plane (the treatment of caps in
Botsch and Kobbelt, "A robust procedure to eliminate degenerate faces from
triangle meshes", VMV 2001; no slicing, so a flat triangle whose
neighbours are all flat too can stay, and is counted).

**All** goes on with fins, small loose pieces, holes and last the
crossings, whose cut asks for closed pieces. Between filling holes and
cutting, the winding is not touched: a piece that dips into another one is
judged inward by the nesting rule only because of the crossing.
