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
| inward shells | volume sign of every closed, oriented sheet against the parity of the shells around it, by one ray through the others | the nesting rule of the generalized winding number, Jacobson, Kavan and Sorkine-Hornung (SIGGRAPH 2013) |
| holes, open borders | border edges chained; a loop is a hole, a chain that does not close an open border; plane of a loop by Newell's method, its largest distance from it | Newell's method (Sutherland, Sproull and Schumacker 1974) |
| fins | a sheet with a border that hangs on a non-manifold edge | |
| loose pieces | triangles joined by shared welded points; all but the largest are listed, under 1 % of its area removed by default | |
| self-intersections | box pairs from a bounding-volume tree; the triangle test of Möller ("A fast triangle-triangle intersection test", JGT 1997); coplanar pairs in the plane; neighbours across an edge never count, across a point only when an edge away from it crosses; crossing triangles that touch are one place | |
| almost planar patches | least-squares plane of each patch (Jacobi rotations on the covariance), largest distance between 1e-9 and 1 % of the patch size | |

## Speed

`cargo run --release --example heal_bench` on a made-up torus soup of
998,284 triangles (2,994,852 points, three per triangle as in an STL), one
core of the cloud machine: every check except self-intersections 1.10 s
(weld 0.58 s, duplicates 0.23 s, edges 0.17 s), self-intersections 1.53 s
more. The hand-over's targets are under 1 s and under 3 s on one core of
the maintainer's iMac.

## Defaults: what stops the mesh

Duplicates, winding, inward shells, holes, open borders, non-manifold
edges, fins and self-intersections stop the mesh (each needs a repair or
a person); near points, zero-area triangles, needles, loose pieces and
almost planar patches do not (the default repair or the mesher deals with
them).
