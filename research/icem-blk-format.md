# ICEM CFD blocking files (`.blk`): layout read from sample files

Status: 2026-12-19, for `icem.import` (BS-37). ICEM CFD publishes no
description of its `.blk` blocking file. The maintainer chose on a decision
card (2026-12-19) to read the layout from their own files only: the
blockings of a turbine (draft tube, runner blade passage, runner cone,
distributor at three loads), all written by ICEM CFD
14.0 as text with CRLF line ends. No ICEM CFD program, code or library was
used. Those files are not in the repository; the unit tests use a made-up
blocking in the same layout. Every rule below names its evidence; a rule
marked **guess** is not confirmed by the files.

Public sources used for the meaning of the bunching numbers: the ICEM CFD
help pages "Bunching Laws" (BiGeometric is the default law; Spacing, Ratio
per end) and scripts posted on CFD Online with
`ic_hex_set_mesh a b n N h1 … h2 … r1 … r2 … lmax …`.

## Sections used

| Section | Layout | Evidence |
|---|---|---|
| first line | `# blocking file written by ICEM CFD - version 14.0` | all 6 files |
| `SURFACE_PARAMS n { name … }` | the surfaces, numbered from 0 in this order | node `- 10:u,v` on the draft tube's inlet lies on the 11th surface entry, whose `.tin` family is the tube's inlet family; `- 16:` on another entry, the outlet family |
| `FAMILIES { name 1 }` | family names, numbered **from 1** | draft tube: the 30 blocks of family number 4 are the flow (`FLUID` is the 4th name); the file name's 3.64M matches their 3.57M cells |
| `PREPOINTS n internal_ids { k x y z name }` | prescribed points, numbered from 0 | names match the `.tin`'s `prescribed_point … name` |
| `COMPOSITE_CURVES n { id k … name { members } }` | composite curves by id with their member curves | member names match the `.tin`'s `define_curve … name` |
| `GRID d n { coordinate count }` | the index planes of index direction `d`; `count` = nodes of the interval that starts at the plane | `CONSTRAINTS` lists `+ d:k >= count−1` for the same intervals (draft tube: `0:1 >= 83` with count 84) |
| `NODES { x y z type entity id x 0 { i j k [d:o] } [- …] }` | the block vertices; `type` 0 on a point (`entity` = point number), 1 on a curve (`entity` = composite curve id), 2 on a surface (surface number after `-`), 3 free | the inlet ring's vertices are type 0 on points named `pnt.161`…; type 2 vertices carry `- s:u,v` |
| `SUPERBLOCKS { { id n1 n2 n3 family d:k:o … { vertices } … } }` | a block of `n1×n2×n3` vertices; each `d:k:o` an interval `k` of direction `d`, consecutive entries of one direction forming one local axis; vertices listed first axis fastest; family −1 a dead block | a 2×2×2 block `{ 0 16 4 20 1 17 5 21 }` lists vertices with indices (0,0,0) (1,0,0) (0,1,0) (1,1,0) (0,0,1) …; a 7×2×2 block lists 28 vertices over `0:1:0 … 0:6:0` |
| `EDGE_RATIOS node_nums { a b sp1 r1 sp2 r2 c7 c8 max }` | bunching of the edge `a`–`b`: first cell and ratio at `a`, at `b`, two numbers not understood, largest cell | O-grid radial edges `0.32 1.5 0 2 … 5`: a wall cell 0.32 mm at the outer vertex growing by 1.5 up to 5 mm; sp = 0 with r = 2 everywhere else (free end, ICEM's default ratio) |
| `EDGE_RATIOS` row `a b spline n` + `n` rows `f flag` | an edge with ICEM's spline law and a table | 60 runner edges, all with the same 6 rows |
| `DEFAULT_BUNCHING_LAW default 2` | edges without a law name use the default law (BiGeometric) | no row names another law besides `spline` |

Units: none in the file; the sample files are in millimetres.

## Not understood (reported, not used)

- `c7` (0 in every row read) and `c8` (0 or 1); **guess**: a lock flag.
- The table of a spline edge (6 increasing numbers in 0..1, each with 0 or
  1). Imported with even cells (maintainer's card: growth for now).
- The third number `o` of `d:k:o` (0 or 1 for the O-grid direction 3 in the
  draft tube); **guess**: which side of an O-grid. Not needed: the vertex
  list fixes the block.
- `SUPERFACES`, `EDGE_CURVES` (edge to curve associations), `SHARED_WALLS`,
  `MATERIALS`: not read; the edges are imported straight.

## Patch families

A boundary face of the live blocks takes a family from its four vertices:
a vertex on a surface votes for that surface's family; when no vertex lies
on a surface, a vertex on a curve votes for its member curves' families and
one on a point for the point's family, counting only families that hold a
surface (the `POINTS` family names no patch). The family with most votes
wins; a tie goes to the family of most surfaces and is counted in the
report. On the draft tube this gives inlet 5, outlet 5 and wall 24 faces,
10 from surface vertices and 24 from curves and points, none by the tie.

## Found on the cone, blade and distributor files (2026-12-20)

| Observation | Evidence | Handling |
|---|---|---|
| The entity field of a node on a surface can be negative (`-1`, `-2`) | the runner and distributor files | ignored on surfaces; the surface comes from the `- s:u,v` suffix |
| Some surface nodes have no `- s:u,v` suffix | distributor | the node votes for no surface |
| The intervals of a superblock are listed axis after axis, `n-1` for an axis of `n` vertices; their direction numbers differ within one axis (`10:5 1:14`); blank lines are not reliable | blade, distributor | read by count |
| A block can carry a second `{ … }` list after its vertex list (a number per interval; meaning unknown) | blade block 15, distributor block 54 | skipped |
| A spacing of `1e+010` means "not set" (as for the largest cell) | cone | first or last cell of 1e9 or more is not a cell |
| A superblock lists vertices that `NODES` does not (blade: 41 % of the listed vertices of live superblocks, distributor: 68 %) | blade, distributor | **guess:** these are the vertices of split blocks; each is placed as below (Split vertices); counted as `vertices_placed_by_interpolation` |

With straight edges, the corner test of `block.check` fails for many blocks of the blade (about 500 issues of 525 blocks) and the
distributor: the blocks wrap around curved parts. `icem.import` still writes the topology and reports the failed check.

## Edge curves (2026-12-20)

| Record | Layout | Evidence |
|---|---|---|
| `EDGE_CURVES no_interpolate node_nums { a b 0 { 1 id 0 1 } … }` | the edge `a`–`b` follows the composite curve `id`; the numbers `0 1` are the same on every edge read (**guess:** the edge's own range, not a range on the curve) | blade: ids 920, 692, 117; every id is a composite curve of `COMPOSITE_CURVES` |
| `.tin` `define_curve … name N` + `bspline` | `n,order,rational`; `n + order` knots; `n` control points `x,y,z[,w]` | one curve of 66 points, order 4 |
| `.tin` `define_curve … name N` + `unstruct_curve n_points P n_edges E` | `P` points then `E` lines `i j`; read as a polyline in the order its edges join the points (as listed when they are not one chain) | a vane curve of the distributor |

The import cuts the piece of the composite curve between the points nearest to the edge's two
vertices (the short way round for a closed curve) and writes it as a spline edge with 7 points.
It does so only when both vertices lie within a tenth of the chord of the curve and the piece
bends away from the chord by more than 1e-3 of its length. A piece longer than twice its
chord, or one that turns back, is refused. Edges without a curve stay straight.
Result: blade 418 and distributor 666 edges on curves; blocks failing the corner test of
`block.check` fell from 526 to 89 (blade) and from 621 to 294 (distributor).

## Split vertices (2026-12-20)

A vertex that a superblock lists but `NODES` does not is placed along its lattice line, between
the nearest positioned vertices on both sides, at the fraction of the index space (`GRID`
coordinates) between them. In this order:

- when both edges on the line follow one curve: at that fraction of the curve's arc length;
- else with the offset from the chord that the nearest parallel line of listed vertices has,
  turned and scaled onto this chord; next to a line end, the template's distance from that end,
  not scaled;
- what no line reaches: the trilinear map (or relaxation) of its superblock.

A vertex on an edge that follows a curve then goes onto the curve, and a vertex on the boundary
onto the nearest `.tin` surface (`bspline`, trims not applied), within half its shortest block
edge; counted as `placed_vertices_on_surfaces`. All of this is **guessed** from the files, not
documented by ICEM.

## Recheck of the released import (2026-12-30)

Both large sample blockings again with the released KoflCraft 1.1.1, millimetres to metres:

| | Blade passage | Distributor (design load) |
|---|---:|---:|
| Blocks | 525 | 3,102 |
| Cells | 5.64 million | 3.44 million |
| Cells by the file name | 5.85 million | 3.60 million |
| Blocks failing the corner test | 36 | 12 |
| Vertices placed by a guess | 690 of 1,200 | 3,607 of 4,958 |
| Boundary faces without a clear family | 574 | 1,630 |
| Boundary faces in no patch | 108 | 44 |

The numbers of failing blocks are those of the last commit of 2026-12-20, so nothing got lost on
the way into the release. Neither blocking can be meshed as it comes over: `kofl mesh` refuses
both (`BLOCK001`). The cell counts are 4 % below the names of the files; why is not known.
