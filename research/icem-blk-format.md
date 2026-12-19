# ICEM CFD blocking files (`.blk`): layout read from sample files

Status: 2026-12-19, for `icem.import` (BS-37). ICEM CFD publishes no
description of its `.blk` blocking file. The maintainer chose on a decision
card (2026-12-19) to read the layout from their own files only: the
blockings of the Francis-99 workshop geometry (draft tube, runner blade
passage, runner cone, distributor at three loads), all written by ICEM CFD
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
| `SURFACE_PARAMS n { name … }` | the surfaces, numbered from 0 in this order | node `- 10:u,v` on the draft tube's inlet lies on the 11th entry `srf.84.S1`, whose `.tin` family is `DT_INLET`; `- 16:` on `srf.02`, family `DT_OUTLET` |
| `FAMILIES { name 1 }` | family names, numbered **from 1** | draft tube: the 30 blocks of family number 4 are the flow (`FLUID` is the 4th name); the file name's 3.64M matches their 3.57M cells |
| `PREPOINTS n internal_ids { k x y z name }` | prescribed points, numbered from 0 | names match the `.tin`'s `prescribed_point … name` |
| `COMPOSITE_CURVES n { id k … name { members } }` | composite curves by id with their member curves | member names match the `.tin`'s `define_curve … name` |
| `GRID d n { coordinate count }` | the index planes of index direction `d`; `count` = nodes of the interval that starts at the plane | `CONSTRAINTS` lists `+ d:k >= count−1` for the same intervals (draft tube: `0:1 >= 83` with count 84) |
| `NODES { x y z type entity id x 0 { i j k [d:o] } [- …] }` | the block vertices; `type` 0 on a point (`entity` = point number), 1 on a curve (`entity` = composite curve id), 2 on a surface (surface number after `-`), 3 free | the inlet ring's vertices are type 0 on points named `pnt.161`…; type 2 vertices carry `- s:u,v` |
| `SUPERBLOCKS { { id n1 n2 n3 family d:k:o … { vertices } … } }` | a block of `n1×n2×n3` vertices; each `d:k:o` an interval `k` of direction `d`, consecutive entries of one direction forming one local axis; vertices listed first axis fastest; family −1 a dead block | a 2×2×2 block `{ 0 16 4 20 1 17 5 21 }` lists vertices with indices (0,0,0) (1,0,0) (0,1,0) (1,1,0) (0,0,1) …; a 7×2×2 block lists 28 vertices over `0:1:0 … 0:6:0` |
| `EDGE_RATIOS node_nums { a b sp1 r1 sp2 r2 c7 c8 max }` | bunching of the edge `a`–`b`: first cell and ratio at `a`, at `b`, two numbers not understood, largest cell | O-grid radial edges `0.32 1.5 0 2 … 5`: a wall cell 0.32 mm at the outer vertex growing by 1.5 up to 5 mm; sp = 0 with r = 2 everywhere else (free end, ICEM's default ratio) |
| `EDGE_RATIOS` row `a b spline n` + `n` rows `f flag` | an edge with ICEM's spline law and a table | 60 runner edges, all with the same 6 rows |
| `DEFAULT_BUNCHING_LAW default 2` | edges without a law name use the default law (BiGeometric) | no row names another law besides `spline` |

Units: none in the file; the Francis-99 files are in millimetres.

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
