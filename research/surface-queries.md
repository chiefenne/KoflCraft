# Geometry queries on triangle surfaces (`mesh-query`)

GQ-01 to GQ-06 of [the requirements](../docs/requirements.md), 2026-12-26.

## Why one crate

The same broken STL was judged differently by the three programs: a cavity
wound the wrong way was clean for FoehnCraft and stopped KoflCraft, points a
millionth apart were a hole for one and one point for the other, and
MurmelCraft did not see crossing triangles. Each had an STL reader, a search
tree and an inside test of its own. The parts all three need now live here.

The code was written for FoehnCraft's immersed bodies and geometry queries
(2026-11), from the papers below, by the same maintainer under the same MIT
licence, and moved here with its accuracy tests. What changed on the way: no
dependency on a thread pool, a mesh or a numeric library; one STL reader that
takes what the readers of FoehnCraft and KoflCraft took; the orientation test
of points in one coordinate plane without the exact path.

## Methods

| Query | Method | Source |
|---|---|---|
| orientation signs | floating-point filter, then exact expansion arithmetic | Shewchuk, "Adaptive precision floating-point arithmetic and fast robust geometric predicates", DCG 18 (1997) |
| tree | top-down, surface-area heuristic over 16 bins, at most 4 items in a leaf | MacDonald and Booth 1990; Wald 2007 |
| nearest point | depth first, nearer child first; the regions of a triangle; ties go to the smallest number | Ericson, *Real-Time Collision Detection* (2005), 5.1.5 |
| segment and ray | five signed volumes by the exact orientation, box test with a rounding margin | O'Rourke 1998, 7.3; Segura and Feito 2001; Ize, JCGT 2(2), 2013 |
| triangle pairs | the exact segment test of each edge, exact 2D tests in a common plane | as above |
| height over a plane | the rounded normal; for a triangle thinner than 1e-4 the exact determinant | |
| inside | generalised winding number, a far-field expansion of three terms for nodes farther than twice their radius | Jacobson, Kavan and Sorkine-Hornung, SIGGRAPH 2013; Barill, Dickson, Schmidt, Levin and Jacobson, SIGGRAPH 2018; solid angle of Van Oosterom and Strackee 1983 |
| signed distance | nearest point, sign from the winding number | |

## Same bits as FoehnCraft

20,000 random points around each surface: signed distance, winding number and
the crossings of 10,000 segments, FoehnCraft `749f759` against `mesh-query`,
release builds on the four cores of the cloud machine.

| Surface | Triangles | Values with other bits | Build, FoehnCraft / here |
|---|---|---|---|
| broken body | 25,443 | 0 | 26 / 28 ms |
| the same, healed | 22,588 | 0 | 21 / 22 ms |
| made-up, clean | 95,400 | 0 | 72 / 81 ms |
| made-up, clean | 1,006,200 | 0 | 1.00 / 0.96 s |

## What it does for the checks

- The eleven made-up broken files give the same report and the same repaired
  file byte for byte as before. The broken body differs in the last digit of
  one length.
- A cavity in line with an edge of the body is judged right at 200 of 200
  places; the ray count before was wrong at 116.
- All checks on the clean surface of 1,006,200 triangles: 2.5 s before, 1.5 s
  now (`mesh_features::check`, crossings on four threads instead of one).

## Exact, and still with a tolerance

Two triangles that touch are not a defect for the mesher, and points moved by
a repair are rounded, so a test without any tolerance finds crossings 1e-17
deep in every mended file. `heal.check` therefore decides the sides exactly
where rounding could be wrong (needles) and still calls less than 1e-10 of the
longest edge a touch. `mesh_query::meet` has no tolerance and counts a touch;
FoehnCraft's surface check asks that question.
