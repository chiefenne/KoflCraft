# Smooth layer directions beside concave edges (BL-12, ALG-16)

2026-12-30. Question: BL-12 asks for marching directions and thickness
limits of the wall layers that come from smooth fields, not from face
normals alone. An earlier trial smoothed the directions everywhere and made
the layers worse ([heat-layer-directions.md](heat-layer-directions.md)).
Where does a smooth field help?

## What goes wrong with the wall normals

Along a concave edge the layers move on the mitre: at 90 degrees one layer
height away from each wall, so they slide one height along the other wall.
One wall point beside the edge moves along the wall normal and does not
slide at all. As soon as the layer stack is higher than the wall edge is
long, the mitre passes its neighbour, the fronts collide, and the squeeze
lowers the whole neighbourhood of the edge.

## The method

At a sharp wall vertex the mitre stays. Its slide (the part of the mitre in
the plane of each wall) is spread over the walls beside it by one implicit
step of the heat flow of a tangent vector field,

    (M + r^2 L) s = 0,  s given at the sharp vertices,

with cotangent weights L and vertex areas M. This is the first step of the
vector heat method (Sharp, Soliman & Crane 2019, *The Vector Heat Method*,
ACM TOG 38(3), https://doi.org/10.1145/3243651), written from the paper.
Beside a straight edge the solution is exp(-x / r), which a unit test holds
to 0.01. The slide has no part along the wall normal, so every layer keeps
its height; only slides towards the wall (concave edges) are spread. Away
from concave edges the direction is the exact wall normal, bit for bit.
Code: `duct/growth.rs`, called by `duct/front.rs::advance`.

The thickness limits stay as they are: 30 % of the largest ball that fits
in front of the wall (the shrinking ball of Ma, Bae & Choi 2012, exact on
the triangles, [thin-gaps.md](thin-gaps.md)), and at most 0.3 height per
length along the wall. That field looks at the opposite wall, not at the
face normals alone.

## Reach, and concave edges only

Share: mean over the wall area of the layer height kept. Above 70: faces
between two layer cells of one row that are more than 70 degrees
non-orthogonal. Six layers (0.01, growth 1.3) on the tee and six (0.008) on
the elbow and the furnace; "very thick": eight layers.

| Case | Measure | Wall normals | r = 1 stack | **r = 1.5** | r = 2 | r = 4 | r = 2, convex too |
|---|---|---|---|---|---|---|---|
| Tee | share | 0.803 | 0.982 | **0.982** | 0.982 | 0.968 | 0.982 |
| | above 70 | 63 | 20 | **14** | 16 | 11 | 16 |
| | mean angle | 13.4 | 15.8 | **17.2** | 18.2 | 19.7 | 18.4 |
| Tee, very thick | share | 0.463 | 0.894 | **0.903** | 0.893 | 0.888 | 0.893 |
| | above 70 | 86 | 107 | **32** | 25 | 24 | 23 |
| Elbow | share | 0.839 | 0.980 | **0.983** | 0.983 | 0.983 | 0.983 |
| | above 70 | 54 | 25 | **21** | 22 | 25 | 17 |
| Furnace | share | 0.895 | 0.928 | **0.928** | 0.928 | 0.928 | 0.906 |
| | above 70 | 63 | 24 | **24** | 24 | 24 | 34 |
| Furnace, very thick | share | 0.613 | 0.683 | **0.685** | 0.693 | 0.692 | 0.685 |
| | above 70 | 97 | 115 | **115** | 115 | 115 | 80 |

A reach of 1.5 layer stacks has the coverage of the longer ones with a
smaller mean angle. Spreading the slide of convex edges as well costs
coverage on the furnace: there the columns fan out and never meet.

## Large parts (r = 1.5)

| Case | Cells | Share | Squeezed wall points | Above 70 | Worst | Mean angle | Rebuilds |
|---|---|---|---|---|---|---|---|
| Heat exchanger, 3 layers, before | 173,747 | 0.9986 | 258 | 71 | 82.6 | 8.5 | 1 |
| now | 172,789 | 0.9992 | 173 | 49 | 79.6 | 8.8 | 0 |
| Heat exchanger, 5 layers, before | 300,902 | 0.897 | 13,125 | 432 | 86.3 | 10.7 | 1 |
| now | 276,715 | 0.932 | 8,607 | 171 | 82.4 | 11.1 | 0 |
| Cooling jacket (thin), before | 446,759 | 0.967 | 24,877 | 408 | 85.7 | 13.0 | 1 |
| now | 437,660 | 0.975 | 16,124 | 49 | 87.6 | 13.8 | 0 |
| Manifold, 3 thin layers, before | 142,128 | 1 | 0 | 0 | 63.1 | 10.2 | 0 |
| now | 142,128 | 1 | 0 | 0 | 63.0 | 10.2 | 0 |
| Manifold, 6 thick layers, before | 230,866 | 0.988 | 545 | 79 | 85.2 | 11.2 | 0 |
| now | 229,036 | 1 | 0 | 3 | 73.8 | 11.4 | 0 |
| Quick start junction, 7 layers | 136,822 | 1 | 0 | 0 | 54.6 | 6.0 | 0 |

The junction has a rounded edge and no sharp concave one: its directions do
not change. Every mesh of both tables passes the solver rules.

## What it costs

- The mean angle rises by up to 7 degrees on the small, corner-dominated
  parts and by less than 1 degree on the large ones: the layers that
  were squeezed flat before are now full and lean towards the corner.
- The very thick furnace layers have more faces above 70 degrees (97 to
  115), with 7 % more height kept. On the jacket the single worst face went
  from 85.7 to 87.6 degrees.

## Tried and left out: smoothed shares

Smoothing the shares of the height the same way, (M + r^2 L) t = M s and
never above s, with r = 0.5 stacks: heat exchanger with five layers 171 to
135 faces above 70, jacket 49 to 77, and 0 to 1 % less layer height. With
r = 1 and 2 the very thick layers lose 4 to 16 % of their height. No clear
gain, so the limits keep the plain rate rule.

## Not covered

- On the rim of a patch without layers (a symmetry plane, `none_on`) and of
  an opening the rim row does not take the slide.
- Smooth concave walls (a fillet finer than the layers are high) have no
  sharp vertex, so nothing slides there; the exact normals converge as
  before.

## Patents (LIC-08)

US 12,094,059 B1 (*Anisotropic polyhedra boundary layer adaptation method*,
Ansys Inc., filed 2021-06-22, listed as active until 2042-04-14) was listed
for assessment before BL-12 work. The build machine could not reach it while
the work was done; its claims were read on 2026-12-30, after the method was
finished, at <https://patents.google.com/patent/US12094059B1/en>.

- What it claims: refining a mesh that already exists. All independent claims
  take a polyhedral cell as a parent in a cell hierarchy, add mid-edge nodes
  along the wall normal or along the wall, and split it into child cells, level
  by level.
- What BL-12 does: it chooses the direction in which new layers grow from the
  wall. No cell is split and there is no cell hierarchy. The text does not
  mention marching directions, concave corners or smoothing.
- Where it would matter: a later feature that splits finished layer cells to
  follow a solution. Read the claims again before such work starts.

This is a technical reading by the developers, not legal advice. The LIC-08
assessment before commercial distribution stays open.
