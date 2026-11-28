# Layer directions: heat method against vertex normals (ALG-16)

Refocus plan step 2c (2026-11-28, assessment recommendation R4). Question:
do layer marching directions from the heat method (Crane, Weischedel &
Wardetzky 2013, *Geodesics in Heat*) give better prism layers than the
current directions?

## The two methods

- **Current (vertex normals, `duct/front.rs::advance`):** angle-weighted
  inward normals per wall sector (Thürmer & Wüthrich 1998); at a sharp
  vertex the direction solves d·n_i = 1 for each sector (a mitre), so every
  face gets exactly the asked layer height. Collisions squeeze the height
  (`squeeze`), and scaffold tetrahedra turned over by the offset make their
  wall vertices yield (`prepare_within`).
- **Heat method (benchmark only, not merged):** one implicit heat step
  u = 1 on the wall faces, t = (m h)^2 with mean scaffold edge h, on the
  scaffold tetrahedra (`fields::Fem`); at every node the volume-weighted
  mean of the normalised -grad u. At a smooth wall vertex (one sector) the
  layers march along it, scaled by 1/(d·n) so the height normal to the wall
  is unchanged; sharp vertices keep their mitre; tilts over 60° keep the
  normal. Tried with m = 1 and m = 3. The heat solve costs 0.04 to 0.8 s.

## Results (cloud, 4 cores; ladder inputs)

Non-orthogonality: angle between the face normal and the line joining the
two cell centroids, over interior faces; layer = faces of layer cells.

| Case | Measure | Normals | Heat m = 1 | Heat m = 3 |
|---|---|---|---|---|
| Elbow (bare STL) | layer non-orth mean / p99 | 11.5° / 40.2° | 14.0° / 43.7° | – |
| Manifold (bare STL, sf 2) | failing cells before the split | 45 | 43 | 43 |
| | layer non-orth mean / p99 | 8.5° / 38.3° | 9.0° / 41.5° | 9.1° / 41.5° |
| 7-tube furnace | failing cells before the split | 5 | 5 | 5 |
| | layer non-orth mean / p99 | 8.7° / 39.4° | 8.9° / 39.9° | 8.9° / 39.9° |
| HX shell side | wall vertices with squeezed layers | 289 | 737 | 739 |
| | scaffold tetrahedra folded by the first offset | 102 | 187 | 187 |
| | dual retries | 0 | 1 | 1 |

All variants end with 0 cells failing the solver rules (the split repairs
them), so the difference is in layer quality and in how much layer height
survives.

## Reading

The heat direction is the inward normal smoothed over a few edge lengths.
On flat and gently curved walls the exact normal is already the best
direction, and smoothing only tilts layers near edges, which costs
orthogonality. In narrow gaps (HX baffles and tube rows) the smoothed
direction leans towards the gap's centre line from both sides, so opposite
fronts meet sooner and more layers are squeezed. The method's strength,
a smooth distance field without medial-axis kinks, matters for the far
field (region proposals, skeletons), not at the first layers.

**Recommendation:** keep the mitred vertex normals; do not add a setting.
Better collision handling in gaps belongs to the squeeze (layer height from
the local gap, the thickness source of the wall remesh), not to the
direction.
