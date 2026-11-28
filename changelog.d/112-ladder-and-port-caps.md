- **Regression ladder.** `cargo xtask ladder` runs the flagship meshes
  (bare elbow STL, Manifold, 7-tube furnace, heat exchanger shell side,
  three-element airfoil, wedge split) from `tests/ladder/ladder.toml`, each
  with a time and a peak-memory budget and an expected cell band. Every pull
  request runs it in its own CI job; the table of results is on the job's
  summary page.
- **Ports meshed in their own plane.** Planar port caps get a constrained
  Delaunay mesh at the rim size before the wall remesh, with the wall split
  along the rim to match. The bare elbow STL, whose square ports are two
  triangles each, now meshes automatically in about 3 s (14,771 valid cells)
  instead of running out of memory after 12 minutes. Caps whose rims already fit
  (tube ends) stay as they were.
