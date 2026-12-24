- **A STEP assembly is held to its exact CAD faces.** The areas and the
  volume `kofl mesh` checks an assembly against were those of its own
  start mesh; they are now measured on the CAD faces of its outer
  boundary, and the wall is meshed again at a finer tolerance where it
  misses them. Small round ports (caps of 6 and 7 mm radius) pass the
  default 0.2 % without a looser `advanced.max_relative_geometry_error`.
- **Swept prisms: a column is cut where it would tangle.** A column of
  prisms over a point whose triangles leave a corner turned in (a tube
  wall), or beside a neighbour whose cell would meet it in two places, is
  cut from the point into sectors; before, such a tube ended the run with
  tangled cells, "cells fail the solver rules after the edit" or "share
  faces that do not merge into one polygon". The report of a swept solid
  says so in `columns_cut` and `cells_from_cuts`. The collar on a shaft,
  the sleeve round a shaft and the tube in a block of
  `test-fixtures/step-assemblies` are swept with the default settings.
