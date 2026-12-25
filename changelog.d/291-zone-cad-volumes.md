- **Every zone of a STEP assembly is held to the volume of its body.**
  `kofl mesh` checked the mesh of an assembly against the exact CAD
  faces of its outer boundary only, so a small round part inside the
  others could miss its volume unseen (a pin of 5 mm radius in a block:
  0.37 % small). Now the surface is meshed finer where the cells of a
  zone would miss `advanced.max_relative_geometry_error` (0.2 %), the
  finished mesh is checked zone by zone, and `mesh-evidence.json` gives
  every zone its `cad_volume` and the difference `volume_error`. The
  report names the zone that asked for the finer surface
  (`scaffold.build.wall_tolerance`). Assemblies with small round parts
  get more cells (the pin's: 4,565 in place of 2,225).
- **A cap that cannot get better no longer keeps the others off.** Where
  the surface of an assembly is meshed again for a patch area, a miss
  that the finer surface does not shrink (a small round cap that keeps
  its rim points) is left out from then on. Before, it ended the tries
  for every patch: the outlet cap of the valve fixture stayed 0.35 %
  small, and is within the limit now (64,227 cells in place of 47,822).
