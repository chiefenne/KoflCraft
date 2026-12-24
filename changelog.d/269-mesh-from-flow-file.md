- Added: `kofl mesh part.flow.toml` builds fluids and solids in one mesh
  from the table of regions in the flow space file (MD-06, MD-26). Every
  `[[solid]]` row has a line `meshed`: `true` makes the part a cell zone
  of the same mesh as the fluids, with the kind, the material and the
  mesher of its row (`thin_prisms` as swept prisms); `false` leaves it
  out, and its faces are walls of the fluid. All spaces of the file are
  meshed then, openings keep their names and roles. `kofl flow propose`
  writes `meshed = false`; `--solids` (`solids: true` of `flow.propose`)
  switches all rows on. This is the way for a CAD assembly without caps
  over its openings; the table can be edited in the file or in
  MurmelCraft. Heat exchanger of the fixtures with open nozzles, all 13
  parts: 15 cell zones, valid in FoehnCraft.
- Changed: the flow space file is version 1.3 (new key `meshed`). Files
  of 1.0 to 1.2 are read and mesh the fluid alone, as before.
- Changed: a body of a STEP assembly that touches nothing (a block that
  floats in a tank) is found in the space it lies in. It is a region
  inside the fluid, or with `meshed = false` a hole in it; before it was
  refused as a body that touches no space.
- Refused for now, with the names: a closed gap between two parts that
  are both meshed, and regions that touch nowhere because every part
  between them is left out.
