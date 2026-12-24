- Added: thin tube walls of a STEP assembly as swept prisms (MD-24, thin
  swept prisms part 3b). A tube wall with `"mesher": "thin_prisms"` in
  `domains.regions` gets three cells through its wall, a column of
  prisms over every point of its outside down to the bore, joined face
  by face to the cells around it. The tetrahedral scaffold keeps the
  two ends of a swept solid alike while it recovers the surface: it
  turns an edge and its image together, splits what is left on both
  ends at once and lets a solid go to the polyhedral cells when that
  needs too many points (report: `scaffold.build.mirrored_splits`,
  `mirrored_flips`, `turned_ties`). The table of regions
  (`domain.propose`) now says `meshed_as: thin_prisms` for tube walls
  too. Heat exchanger of the fixtures: all seven tube walls and five
  plates swept, 407,729 cells, valid in FoehnCraft.
- Changed: a cell beside a swept solid is checked with its wall faces
  joined into one polygon, as the mesh file holds them. A thin first
  layer cell on a curved bore could pass the mesher's check and be
  tangled in the file.
- Known cost: the fluid inside a swept tube gets the mesh of the tube's
  outside on its wall, pressed together. On the heat exchanger 3.7 % of
  the water cells have a face above 70 degrees, against 1.4 % with
  polyhedral cells in the tube walls. `"mesher": "polyhedral"` for the
  tubes keeps the old mesh there.
