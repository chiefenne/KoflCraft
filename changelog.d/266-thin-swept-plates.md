- Added: thin plates of a STEP assembly as swept prisms (MD-24, thin
  swept prisms part 3a). A solid with `"mesher": "thin_prisms"` in
  `domains.regions` that is a plate gets three cells through its
  thickness, a column of prisms over every point of one flat face,
  joined face by face to the cells around it. The table of regions
  (`domain.propose`) says so for plates (`meshed_as: thin_prisms`,
  `summary.swept`), writes the mesher into the list for the settings and
  takes `mesher` per row. The report lists the swept solids
  (`swept_cells`, `scaffold.build.swept_surfaces`). A tube wall is held
  back and a plate the scaffold cannot keep is given back to the
  polyhedral cells, each with the reason; `thin_prisms` for a region of
  an STL is refused.
