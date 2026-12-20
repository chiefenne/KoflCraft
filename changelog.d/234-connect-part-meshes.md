- **Connect ready-made part meshes** (MD-28): `mesh.connect` reads Fluent `.msh` files (ASCII and binary, names and roles as MurmelCraft reads them),
  copies a passage round its axis and welds the copies along the file's periodic face pairs,
  keeps one cell zone per part with `[[mrf]]` tables for rotating parts, and writes the surfaces
  where parts meet as checked pairs of interface patches. The part meshes of a whole turbine
  connect into one mesh of tens of millions of cells. New reader `mesh_io::fluent`, new
  `HandoffMesh::from_faces` for meshes that already list their faces.
