- **An STL is in millimetres, its mesh in metres.** `kofl mesh` takes the
  numbers of an STL as millimetres and writes the mesh for FoehnCraft in
  metres, so a case needs no `scale` any more. `--units` or `units` in the
  settings say `cm`, `m` or `in`; a STEP file says its unit itself, and a
  surface file may (`length_unit`). The lengths of the settings are in the
  unit of the geometry. The result names the unit and the size of the part
  in metres ([docs/mesh.md](docs/mesh.md#units)).
- **Existing cases keep theirs.** Settings files with `"format_version": 1`
  and no `units` mesh in the numbers of the STL as before. New settings are
  version 2. An STL in metres that is meshed without a settings file, or
  with one that says no version, needs `--units m` from now on.
- Proposed blocks say the unit of their STL (block topology 1.4), and
  `bc.skeleton` writes the motion of a periodic pair in metres.
