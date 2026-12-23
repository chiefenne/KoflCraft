- The shell and tube heat exchanger of the fixtures meshes end to end from
  its STEP file (M5b step 3): 13 solids, water and air as 15 zones with 63
  shared contacts, 576,852 cells at 5.5 mm, and FoehnCraft reads the mesh
  as valid (recipe 253).
- `domains.regions` in the settings gives a body or space of a STEP
  assembly its kind and material by name (`tube_*` for every tube; the
  exact name before a pattern, a longer pattern before a shorter one). A
  body made a fluid grows wall layers. `settings.json` of a run lists
  every region with its kind and material. `domains` is no longer refused
  with an assembly; `point` and `contacts` are.
- Fixed: the curved outside of a solid without layers stopped the build
  ("may bend gently but not fold"). A closed piece of wall that never
  moves in the layer build is left out of that check.
- The surface mesh of an assembly is made again at a smaller tolerance
  (as the wall of one body is) when its outer boundary misses the volume
  or a patch area of the start mesh by more than
  `advanced.max_relative_geometry_error`.
