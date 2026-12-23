- `kofl mesh part.step out` meshes a STEP assembly (M5b step 2c): a file
  with two or more solids is read as its joined bodies. Every solid is a
  `solid` zone named after its body, every space the solids and caps close
  a `fluid` zone; the contacts are meshed once and shared by the cells of
  both sides; each cap is a boundary patch with the role its name says and
  the outside of every solid a wall patch `<body>_wall`. No `domains`
  settings are needed. Verified on assemblies of boxes so far.
- Fixed: where three regions meet along a line, the weld of the contacts
  left two of the three copies of a point apart, and the hand-off refused
  the mesh.
