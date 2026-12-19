- **Take over an ICEM CFD blocking** (BS-37): the new tool `icem.import`
  reads an ICEM CFD text blocking (`.blk`), with its geometry file (`.tin`)
  for the patch names, into a block topology: vertices, live blocks, node
  counts, edge spacings as `growth` laws and one patch per family. Edges
  stay straight (no projection onto the geometry yet) and spline bunching
  is read as a growth law and reported. The file layout was inferred from
  sample files; `research/icem-blk-format.md` gives the rules and evidence.
