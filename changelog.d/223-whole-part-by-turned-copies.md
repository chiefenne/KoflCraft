- The whole part from a periodic sector (BS-26, requirements v1.37).
  With `{"output": {"full_part": true}}` in the settings, `kofl mesh
  PLAN/blocks.json MESH --confirm` writes a sector whose cut faces are a
  periodic pair turned by 360°/n as the whole part: n turned copies of the
  sector's mesh, the second cut face of each welded node for node to the
  first of the next, so the cut faces become inner faces and every copy
  repeats exactly. The report gives `full_part` (copies, turn, axis,
  cells). A translated pair, a topology with no pair or several, a turn
  that does not divide the full turn, non-conformal interfaces and
  `output.gmsh` are refused with the reason, and so is the key on a
  surface. Design note step 1c part 4.
