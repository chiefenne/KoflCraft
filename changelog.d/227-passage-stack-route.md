- `kofl mesh --mesher block --plan` blocks one passage of a vaned wheel
  whole (BS-24, BS-26, requirements v1.41): a part whose patch map pairs
  its two cut faces by a turn, with an inlet, an outlet and a vane from
  hub to shroud, is read as a blade passage (the turn gives the axis and
  the pitch, the walls along the first cut face the meridians of hub and
  shroud, the wall clear of both cut faces the vane) and stacked from hub
  to shroud with the algorithm of #226; the cut faces keep the pair. The
  made-up vaned wheel passage from its bare surface: 16 blocks, 2,464
  cells, gate good, faces leaning at most 22.8°; `--confirm` grids it and
  FoehnCraft's reader reads it with the same angle. Design note step 1c
  part 8.
