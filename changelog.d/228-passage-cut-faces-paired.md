- `patch.propose` pairs the cut faces of one passage of a vaned wheel by
  itself (BC-03, BC-04, requirements v1.42): two plane faces that do not
  meet (the hub between them) are told from the ends of a bent duct by a
  wall inside the part that touches neither and joins two of the faces
  that end on both (the vane, from hub to shroud), and are proposed as
  `periodic_1` and `periodic_2`, a periodic pair turned about the axis;
  `proposal.sector.paired` and the note in `next` say so. From the bare
  surface of the made-up vaned wheel passage only the inlet and the
  outlet are left to the engineer: `--plan` blocks it, `--confirm` writes
  the passage (2,464 cells) or, with `output.full_part`, the wheel of
  eight (19,712 cells), and FoehnCraft solves both, steady and laminar
  with an inflow that turns about the axis, to the same flow within
  5e-8. Design note step 1c part 9.
