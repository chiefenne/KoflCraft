- `--plan` blocks a passage of a radial wheel, its hub and shroud curved
  from along the axis to outward and its outlet on the rim (BS-24, BS-26,
  BS-32). `patch.propose` offers the rim, a piece of a cylinder that the
  vane does not stand on, as the opening `opening_1` beside the inlet, so
  from the bare surface only the inlet and the outlet are named. The
  stack reads the vane's sections at the hub and at the shroud just
  inside the vane's rims (a faceted curved wall lies off the meridian the
  span share is measured from), and the proposal moves the points of the
  wall faces' curved edges onto the wall with their vertices. The ring's
  corners beside the nose and the tail now stand 45° from the nose's
  direction exactly, which also lifts the straight vane's passage from
  scaled Jacobian 0.77 to 0.83 (16.3° to 14.6°) and the cambered vane's
  from 0.62 to 0.64. The made-up radial passage (new test part
  `ducts::radial_vaned_sector`, the sixth part of the rough-blocking test
  kit): 16 blocks, 768 cells, gate good, scaled Jacobian 0.62; `--confirm`
  writes it and the wheel of eight (6,144 cells), and FoehnCraft gives
  both the same flow within 1.3e-8. The cut faces must be planes through
  the axis: a wheel with swept-back vanes is not read yet. Design note
  step 1c part 11.
