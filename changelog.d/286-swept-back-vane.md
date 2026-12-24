- `--plan` blocks a passage of a wheel whose vane is swept back, cut
  along two curved faces that follow the vane (BS-24, BS-26, BS-32).
  `patch.propose` pairs the two curved cut faces: faces that are no
  planes, have the same neighbours, do not meet and have the vane
  between them, the axis read from the walls of revolution they end on,
  and one of them, turned by a whole fraction of a turn about it, lying
  on the other within 0.5 % of its size; they come out as `periodic_1`
  and `periodic_2`, so from the bare surface only the inlet and the
  outlet are named. The stack reads the cut line at every station from
  the first cut face and lays its blocks between that line and its
  turned copy. A ring corner now lies between two section points, where
  the wall has turned 45° from the nose's direction, instead of at the
  nearest point: the first grid no longer folds at the nose (the
  smoother took up to 15,000 steps there, now a few hundred), and the
  three passages before change a little (straight vane scaled Jacobian
  0.83 to 0.81, cambered 0.64 to 0.66 with faces at most 32.8° instead
  of 43.3°, radial 0.62 to 0.67). The made-up radial passage with the
  vane swept back by 45° (new test part `ducts::swept_vaned_sector`, the
  seventh part of the rough-blocking test kit, now 40 steps): 16 blocks,
  488 cells, gate good, scaled Jacobian 0.43; `--confirm` writes it and
  the wheel of eight (3,904 cells). The cells at the cut faces lean by
  about the sweep: the gate is good up to 50°, flagged at 55°, and at
  60° the cut faces of the test part are not paired. The flow of this
  part was not compared in FoehnCraft. Design note step 1c part 12.
