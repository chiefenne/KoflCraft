- `--plan` blocks a passage of a vaned wheel whose vane is cambered and
  staggered (BS-24, BS-26, BS-32, requirements v1.43): the ring's corners
  are found from the nose's direction, the wall's mean normal round the
  leading edge, and the lines from the ring leave it as round a vane in
  line with the passage turned with its nose and bend into the inlet, the
  outlet and the cut lines. The variational smoother moves the two cut
  faces of a periodic pair as one (each node of the second side as its
  twin on the first, turned by the pair's motion; the report's
  `smoothing.periodic_nodes` counts them), which also lifts the straight
  vane's passage from 22.8° and scaled Jacobian 0.68 to 16.3° and 0.76.
  The made-up passage with a vane of camber 40° (new test part
  `ducts::cambered_vaned_sector`): 16 blocks, 2,724 cells, gate good,
  scaled Jacobian 0.62; `--confirm` writes it and the wheel of eight
  (21,792 cells), and FoehnCraft gives both the same flow within 1.1e-7.
  A camber of 50° passes the gate with poor cells (growth 21), 60° is not
  blocked. Design note step 1c part 10.
