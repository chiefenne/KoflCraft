- A blocked passage of a wheel has more cells from hub to shroud and,
  with a wall spacing asked, wall layers on the vane, the hub and the
  shroud (BS-06, BS-24). The span was counted with the cell size of the
  vane's outline alone (6, 6, 3 and 2 cells on the four passages of the
  test kit); it now has at least as many cells as the passage has from
  cut face to cut face past the vane (12, 15, 12 and 10; 4,224, 6,810,
  3,072 and 2,440 cells, the gate good as before with scaled Jacobians
  0.81, 0.67, 0.66 and 0.43). With `layers.first_height` in the
  settings (`layers.growth` for the growth, 1.25 without) the ring
  round the vane takes the cells that grow from that height across it,
  the lines that leave the ring carry the growth on until the even cell
  size is reached, and the span starts with that height on the hub and
  on the shroud; the report's `cells` names `cut_to_cut` beside `span`,
  and the gate's `wall_spacing` the height asked, the median and the
  largest first cell. On the test kit (now 48 steps, about four minutes)
  no first cell is more than a quarter taller than asked, and their
  median is the height asked on the straight and the cambered vane
  (0.030 of 0.03) and lower on the radial ones (0.032 of 0.04, 0.048 of
  0.08), where the ring is thinner than its cells at that height in
  places and keeps even cells there. Straight vane 11,136 cells, scaled
  Jacobian 0.81; cambered 17,424, 0.51; radial 24,640, 0.59, all good.
  The passage with the vane
  swept back by 45° is only flagged with layers (16,672 cells, 0.34 at
  a corner of the sharp tail on the hub): its blocks lean at the cut
  faces as before, and the layers leave less room for it. A first height
  the ring cannot hold (the ring is 5 % of the chord thick) gives layers
  on the hub and the shroud only. No flow was computed on the new grids
  in FoehnCraft. Design note step 1c part 13.
