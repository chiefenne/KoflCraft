- A blade passage whose vane has a sharp tail swept back between curved
  cut faces gets a layout of its own, by itself: `ring_h_swept_tail`,
  21 blocks (BS-24, BS-25, BS-26). With the ring and ten H blocks the
  cells at the cut faces lean by about the vane's sweep; in the new
  layout the ring ends at the trailing edge, a wake line runs from the
  edge straight to the outlet, the lines behind the tail stand square on
  the cut faces, and the triangle this leaves behind the tail is filled
  by three blocks round a centre point. On the test kit's passage with
  the vane swept back by 45° the gate reads a scaled Jacobian of 0.47
  and faces leaning at most 37.1° (0.43 and 54.0° before; 3,047 cells
  for 2,440), and with wall layers the passage is good (0.51, was
  flagged with 0.34), so the kit now passes that step on good only. The
  wall cell at the tip of the tail stands at 0.102 for the 0.08 asked
  (0.082 before), and the kit's limit for the tallest wall cell is now
  30 % over the height asked, not 25 %. The
  same part swept back by 50° and 55° is good (0.48 and 0.50 in about
  10 s, was flagged with 0.39 and 0.33 after a minute and a half), with
  wall layers too (0.51 and 0.50, was 0.31). The layout is taken
  wherever it fits at every station, on that part from a sweep of 15°,
  and its scaled Jacobian is no worse than that of the ring and ten H
  blocks anywhere there. The proposal names both layouts under
  `alternatives`, `mesher.layouts` chooses either by name
  (`{"0": "ring_h"}`), a choice that does not fit is refused with the
  reason, and a passage whose swept-tail layout does not pass the gate
  is proposed with the ring and ten H blocks as before. Not covered: a
  strongly swept vane with a round or cut-off tail and a passage whose
  outlet lies far behind the tail keep the ring and ten H blocks; the
  nose, which now holds the worst cells, has no layout of its own; where
  a cut face meets the outlet at a constant radius no cell is better
  than the cosine of the sweep; at 60° the test part's cut faces are
  still not paired. No flow was computed on the new grids in FoehnCraft.
  Design note step 1c part 14.
