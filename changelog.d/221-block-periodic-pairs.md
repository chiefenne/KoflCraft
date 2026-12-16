- Block grids with periodic pairs (BS-26, FC-13, requirements v1.35). A
  block topology carries a pair as two patches with the role `periodic`,
  each naming the other in `periodic` with the motion that carries it
  there (a translation or a turn); a topology with a pair has the
  version 1.1, and its check refuses a pair whose two sides do not
  repeat block for block, with what is off. The grid takes each node of
  the second side for the image of a node of the first, the variational
  smoother slides both in their planes, and every node of the second
  side is then set to the image of its node of the first (a node on both
  sides onto the axis of the turn). The written mesh is checked as
  FoehnCraft pairs it, face for face and node for node within 1e-6 of
  the face size, the two faces facing each other; the report gives each
  pair (`periodic`, `smoothing.periodic`). On seven public sectors and
  half models the two sides match to round-off, and measured as the
  inner faces they are, the cut faces of a 45° sector have no angle left
  (0.0001° to 0.03°, the 33° to 34° FoehnCraft reads at mirror planes is
  gone); FoehnCraft pairs a translated pair of a pipe, every face.
  `block.set_patch` keeps a pair through a rename and ends it with
  another role (`change.unpaired`). Proposals still give cut faces the
  role symmetry, and `kofl mesh` on a surface refuses periodic patches.
  Design note step 1c part 2.
