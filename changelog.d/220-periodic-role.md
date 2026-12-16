- Patch maps: the role `periodic` pairs two boundary patches (BC-04,
  requirements v1.34). `patch.set_role` with `"role": "periodic"` and a
  `partner` makes the two a pair, with the motion between them found from
  two plane patches (a translation between parallel planes that face
  apart, else the turn about the line the planes meet in) or given as a
  translation or a rotation. Every read of the map checks that the pair
  repeats under its motion and refuses it with what is off. A map with a
  pair is version 1.1; maps without one stay 1.0. Another role, a merge,
  a selection or a split that changes a paired patch ends the pair and
  lists the other side in `change.unpaired`. `bc.skeleton` writes the
  pair, with the motion on one side as FoehnCraft takes it (a
  translation as FoehnCraft reads it, a turn as a TODO line with the
  agreed `rotation_*` keys commented out, since FoehnCraft pairs
  translated faces only). `kofl mesh` and block
  grids refuse periodic patches until a mesher matches the two faces node
  for node (step 1c part 2). Design note step 1c part 1.
