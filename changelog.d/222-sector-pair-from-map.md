- A sector with matching cut faces in one command (BS-26, BC-04,
  requirements v1.36). Pair the two cut faces in the patch map with
  `patch.set_role` (role `periodic`, `partner`); `kofl mesh PART PLAN
  --mesher block --plan` now writes the pair into `blocks.json` (role,
  partner and motion on both patches, version 1.1), its gate measures
  the pair's faces as inner faces (a 45° bowl sector 33.16° to 15.50°),
  and `kofl mesh PLAN/blocks.json MESH --confirm` writes the mesh with
  the second cut face the first one turned, node for node. The other
  meshers of a surface still refuse periodic patches, now with the block
  route as the fix. Design note step 1c part 3.
