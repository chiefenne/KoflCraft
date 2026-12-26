- **More of KoflCraft on the crate `mesh-query`.** The gap finder, the caps,
  the shells and the porous housings had search trees, rays and inside tests of
  their own; they use the ones shared with FoehnCraft and MurmelCraft now,
  with the same answers up to rounding. Sides and distances of a porous housing
  take half the time or less, and closing an opening with many wall triangles
  no longer tries every one of them for each point.
