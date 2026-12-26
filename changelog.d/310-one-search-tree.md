- **More of KoflCraft on the crate `mesh-query`.** The wall remesher, the
  gap finder, the caps, the shells and the porous housings had search trees,
  rays and inside tests of their own; they use the ones shared with
  FoehnCraft and MurmelCraft now. The answers are the same up to rounding, so
  meshes move by up to two percent in cell count. Sides and distances of a porous
  housing take less than half the time, and closing an opening with many wall
  triangles no longer tries every one of them for each point.
