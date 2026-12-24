- Added: two solids with a closed gap between them are meshed together
  from a flow space file (MD-06). With both parts switched on
  (`meshed = true`) and the gap closed, the filling of the gap is part
  of one of the two, and the parts share their faces there. The filling
  goes to the part whose faces at the gap are the smaller (the wall with
  the hole, not the pipe through it), so that no strip as narrow as the
  gap is left in the mesh. A part with a filling is not swept and the
  report says why. Before, this case was refused.
- Changed: a CAD edge is a line of the surface mesh of an assembly only
  for the faces that are meshed; a face that is left out no longer keeps
  the edge.
- Added: fixture `test-fixtures/step-assemblies/duct_gap.step`, a duct of
  four plates whose roof lies 2 mm above its side walls.
