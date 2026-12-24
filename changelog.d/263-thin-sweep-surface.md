- Added: the surface mesh of thin solids that are swept
  (`mesh_algorithms::assembly_sweep`, thin swept prisms part 2). The far
  face of a plate or a tube wall carries the image of its start face,
  its side faces carry one strip per layer, and the free faces of the
  neighbours are zipped to the new points. A solid that does not fit
  stays as the free mesher made it, with the reason. `kofl mesh` does
  not call it yet: the cells follow.
