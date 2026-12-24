- Fixed: a face of a split polyhedral cell could be wound inwards (CORE-04).
  The quadrilateral of a corner piece on a face of its tetrahedron took
  its winding from the middles of the edges, and a middle that the wall
  corners moved onto the exact STEP face can lie on the other side of a
  flat tetrahedron. The part of a split cell with that face was then not
  closed, and one such cell sent the whole mesh back to flat wall faces
  (the heat exchanger with swept tube walls: 2 of 356,672 cells, 583,746
  cells instead of 407,729). The winding is now read from the corners of
  the tetrahedron.
