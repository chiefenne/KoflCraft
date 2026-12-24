- Changed: the hand-off joins the boundary faces one cell has on one
  patch into one polygon per flat side. Before, they were joined only
  when all of them lie in one plane, so a cell at an edge of the wall
  kept every small piece, and FoehnCraft measures each piece against the
  cell centre. On the duct assembly of the fixtures the faces over 70
  degrees that FoehnCraft counts go from 15 to 1. Cells, volumes and
  patch areas do not change; curved wall pieces stay as they are.
