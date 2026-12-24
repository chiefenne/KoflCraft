- Fixed: a tetrahedron of no volume on two triangles of an inner surface
  (a shell, a contact between regions) is removed also where the
  tetrahedra on its side leave no room for the edge removal: the surface
  takes the other diagonal of the quadrilateral and the old one is
  removed on the far side. Four corners of a contact face on one circle
  with the points below lined up under them (the side of a swept plate,
  a tube end) left such tetrahedra, and the mesh was refused with cells
  of no volume (`MESH006`). The scaffold report counts
  `turned_inner_diagonals`.
