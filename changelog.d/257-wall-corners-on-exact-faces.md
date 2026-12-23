- Added: the wall corners of the polyhedral cells lie on the exact CAD
  faces of a STEP file. A cell's wall face has the middles of the surface
  edges and the centres of the surface triangles as corners (five of six
  wall points); they lay on the flat triangles and now go to the closest
  point of the exact faces, along a CAD edge to its curve, with every
  layer row over them and alike on both sides of a contact between two
  bodies. A move with which a cell would fold is taken back; a mesh that
  fails its checks with the moves is built with flat wall faces and says
  so. STEP elbow: volume 0.158 % to 0.033 % off the CAD, port area 0.094 %
  to 0.023 %. Heat exchanger: opening areas 0.65 % to 0.16 % off, faces
  above 70 degrees 2,732 to 1,871, and 362,677 cells instead of 567,581,
  because layer columns on concave walls now merge into polygon prisms.
  `report.json`: `scaffold.build.wall_corners` and `wall_corners`.
  `"advanced": {"flat_wall_faces": true}` keeps the corners on the
  triangles. Meshes of STL input do not change.
