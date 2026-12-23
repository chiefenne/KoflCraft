- Fixed: tiny cells where interior points of the tetrahedral scaffold
  piled up beside an obtuse surface triangle, from both sides of a contact
  between two regions (1,192 cells down to 2e-17 m3 in one spot of the
  heat exchanger). The refinement now refuses a circumcentre inside the
  smallest sphere through a surface triangle (Shewchuk's encroachment
  rule). Heat exchanger at 5.5 mm: smallest cell 7e-12 m3, faces above 70
  degrees non-orthogonality 5,095 to 2,732, faces with skewness above 0.9
  740 to 301, build 116 s to 100 s. Other meshes change by a few cells
  (the test elbow: one more split cell). `report.json` counts the refused
  points as `scaffold.build.encroached_points`.
