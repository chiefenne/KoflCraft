- The case skeleton writes a turned periodic pair with FoehnCraft's keys
  (FC-13, BC-05, requirements v1.38). FoehnCraft pairs turned faces since
  its PR 425, so `bc.skeleton` writes `rotation_origin`, `rotation_axis`
  and `rotation_angle` on the first side of the pair, every number to
  its last digit (FoehnCraft matches the turned faces within 1e-6 of
  their size), in place of the TODO note with the keys commented out.
  FoehnCraft pairs a turn for steady laminar flow and passive scalars so
  far; the skeleton says so. Checked with FoehnCraft: a 45° sector of the
  gap between turning cylinders matches the whole ring of turned copies
  to the solver tolerance; FoehnCraft refuses sectors that reach their
  axis (a cell there would be its own neighbour across the pair), which
  are meshed as the whole part instead. Design note step 1c part 5.
