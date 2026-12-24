- **Swept prisms: tube and plate swept at once.** The volume check of
  the cells beside swept solids took them after their curved faces were
  joined and refused the mesh ("mesh volume differs") where little else
  was left; it takes them as built now. All small round assemblies of
  `test-fixtures/step-assemblies` are meshed with the settings
  `domain.propose` suggests.
- **A wall retry that cannot help is dropped.** Where a finer tolerance
  does not bring the wall of an assembly closer to its exact CAD faces
  (round caps whose rims are within the tolerance already), the first
  wall stands; the heat exchanger meshed its surface three times and took
  over twice as long.
