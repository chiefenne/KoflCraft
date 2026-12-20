- **Imprinted and sliding interfaces in `mesh.connect`** (MD-28): an interface can now be
  imprinted (`"join": "imprint"`: both sides put onto one cylinder, cone or disc about the axis
  and cut into each other, so the cells share faces: one conformal mesh for FoehnCraft's
  `[[mrf]]`) or written as FoehnCraft's `[[sliding]]` pair (`"join": "sliding"`:
  `<rotor>_rotor_interface` and `<rotor>_stator_interface`). Boundary zones can be renamed and
  merged by name or `*` pattern (`"rename"`), and the tables carry `[[mrf]]` or `[[sliding]]`
  by the joins chosen. The Francis-99 turbine imprints at all three interfaces into one mesh of
  22,984,188 closed cells. Method note `research/imprint-interfaces.md`.
