- Added: the table of regions checks whether a thin solid can be swept
  before it suggests swept prisms (MD-24): a plate between two parallel
  planes or a tube wall between two cylinders about one axis, read on the
  CAD faces. `domain.bodies` and `domain.propose` give `sweep` per solid
  (shape, exact thickness, direction, faces, or `refused` with the
  reason). A thin solid that cannot be swept (a housing with nozzles, a
  tank) keeps `polyhedral`, and its reason names the CAD face in the way;
  `kofl flow propose` writes the same into the flow space file, with the
  exact thickness of a swept wall. On the heat exchanger the seven tubes
  and five plates can be swept, the housing cannot. The thin mesher
  itself is not built; its plan is in `research/thin-swept-prisms.md`.
