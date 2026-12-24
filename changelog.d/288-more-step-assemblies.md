- **Wall layers at the tip of a sharp wedge of fluid.** Where two walls
  of a fluid meet at 45° or less (a valve plug on its seat, a duct with
  a sharp edge), the wall layers along the tip keep a height, the one
  their neighbours on the wall have. Before, the layers there were
  squeezed to nothing and the build ended with "cells fail the solver
  rules (pyramids ...)".
- **Names of fluids in a STEP assembly.** A fluid is named by the word
  its caps share also where a cap counts its kind after the role:
  `water_inlet`, `water_outlet_a` and `water_outlet_b` close `water`
  (before: `space_1`). A second space with the same word, as the outlet
  side of a closed valve, is `water_2` (before: `space_2`).
- **A contact on a sphere is refused by name.** Two bodies whose faces
  cover one sphere all round (a ball in its socket) are named in the
  problems of `domain.bodies` and in the refusal of `kofl mesh`; before,
  the ball was listed as touching over its whole surface and the refusal
  named only a body that is not closed. Contacts on a sphere are not
  joined yet.
- Six more small STEP assemblies in `test-fixtures/step-assemblies`
  (flanges with a gasket, a finned tube across a duct, a valve open and
  closed, a T-piece, a ball in a socket), with tests and with what each
  gives today in the list there.
