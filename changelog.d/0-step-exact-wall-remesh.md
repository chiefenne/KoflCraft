- `kofl mesh` reads STEP files (`.step`, `.stp`): the patch tools work on
  their start mesh, every CAD face goes whole to one patch, and the
  polyhedral wall is remeshed onto the exact CAD faces and the curves of
  the CAD edges it follows; `report.json` measures the wall against the
  exact faces (STEP route 2, STP-05/STP-07).
