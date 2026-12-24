- **Regions that touch nowhere are meshed in one mesh.** A flow space
  file with several spaces is meshed with all of them, a cell zone each
  with its own inlets and outlets, also when no part is switched on (it
  was refused until a space was named; `--space` still meshes one alone).
  Groups of regions with a part left out between them, and bodies of a
  STEP file that lie apart, are meshed too. The report lists the groups
  (`domains.groups`), and with more than one the answer of `kofl mesh`
  begins with them, so that a gap that was not meant shows. Heat
  exchanger of the fixtures with all its metal left out: two fluids,
  329,528 cells in a little over two minutes at coarse sizes.
