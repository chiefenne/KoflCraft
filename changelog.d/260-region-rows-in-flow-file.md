- Added: the flow space file holds the table of regions (file version
  1.2; 1.0 and 1.1 are still read). `kofl flow propose` gives every solid
  part the mesher suggested for it (`polyhedral`, or `thin_prisms` for a
  thin one), its measured thickness and the reason, and every space a
  `[[fluid]]` row with its material and `polyhedral_layers`. `kofl flow
  check` lists the rows. This is the file MurmelCraft shows and edits.
  The solids of a flow space file are not meshed yet, and the thin mesher
  is not built.
