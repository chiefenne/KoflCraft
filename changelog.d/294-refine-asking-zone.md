- **Only the faces of what asks are meshed finer** (MD-14). A zone of a
  STEP assembly that would miss the volume of its body, or a patch that
  misses its area, gets a finer chord tolerance on its own faces; the
  other faces keep their triangles. Before, the whole surface was meshed
  finer: the valve of the fixtures has 49,105 cells in place of 64,227,
  the tee 34,619 in place of 50,139, two tubes in a block 44,660 in
  place of 61,519. The volume inside the outer boundary asks for nothing
  of its own any more: it is the sum of the zones, each held to its
  body.
- **`advanced.tolerance_of`**: the chord tolerance of single zones and
  patches of a STEP assembly, by name. A build writes what it tightened
  into `settings.json` (`{"pin": 2.21e-05}`) and lists it in the report
  (`scaffold.build.wall_tolerance.finer`), so a build from the written
  settings gives the same mesh at once; `advanced.tolerance` stays as
  chosen. The table can be written by hand: a zone or patch named there
  keeps its value.
