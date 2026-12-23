- Added: the table of regions of a STEP assembly (`kofl call
  domain.propose`). One row per region, every solid body and every closed
  space: kind, material, the mesher suggested for it with the reason in a
  sentence, wall layers and the regions it touches with their areas. A
  fluid gets polyhedral cells with layers, a solid polyhedral cells, a
  thin solid swept prisms. A row is changed by its name or a pattern
  (`regions`, the same list as `domains.regions` of the settings), and
  the answer carries that list for every region, ready as the settings
  file of `kofl mesh`. The thin mesher is not built yet: the table says
  what `kofl mesh` builds for such a row today.
- Added: `domain.bodies` measures the thickness of every solid on its own
  surface (the largest ball between opposite walls; of the heat exchanger
  3.0 mm for a tube, 6.0 mm for the housing and the plates) and lists the
  area each fluid wets on each solid, the name of each body's cell zone
  and the hull of the model.
