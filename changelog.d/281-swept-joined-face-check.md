- **Swept prisms are judged as the solver file has them.** The file
  holds one face between two cells, so the small triangles a prism
  shares with one neighbour cell become one polygon there, and on a
  curved wall that polygon can fold over: the cell was sound in the
  mesher and tangled in the file. Two runs of the heat exchanger ended
  so after five minutes ("1 of 408971 cells are tangled ... no mesh is
  written"): a tube prism beside a baffle cell split in three, and a
  tube prism beside a swept baffle. The prisms of a swept solid, and the
  cells across them, are now judged with those pieces joined per pair of
  cells, and a column is cut into sectors only where a cell fails so.
  Both runs mesh; the first cuts one column in its seven tubes where the
  rules before cut 64 to 80 columns per tube.
- The checks of a single prism column no longer start threads (the
  swept prisms of the heat exchanger at a fine wall took 91 s, now 39 s).
