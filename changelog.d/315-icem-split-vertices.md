- **ICEM import: split blocks keep their shape.** `icem.import` places the
  vertices that only a split block lists along their lattice lines, with the
  layout of a parallel listed line, on the tied `.tin` curve and, on the
  boundary, on the nearest `.tin` surface. Curve points are chained by their
  edges, and a curve piece that runs back and forth is refused.
