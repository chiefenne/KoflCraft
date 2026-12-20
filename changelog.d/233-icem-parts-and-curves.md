- **ICEM import reads more of the Francis-99 blockings** (BS-37): the cone, blade and
  distributor files import (negative surface entities, split blocks with a second list, intervals
  read by count, "not set" spacings of 1e10); vertices a split block lists without a position
  are placed by a trilinear fit and counted; edges tied to a curve in `EDGE_CURVES` follow it
  (`bspline` and `unstruct_curve` of the `.tin`) as spline edges. The topology is written even
  when `block.check` fails, and the result says so.
