- Changed: the check whether a thin solid can be swept lives in the
  shared STEP crate now (`mesh_step::sweep`, before
  `mesh_engine::thin`), beside the CAD faces it reads, so the surface
  mesher below the engine and MurmelCraft can call it. Nothing changes in
  what the tools answer.
