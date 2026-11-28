- **Bounded scaffold build.** The volume scaffold no longer grows without
  limit when the wall cannot be recovered: the boundary recovery stops at a
  point budget (four times the surface points, at least 50,000) or when the
  edges it splits fall below 1e-7 of the model size, and a remeshed wall
  with such edges stops before the scaffold. The message names the place and
  what to check, instead of the run being killed for memory.
