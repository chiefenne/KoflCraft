- **Valves that close in a motion bundle** (format 0.4, MOT-25, first part of
  stage KE3): with `"closed": {"from": …, "to": …}` the valve of the generated
  case `valve_in_pipe` rests at its smallest lift and the mesh is cut along the
  edge of the port, so no face joins the port to the pipe and no gas can pass.
  The events that close and open it hand every cell over as it is. The index
  names the seals, the regions they separate and what every event does to them
  ([motion-bundle.md](docs/motion-bundle.md), section 6a), and `kofl motion
  check` holds them against the meshes. Every bundle now says 0.4; 0.3 and 0.2
  are still read, and FoehnCraft reads 0.4 from its engine stage EN2 on.
