# Fluent mesh files (`.msh`) as KoflCraft reads them

Sources: the public description of the format in the Fluent User's Guide
(appendix "Mesh file format"), and the maintainer's Francis-99 workshop meshes
(2015, written by NUMECA AutoGrid5 and Hexpress; not in the repository).
No converter source was read.

- A file is a list of sections `(index (header) (body))`; header and body
  numbers are hexadecimal, the zone ids of the name sections 39 and 45 are
  decimal (in the sample files the cell zone 0xd is named in section 39 as 13).
- 10 nodes, 12 cells (body only for mixed zones), 13 faces: each line holds
  the nodes (a leading count in mixed and polygon zones) then `c0 c1`,
  `c1 = 0` on the boundary; 18 periodic face pairs `face shadow`.
- Face windings: every sample file winds faces so that the right-hand normal
  points towards `c0`; the reader does not rely on it and turns all rings
  when the volume the boundary encloses comes out negative.
- Boundary codes seen: 2 interior, 3 wall, 8 periodic shadow, 10 (`a`)
  velocity inlet, 12 (`c`) periodic, 36 (`24`) outflow. The AutoGrid5 files
  leave most face zones unnamed; the Hexpress file names its zones in
  section 45 but types every boundary as a wall (`SC-Inlet`, `SV-Outlet`),
  so a name that says inlet or outlet wins over the type.
- The periodic pairs of the passages match node for node after the turn
  (largest gap 1.5e-10 m on the guide vane, 1.3e-10 m on the runner).
