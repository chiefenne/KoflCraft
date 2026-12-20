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

## Consistent with MurmelCraft and FoehnCraft (maintainer's card, 2026-12-20)

KoflCraft's reader follows the rules of MurmelCraft's `murmel-mesh` reader,
which follows FoehnCraft's: a zone without a name section is `zone<id>`, one
unnamed cell zone is `fluid`, a face zone's role comes from its type for
`wall`, `symmetry` and `axis`, else from its name, else from its type for
inlets and outlets; binary sections (`2000 + i`, `3000 + i`) are read; zones
that are not interior but hold faces between two cells, and periodic zones,
are named in warnings (their MESH030). Differences kept on purpose:

- Periodic face pairs (section 18) are kept, because `mesh.connect` welds
  the copies of a passage along them.
- Zone ids in name sections are read as decimal. MurmelCraft looks a zone
  up by its id in hexadecimal first; on the Francis-99 runner file that
  names face zone 0x11 (named `r1_outflow_1` under id 17) after cell zone
  11 (`fluid_RU_flux_1_Splitter_Blade_inlet`). Reported to the maintainer.
- The sides of faces are turned by one test for the whole file (the sign of
  the volume the boundary encloses), not face by face from cell centres;
  both give the same mesh on files that keep one winding rule.
