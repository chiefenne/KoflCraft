# Stirred tank with a rotor zone (application A4)

Inputs of [application A4](../../../../docs/applications.md#stirred-tank).

| File | What it is |
|---|---|
| `make_tank.py` | writes the tank as an ASCII STL with patches, built with Gmsh (run as a separate program, never linked); `--baffles flat`, `tubes4`, `tubes8` or `tubes12` |
| `flat.json` | `kofl mesh` settings for the flat baffles: sizes round the impeller, the shaft column and the liquid level, three wall layers, the rotor zone |
| `tubes4.json` | the same plus a size source on each of the 16 tubes of the 4 tubular baffles |
| `picture.py` | the gallery picture from the hand-off (pyvista, off screen) |

Provenance (LIC-10): the geometry follows the dimensions published by
J.E. Lugo-Hinojosa et al., *Chem. Eng. Process. Process Intensif.* 216
(2025) 110466, doi:10.1016/j.cep.2025.110466 (CC BY 4.0). No file of the
paper is used or copied; values the paper does not state (blade thickness,
hub, shaft radius, baffle thickness) are assumptions, marked ASSUMED in
`make_tank.py`. The STL is generated, not stored.
