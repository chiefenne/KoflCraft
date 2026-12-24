# Porous structures

Part of the [Recipes](../recipes.md): short command sequences for the
porous structure tools. The file and the tools are described in
[porous.md](../porous.md). `kofl` is `target/release/kofl`; outputs must
not exist yet (IO003: delete or rename the old one).

| # | Recipe |
|---|---|
| 237 | [Make a TPMS or honeycomb unit cell and read its numbers](#porous-cell) |
| 243 | [Join a structure into a housing](#porous-housing) |
| 271 | [Let walls and cells change across the part](#porous-grading) |

---

<a id="porous-cell"></a>
## 237. Make a TPMS or honeycomb unit cell and read its numbers

```
kofl porous new tpms gyroid.toml          # a gyroid sheet, 5 mm cells, 0.4 mm wall
kofl porous inspect gyroid.toml           # checks every field, lists the zone
kofl porous cell gyroid.toml gyroid.stl --cells 2 --report gyroid-report.toml

kofl porous new honeycomb substrate.toml  # 400 cpsi, 4 mil, square cells
kofl porous inspect substrate.toml        # closed-form OFA 0.8464, Dh 1.1684 mm
kofl porous cell substrate.toml substrate.stl --cells 4,4,1 --length 5 --report substrate-report.toml
```

Edit the file to change the type (`schwarz_p`, `iwp`, ... or `formula`),
the form (`sheet`, `network`, `surface`), the cell sizes (`cell = [5, 5,
8]`) or the honeycomb shape (`hexagon`, `triangle`, `rectangle` with
`pitch = [x, y]`). The STL is closed (walls and caps) and opens in
MurmelCraft or a slicer; the report gives the solid fraction, the wetted
area, the hydraulic diameter, a sheet's measured wall beside the wall set
and a honeycomb's measured numbers beside the closed forms. A higher
`--resolution` (default 32 per shortest period) sharpens the walls.

<a id="porous-housing"></a>
## 243. Join a structure into a housing

```
kofl porous new tpms core.toml
kofl porous house core.toml can.stl housed.toml     # STL in mm; --units m|cm|in; or a .step file
kofl porous inspect housed.toml                     # kind, ports, whether the inside is tight
kofl porous body housed.toml solid.stl --report solid-report.toml
```

`porous house` prints whether the surface is the metal (`solid`) or the
space inside it (`flow`), the openings it found and the ports it made of
them. If it took the wrong one, say `--kind solid` or `--kind flow`; for a
flow space `--wall 2` puts a wall round it. Edit `housed.toml` for a free
space at a port (`clear = 5`), the fillet, the ramp or the skin, or for
two fluids (`passage = "a"` and `"b"` with a `seal`). `solid.stl` is the
housing and the structure as one closed solid, ready for a slicer; read
`ok` and `problems` in the report first. If `cubes_per_wall` is below 1.5,
make a smaller part or a thicker wall.

<a id="porous-grading"></a>
## 271. Let walls and cells change across the part

```
kofl porous grade housed.toml graded.toml --wall z=0..30:2..1 --cell x=0..60:1..0.6:smooth
kofl porous inspect graded.toml                     # `graded`: thinnest and thickest wall, smallest and largest cell, with places
kofl porous body graded.toml graded.stl --report graded-report.toml

kofl porous grade core.toml near-wall.toml --wall-formula "mix(2, 1, smoothstep(0, 4, d_housing))"
kofl porous grade core.toml round.toml --around 24                       # 24 cells round the lattice z axis
kofl porous grade core.toml blend.toml --blend schwarz_p:x=10..20        # a gyroid that turns into Schwarz P
```

`z=0..30:2..1` reads: along z, from 0 to 30 mm, the wall goes from 2 times
to 1 times its thickness, and stays there beyond. `--cell x=...` changes
the cell along x only; `--cell-formula` changes the cells in every
direction. Every other curve (tables, powers, sums, several datums) is
written in the file or given to `porous.grade` through `kofl call`; see
[Grading](../porous.md#grading). `problems` in the report names each place
where a wall vanishes or fills its cell.
