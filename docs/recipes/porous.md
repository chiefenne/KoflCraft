# Porous structures

Part of the [Recipes](../recipes.md): short command sequences for the
porous structure tools. The file and the tools are described in
[porous.md](../porous.md). `kofl` is `target/release/kofl`; outputs must
not exist yet (IO003: delete or rename the old one).

| # | Recipe |
|---|---|
| 237 | [Make a TPMS or honeycomb unit cell and read its numbers](#porous-cell) |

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
