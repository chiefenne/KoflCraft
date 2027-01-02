# Porous structures

Part of the [Example gallery](../gallery.md): lattices and honeycombs from
a short text file, as closed surfaces ready to print or to mesh. The file
says the type, the cell size and the wall; `kofl` measures what comes out.
Pictures: [MurmelCraft](https://github.com/chiefenne/MurmelCraft), which also shows and changes the structure live.
Recipes: [porous structures](../recipes/porous.md).

Every entry runs from the repository root. `kofl` is `target/release/kofl`
(`cargo build --release -p mesh-cli`), outputs go to `out/` and must not
exist yet. The pictures are made again with
`MURMEL=/path/to/murmel python3 tools/gallery/feature_gallery.py target/release/kofl target/gallery`
([tools/gallery](../../tools/gallery/README.md)); times are from a 4-core
cloud machine.

| # | Example | What it shows | Cells |
|---|---|---|---|
| 237 | [A gyroid and a catalyst honeycomb](#porous-cells) | `kofl porous new`, `cell` | surfaces |
| 271 | [A wall that changes across the part](#porous-graded) | `kofl porous grade` | surface |

---

<a id="porous-cells"></a>
## 237. A gyroid and a catalyst honeycomb

<img src="../figures/gallery/porous_cells.jpg" alt="Left, a block of gyroid, a smoothly curved sheet that splits the space in two. Right, a honeycomb with four by four square channels." width="800" height="250">

`new` writes a starter file to edit: a gyroid sheet with 5 mm cells and a
0.4 mm wall, and a honeycomb with 400 cells per square inch.

```
mkdir -p out/porous-cells && cd out/porous-cells
kofl porous new tpms gyroid.toml
kofl porous cell gyroid.toml gyroid.stl --cells 2 --report gyroid-report.toml
kofl porous new honeycomb substrate.toml
kofl porous cell substrate.toml substrate.stl --cells 4,4,1 --length 5 --report substrate-report.toml
```

Check, from the reports: gyroid 23.8 % solid, hydraulic diameter 2.52 mm;
honeycomb 84.6 % open, as the formula says. Recipe
[237](../recipes/porous.md#porous-cell).

<a id="porous-graded"></a>
## 271. A wall that changes across the part

<img src="../figures/gallery/porous_graded.jpg" alt="A long block of gyroid whose walls are thick at one end and thin at the other, seen at an angle and from the front." width="800" height="250">

The wall goes from 2 times to 0.7 times its thickness over 30 mm. Cell
size and type can change the same way.

```
mkdir -p out/porous-graded && cd out/porous-graded
kofl porous new tpms core.toml
kofl porous grade core.toml graded.toml --wall x=0..30:2..0.7
kofl porous cell graded.toml graded.stl --cells 6,2,2
```

Recipe [271](../recipes/porous.md#porous-grading). To join a structure
into a housing with fillets: [243](../recipes/porous.md#porous-housing).
