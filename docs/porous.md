# Porous structures

KoflCraft and MurmelCraft describe porous structures (TPMS lattices,
ceramic honeycombs with straight channels, and later strut lattices,
foams, packed beds and measured structures) in one small TOML file,
`koflcraft.porous`, and evaluate it with one shared crate,
`crates/mesh-porous`. Requirements: section 4f of
[requirements.md](requirements.md) (PS-01 to PS-56). Methods and sources:
[research/porous-structures.md](../research/porous-structures.md).

Every structure is a **generator** that gives a **solid field**: a number
at each point of its lattice frame, below zero in the solid walls and
above zero in the flow passages. Grading, the housing join, ports,
MurmelCraft's preview and the mesher all work on that field.

**Stage 1 of 9** is built: the field core (TPMS and honeycombs), the file
1.0 and periodic unit cells with their numbers. Nothing here reaches
`kofl mesh` yet.

| Stage | What | State |
|---|---|---|
| 1 | field core, TPMS (nine types + formula, three forms), honeycombs (four shapes), file 1.0, unit cells, analytic checks | built |
| 2 | MurmelCraft live preview (GPU ray casting) | next |
| 3 | grading: per-axis profiles and formulas, 3D cell-size field with a Poisson phase, type blend, cylindrical frame | |
| 4 | housing, join (fillet, ramp, skin), keep-outs, port masks, plugged channels, exact surface, STL and 3MF | |
| 5 | first mesh with two fluids (sweep for honeycombs, scaffold for the rest) | |
| 6 | checks and reports | |
| 7 | struts and foams | |
| 8 | packed beds and random fields | |
| 9 | measured structures: CT scans and statistics-matched | |

## The file

`kofl porous new tpms FILE.toml` and `kofl porous new honeycomb FILE.toml`
write a starter with comments.

```toml
format = "koflcraft.porous"
format_version = "1.0"
units = "mm"                 # "mm" or "m"

[[zone]]
name = "core"

[zone.frame]                 # optional
origin = [0.0, 0.0, 0.0]
rotate = { axis = [0.0, 0.0, 1.0], angle_deg = 15.0 }   # or align_z = [dx, dy, dz]

[zone.generator]
family = "tpms"
type = "gyroid"
form = "sheet"
cell = [5.0, 5.0, 8.0]       # or one number
wall = 0.4
```

```toml
[zone.generator]
family = "honeycomb"
shape = "hexagon"            # square, rectangle, hexagon, triangle
cpsi = 600.0                 # or pitch = 1.04 (rectangle: [x, y]; with cpsi: aspect = x / y)
wall_mil = 3.0               # or wall = 0.0762
fillet = 0.05                # corner radius in the channels
```

Every problem is reported at once with its place (`zone[0].generator.wall:
4 is not below half the smallest cell size (2.5)`), as diagnostic POR001.
Unknown fields are refused, so a misspelt key never passes as "not given".
Housing, grading, join and ports belong to later stages and are refused
until then.

### TPMS

With X = 2π x / Lx, Y = 2π y / Ly, Z = 2π z / Lz (the cell sizes):

| `type` | f(X, Y, Z) |
|---|---|
| `gyroid` | sin X cos Y + sin Y cos Z + sin Z cos X |
| `schwarz_p` | cos X + cos Y + cos Z |
| `schwarz_d` | sin X sin Y sin Z + sin X cos Y cos Z + cos X sin Y cos Z + cos X cos Y sin Z |
| `iwp` | 2 (cos X cos Y + cos Y cos Z + cos Z cos X) − (cos 2X + cos 2Y + cos 2Z) |
| `neovius` | 3 (cos X + cos Y + cos Z) + 4 cos X cos Y cos Z |
| `fischer_koch_s` | cos 2X sin Y cos Z + cos X cos 2Y sin Z + sin X cos Y cos 2Z |
| `frd` | 4 cos X cos Y cos Z − (cos 2X cos 2Y + cos 2Y cos 2Z + cos 2Z cos 2X) |
| `lidinoid` | ½ (sin 2X cos Y sin Z + sin 2Y cos Z sin X + sin 2Z cos X sin Y) − ½ (cos 2X cos 2Y + cos 2Y cos 2Z + cos 2Z cos 2X) + 0.15 |
| `split_p` | 1.1 (sin 2X sin Z cos Y + sin 2Y sin X cos Z + sin 2Z sin Y cos X) − 0.2 (cos 2X cos 2Y + cos 2Y cos 2Z + cos 2Z cos 2X) − 0.4 (cos 2X + cos 2Y + cos 2Z) |
| `formula` | `formula = "..."`: `X Y Z pi`, `+ - * / ^`, `sin cos tan exp log sqrt abs`, `min(a, b)`, `max(a, b)` |

A typed formula must repeat after 2π in X, Y and Z and change sign, or it
is refused. Its gradient is exact (dual numbers).

Forms (`form`):

- `sheet` with `wall`: solid where |f / |∇f|| ≤ wall / 2. The field is
  divided by its gradient length, so `wall` is a thickness in file units
  to first order whatever the type. The wall separates two labyrinths.
- `network` with optional `level` (default 0): solid where f ≤ level. One
  fluid flows round a solid skeleton.
- `surface`: the zero set alone, a wall of no thickness.

### Honeycombs

The channels run along the lattice z axis (`align_z` turns them). The
pitch is the side of a square, the sides of a rectangle, the flat-to-flat
width of a hexagon, or the side of a triangle; `cpsi` gives it from the
cell area (645.16 mm² per square inch). The channel is the cell shrunk by
half a wall on every side, its corners rounded with `fillet`. The field is
the exact distance to the nearest channel, so walls are flat and exact.

`porous.inspect` gives the closed forms per unit of channel length:
open frontal area, hydraulic diameter 4A/P, geometric surface area P /
cell area and cpsi, from A = A_s + P_s r + πr², P = P_s + 2πr (the shrunk
polygon A_s, P_s grown by the fillet r).

## Unit cells

```sh
kofl porous cell FILE.toml CELL.stl --cells 2 --resolution 32 --report CELL.toml
```

The solid of `cells` periods along each lattice axis (honeycombs: x and y,
plus a piece of `--length`) in the zone's lattice frame, as a binary STL
in file units: the walls and the caps on the box faces, a closed surface.
`--resolution` is the number of grid cubes along the shortest period. The
grid is limited to 2^24 nodes.

The report (TOML, also in the tool's result):

| Key | Meaning |
|---|---|
| `closed`, `open_edges` | every edge used by two triangles in opposite directions (the tool refuses to write a cell that is not, POR002) |
| `solid_volume`, `solid_fraction`, `porosity` | from the closed surface (divergence theorem) |
| `wetted_area`, `area_density` | the walls only, not the caps; per box volume |
| `hydraulic_diameter` | 4 × fluid volume / wetted area |
| `[sheet]` | the wall set, the mid-surface area, the measured mean wall (solid volume / mid-surface area) and its deviation |
| `[honeycomb]` | measured open frontal area, hydraulic diameter and geometric surface area beside the closed forms |

On a 2 × 2 × 2 gyroid sheet of 5 mm cells and a 0.4 mm wall at
resolution 40: 714,000 triangles in 1.1 s, mean wall 0.386 mm (−3.6 %, the
first-order error of the gradient normalisation at this wall), solid
fraction 0.239. The 400/4 square substrate measures an open frontal area
of 0.8458 at the default resolution against 0.8464 in closed form.

## Checks

`cargo test --release -p mesh-porous`: networks of G, P and D at level 0
fill half the cell; thin sheets of all nine types have the wall set within
5 % and their mid-surface area equals half the wetted area within 3 %; the
typed gyroid equals the built-in one; honeycombs of all four shapes, with
and without fillets, match the closed forms; every cell is closed.

## MurmelCraft

MurmelCraft uses the same crate, pinned by commit, for its live preview
(stage 2) and to read, edit and write the same file (`parse`, `check`,
`write`). The preview ray-casts the field on the GPU with WGSL from
`mesh_porous::wgsl`: `shader(zone)` generates `porous_raw(X, Y, Z)` from
the type's formula (or yours) and adds the library with
`porous_solid(p, pz)`; `params(zone)` packs every number into the uniform
`Porous`, so a slider changes only the uniform. The GPU takes the
gradient by central differences where the CPU uses dual numbers; the two
agree to about 1e-4 of the cell size.
