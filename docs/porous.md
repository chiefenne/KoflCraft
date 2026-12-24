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

Built are the field core (TPMS and honeycombs), periodic unit cells with
their numbers, the housing (a structure put into an STL or STEP housing,
joined to its wall and made one closed solid with it), and the
[grading](#grading): walls and cells that change across the part, cells
round an axis and a blend from one TPMS type to another. Nothing here
reaches `kofl mesh` yet.

| Stage | What | State |
|---|---|---|
| 1 | field core, TPMS (nine types + formula, three forms), honeycombs (four shapes), file 1.0, unit cells, analytic checks | built |
| 2 | MurmelCraft live preview (GPU ray casting) | built |
| 4 | housing, join (fillet, ramp, skin), keep-outs, port masks, plugged channels, exact surface, STL (3MF later); done before stage 3 by the owner's choice of 2026-12-23 | built |
| 3 | grading: per-axis profiles and formulas, 3D cell-size field with a Poisson phase, type blend, cylindrical frame | built 2026-12-24 |
| 5 | first mesh with two fluids (sweep for honeycombs, scaffold for the rest) | next |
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
A file with a [housing](#in-a-housing) has `format_version = "1.1"`, one
with a [grading](#grading) "1.2"; one without either stays 1.0. The tools
write the lowest version that holds the file, and a file that says less
than it needs is refused.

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

## Grading

```sh
kofl porous grade core.toml graded.toml --wall z=0..30:2..1 --cell x=0..60:1..0.6:smooth
kofl porous inspect graded.toml          # the walls and cells it gives, and where
```

The wall, the cell and the mix of two types can each change across the
part, all three by the same means:

```toml
format_version = "1.2"

[[datum]]                    # optional: places formulas measure from
name = "hot plate"
plane = { through = [0, 0, 0], normal = [0, 0, 1] }   # or point = [x, y, z], or axis = { through, along }

[zone.grade.thickness]       # factors on the wall
z = { kind = "linear", over = [0, 30], from = 2.0, to = 1.0 }

[zone.grade.cell]            # factors on the cell sizes
x = { kind = "table", points = [[0, 1.0], [20, 0.7], [60, 0.6]] }

[zone.grade.blend]           # a second TPMS type, from weight 0 to 1
type = "schwarz_p"
weight = { x = { kind = "smooth", over = [25, 35], from = 0, to = 1 } }

[zone.frame]
cylindrical = { around = 24 }    # whole cells round the lattice z axis
```

**Profiles** run along `x`, `y`, `z` and `r`, the distance from the
lattice z axis. Places and the lattice axes are those of the zone's frame,
in file units.

| `kind` | value at t = (s − start) / (end − start), constant beyond `over` |
|---|---|
| `constant` | `value` |
| `linear` | from + (to − from) t |
| `power` | from + (to − from) t ^ `exponent` |
| `smooth` | from + (to − from) t² (3 − 2 t) |
| `table` | straight between up to 16 `points = [[place, value], ...]` |

**A formula** (`formula = "..."`) may stand beside them. It knows `x`,
`y`, `z`, `r`, and distances: `d_housing` to the housing's inner wall,
`d_<port>` to the middle of a port's opening, `d_<datum>` to a datum (to a
point, a line or a plane; names in lower case, `_` for what is no letter
or digit: `d_hot_plate`). Beside the functions of a typed structure it has
`clamp(v, lo, hi)`, `mix(a, b, t)` and `smoothstep(lo, hi, v)`.

**`combine`** says what the values are: `"product"` (the default) makes
them factors on the generator's own wall or cell, multiplied with each
other; `"sum"` makes them lengths in file units, added to it. A network
has no wall thickness, so only `"sum"` works there: by how much its
struts grow. A blend's weight is the product (or sum) of its curves, held
between 0 and 1.

**Walls.** The wall of a sheet is the graded thickness at each place. A
honeycomb takes it at the middle of each cell, half a web from each side,
so its webs stay flat along x and y and the monolith can still be swept
when nothing changes along z.

**Cells.** The structure is a function of three phases that grow by 2π per
cell, and a wall's thickness always counts the phases' real gradient, so
it stays what was asked while the cells change.

- A profile along an axis changes the cell size along that axis only. Its
  phase is the exact integral 2π ∫ ds / L(s); every cell has exactly the
  size asked for.
- A `formula` changes all three sizes anywhere (one for all, or one each:
  `formula = { x = "...", z = "..." }`, `r` in a cylindrical frame). Sizes
  that change *across* their cells cannot be met everywhere, since cells
  side by side would have to tear apart. The phase whose gradient comes
  nearest to the wish over the whole part is taken instead (least squares,
  a Poisson problem solved by cosine transforms): the walls run on without
  a tear and bend as little as the wish allows.
  `farthest_from_asked` in the report says where the cells differ most
  from the wish; more than half is a problem.
- `cylindrical` puts whole cells round the lattice z axis: the generator's
  x size counts along r, the z size along the axis, and `around` cells go
  round, so their width grows with r. Honeycomb channels then are sectors
  that grow outwards, with webs of even thickness. Near the axis the cells
  get narrower than the walls, which the report says; keep the axis out of
  the part or out of the zone with `keep_out`.

**The blend** mixes the two types' formulas, each divided by its own mean
steepness, by the weight. Its wall counts the gradient of the mix, the
change of the weight included, so it stays even through the transition.
Halfway the structure is neither type, and depending on the two its
passages can be narrower there, so look at the transition in MurmelCraft
first; a transition over one or two cells is a good start.

**Nothing is limited silently.** A grading that lets a wall vanish or fill
its cell is made as asked and reported with the place: `the wall is gone
(-0.21) near [19.8, 0.4, 2.1]`. A cell size of zero or below cannot be
drawn and is refused with the place. `porous.inspect`, `porous.cell` and
`porous.body` report:

| Key (`graded` in `porous.inspect`, `[grade]` in the reports) | Meaning |
|---|---|
| `problems` | what is not as it should be, with its place |
| `thickness` | the thinnest and thickest wall (a network: how much its struts grow), each with its place |
| `cell_x`, `cell_y`, `cell_z` | the smallest and largest cell along x (or r), y (or round the axis) and z |
| `farthest_from_asked` | sizes by formula: the axis, the size asked for, the size there and its place |

Inside a housing they count the places inside it, ports' free spaces and
keep-outs left out.

`porous.grade` changes one zone and writes the file anew: what is given
(`thickness`, `cell`, `blend`, `around`, `datums`) takes the place of what
is there, `null` takes it away, what is left out stays. The command line
has short forms for straight and smooth curves (`--wall`, `--cell`),
formulas (`--wall-formula`, `--cell-formula`), `--around N` and
`--blend TYPE:AXIS=A..B`.

## In a housing

```sh
kofl porous house core.toml can.stl housed.toml      # finds the openings, adds housing, ports and join
kofl porous body housed.toml solid.stl --report solid.toml
```

`porous.house` reads the housing's surface, an STL (in millimetres unless
`--units cm|m|in`) or a STEP file (which carries its unit), and decides
what it is:

- `kind = "solid"`: the housing itself, a metal part with openings. Its
  inside is found by a walk from outside that may not pass a port; if it
  gets in, an opening is not given as a port and POR003 says from where.
- `kind = "flow"`: the space inside it, where the fluid is. `wall` puts a
  wall of that thickness round it, open at the ports; without one only the
  structure is made.

The openings are the holes in the flat faces of a solid, or the flat faces
of a flow space; the two that lie farthest apart (or all bore ends) become
ports. The tool lists every opening it found, so a missing one can be
added by hand. Then it writes the file:

```toml
format = "koflcraft.porous"
format_version = "1.1"

[housing]
file = "can.stl"             # as seen from this file
units = "mm"                 # an STL's unit; mm when left out
kind = "solid"               # or "flow", with wall = 2.0

[[housing.port]]
name = "inlet"
role = "inlet"               # optional
at = [0.0, 0.0, 0.0]         # the middle of the opening
out = [0.0, 0.0, -1.0]       # out of the housing
radius = 20.0                # to the farthest point of its rim
clear = 5.0                  # free space before the structure (0 when left out)
across = "housing"           # the housing's whole width, or "port": the port's
passage = "a"                # which passage it feeds: a, b, or both (when left out)
seal = 1.0                   # the layer that closes the other passage there

[[zone]]
name = "core"
fill = { box = { min = [0, 0, 5], max = [40, 40, 55] } }          # optional: only here
keep_out = [ { cylinder = { from = [0, 0, 0], to = [0, 0, 60], radius = 3 } } ]

[zone.generator]
# ...

[zone.join]
fillet = 0.5                 # radius where the walls meet the housing
ramp = { band = 2.5, to = 0.8 }   # walls grow to 0.8 over the last 2.5 (networks: add = 0.4)
skin = 0.3                   # a closed layer on the housing's wall
fill_below = 0.3             # honeycombs: fill rim channels open by less than this share
```

A zone without a `join` gets the usual one from `porous.house`: a fillet
of a tenth of the cell and a ramp to twice the wall for a TPMS, a skin of
three walls and `fill_below = 0.3` for a honeycomb. A structure without a
`frame` starts at the first port, a honeycomb's channels along the way in.

**Two fluids.** The wall of a TPMS sheet separates two passages. A port
with `passage = "a"` has the other one closed by a layer of `seal`
thickness behind its free space; give two ports `a` and two ports `b` and
the report says whether the fluids stay apart. On a honeycomb the same
layer plugs every second channel (squares and rectangles by turns,
triangles pointing down, every third hexagon): `a` at the inlet and `b`
at the outlet make a wall-flow filter.

**How it is joined.** All of it is one solid field. With *w* the distance
to the housing's wall and *s* the structure's field, the solid is the
exact round union max(r, min(w, s)) − |(max(r − w, 0), max(r − s, 0))| of
radius r, *s* made thicker by the ramp (as far as the grading has not
already) and *w* less the skin, cut to the
housing's inside, which reaches into the metal, so that housing and
structure overlap and no seam is left. The distance is exact to the
triangles, the side by the generalized winding number, so small gaps in an
STL do no harm.

**The solid.** `porous.body` samples the field on a grid and writes the
closed surface of housing and structure together as one STL, in file units
and the housing's coordinates. `--resolution` is the number of grid cubes
along the shortest period; without it about 2.5 cubes span a wall, as far
as the limit of 2^24 nodes allows. The report says how many
(`cubes_per_wall`); below 1.5 a wall may have holes. A 400 cpsi, 4 mil
monolith reaches the limit at about 10 mm; larger ones wait for the
sweep of stage 5. Sharp edges of the housing are rounded by about half a
grid cube.

| Key | Meaning |
|---|---|
| `ok`, `problems` | whether all is well, and what is not, with its place |
| `solid_parts`, `[[loose]]` | 1 when everything hangs together; parts that hang on nothing |
| `[[fluid]]` | each passage (`a`, `b`, `both`), its separate spaces, volume and the ports it reaches |
| `[[pocket]]` | fluid that reaches no port: trapped powder or slurry |
| `filled_pockets`, `dropped_bits` | crumbs of at most 64 grid nodes that were filled or left out |
| `solid_volume`, `inside_volume`, `fluid_volume`, `porosity` | the solid written; the housing's inside up to its ports |
| `wetted_area`, `area_density`, `hydraulic_diameter` | of the housing's inside |

Two fluids that meet, a port no fluid reaches and a passage that reaches
one port only are problems too. A gyroid sheet of 5 mm cells and a 0.4 mm
wall in a can of 40 mm bore and 60 mm length: 6.2 million triangles in
28 s on four cores, 2.0 cubes across a wall, one solid, both passages from
port to port, porosity 0.731.

Not yet: several zones made into one solid at a time, a second closed body
as `fill` or `keep_out`, ports taken from a housing's patch names, 3MF.

## Unit cells

```sh
kofl porous cell FILE.toml CELL.stl --cells 2 --resolution 32 --report CELL.toml
```

The solid of `cells` periods along each lattice axis (honeycombs: x and y,
plus a piece of `--length`) in the zone's lattice frame, as a binary STL
in file units: the walls and the caps on the box faces, a closed surface.
`--resolution` is the number of grid cubes along the shortest period. The
grid is limited to 2^24 nodes.

A graded zone does not repeat, so it gives a piece instead: `cells` cells
of the generator's size from the lattice's origin, with what the grading
makes there; in a cylindrical frame `cells[0]` cells to every side of the
axis.

The report (TOML, also in the tool's result):

| Key | Meaning |
|---|---|
| `closed`, `open_edges` | every edge used by two triangles in opposite directions (the tool refuses to write a cell that is not, POR002) |
| `solid_volume`, `solid_fraction`, `porosity` | from the closed surface (divergence theorem) |
| `wetted_area`, `area_density` | the walls only, not the caps; per box volume |
| `hydraulic_diameter` | 4 × fluid volume / wetted area |
| `[sheet]` | the wall set, the mid-surface area, the measured mean wall (solid volume / mid-surface area) and its deviation |
| `[honeycomb]` | measured open frontal area, hydraulic diameter and geometric surface area beside the closed forms (not of a graded zone) |
| `[grade]` | of a graded zone: the walls and cells it got, see [Grading](#grading); the wall set of `[sheet]` is then the mean of the graded wall |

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
and without fillets, match the closed forms; every cell is closed. In
housings made in the test (`tests/housing.rs`): distance and side of a
box equal the closed form; the openings of cans, cylinders and boxes are
found; a gyroid in a can, also one of sheet metal thinner than the grid,
is one closed solid with both passages from port to port; the same
cylinder as a flow space with a wall gives the can's solid within 1 %; in
a box with four ports two fluids stay apart, and meet without the seals;
a square honeycomb in a round can is one solid, open or plugged by turns.
Graded (`tests/grading.rs`): webs of a honeycomb stand where the integral
of 1 / L says and are as thick as the profile; sheets keep their wall
through graded, solved and cylindrical cells and through a blend; the
solver finds the gradient of a harmonic field and leaves no trace of the
grid; cells close round an axis without a seam; a blend is one type before
and the other after; distances are true in a turned zone; a vanishing wall
is said with its place; the graded cold plate is one closed solid with
both passages from port to port.

## MurmelCraft

MurmelCraft uses the same crate, pinned by commit, for its live preview
(stage 2) and to read, edit and write the same file (`parse`, `check`,
`write`). A `Lattice` is a zone with its phases found for the region it
fills (`Lattice::in_housing`, `Lattice::piece`, `Lattice::alone`). The
preview ray-casts the field on the GPU with WGSL from `mesh_porous::wgsl`:
`shader(lattice)` generates `porous_raw(X, Y, Z)` from the type's formula
(or yours) and adds the library with `porous_solid(p, pz)`;
`params(lattice)` packs every number into the uniform `Porous`, so a
slider changes only the uniform. In a housing `housed_shader(lattice)`
gives `porous_solid` the joined field, with the housing's grid as a 3D
texture (`grid_texels`) and `housing_params`. Of a graded zone the code
holds which curves there are and the formulas, the uniform `PorousGrade`
(`grade_params`, bound as `pg`) their numbers and the integrated phases,
and the texture `porous_phases` the solved ones (`phase_grid`);
`porous_shortest(p, pz)` is the cell at a point, for the ray's steps. The GPU
takes the gradient by central differences where the CPU uses dual numbers;
the two agree to about 1e-4 of the cell size.
