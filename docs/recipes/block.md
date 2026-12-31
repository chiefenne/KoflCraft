# Block-structured meshes

Part of the [Recipes](../recipes.md): short command sequences for the
block mesher. The inputs, templates and tools are described in
[block-mesher.md](../block-mesher.md); pictures of complete cases are on
the gallery page [Block-structured meshes](../gallery/block.md).
`kofl` is `target/release/kofl`; every tool reads one JSON file, and
outputs must not exist yet (IO005: rename or delete
the old one, or add `--overwrite`).

| # | Recipe |
|---|---|
| 37 | [Mesh a template](#block-template) |
| 44b | [Smooth the grid and let the wall nodes slide](#block-smooth) |
| 48 | [Edit a topology: split, recount, move](#block-edit) |
| 71 | [Split a flat corner into three blocks](#triangle-split) |
| 76 | [Look at the blocks: colour by block and explode in MurmelCraft](#explode-blocks) |
| 176 | [Let KoflCraft propose the blocks of a pipe, look, confirm](#propose-blocks) |
| 180 | [Block a coil or a ring that has no opening](#propose-coil) |
| 187 | [Block a sector of a part of revolution](#propose-sector) |
| 190 | [Block a sector whose section has a fillet, with a wall spacing](#propose-rounded-sector) |
| 199 | [Block a re-entrant bowl: a rounding beside a sharp rim, a rounded lip, a wide torus](#propose-reentrant-bowl) |
| 203 | [Block a half model: a part of revolution cut by one plane through its axis](#propose-half-model) |
| 204 | [Block a sector of a ring: a part of revolution that does not reach its axis](#propose-ring-sector) |
| 206 | [Name the axis of a half model whose walls do not say it](#propose-half-model-axis) |
| 209 | [Block a whole part of revolution: no opening, no cut face](#propose-whole-part) |
| 211 | [Block a pipe with a chamber on its axis: the revolved stretch is cut off](#propose-revolved-stretch) |
| 242 | [Mesh a finned pipe with water, metal and air, and solve it](#finned-pipe-cht) |
| 293 | [Block a round T-junction from its STL](#tee-proposed) |

---

<a id="block-template"></a>
## 37. Mesh a template

Write the topology from a template, then build the grid:

```json
{"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.3,
            "core_cells": 12, "radial_cells": 22, "axial_cells": 30,
            "wall_spacing": 0.00015},
 "output": "pipe.json"}
```

```
kofl call block.template --input template.json
kofl mesh pipe.json pipe-mesh --paraview --gmsh
```

`pipe-mesh/` holds `foehncraft.vtkhdf` (for FoehnCraft and MurmelCraft),
`report.json`, `mesh-evidence.json` and `settings.json`; `--gmsh` adds
`mesh.msh` and `--paraview` adds `volume.vtu` (with the cell fields
`BlockId`, `I`, `J`, `K`). Templates: `channel`, `pipe_ogrid`,
`elbow`, `airfoil_cgrid`, `multi_element_airfoil`, `finned_pipe` (water,
metal and air in one mesh, with its FoehnCraft case), `triangle`,
`tetrahedron` ([block-mesher.md](../block-mesher.md#templates)).

What to read in `report.json`: `summary.inverted_faces` (must be 0),
`min_scaled_jacobian` (1 is a box, near 0 a collapsed cell),
`max_aspect_ratio`, and per block `blocks[]`.

<a id="block-smooth"></a>
## 44b. Smooth the grid and let the wall nodes slide

`kofl mesh` smooths the grid by default: `variational` (since 0.6.0) moves
every node off the boundary, block corners and edges included, to the
minimum of a fold-free energy with orthogonality and first-spacing terms at
the walls, and slides wall nodes on the geometry they lie on. The former
default is `{"kind": "elliptic", "wall_sliding": true}`. For a quick look
without smoothing, name TFI in the settings:

```
echo '{"mesher": {"block": {"kind": "tfi"}}}' > tfi.json
kofl mesh naca.json naca-tfi --settings tfi.json
```

The `settings.json` of every run names the algorithm it used. `report.json` `smoothing.wall_angle_deg` gives the largest
angle between grid line and wall normal before (`max_tfi`) and after
(`max`).

<a id="block-edit"></a>
## 48. Edit a topology: split, recount, move

Each edit reads a topology and writes a new, checked one:

```json
{"topology": "pipe.json", "block": 0, "axis": 2, "at": 10, "output": "pipe-split.json"}
```

```
kofl call block.split_block --input split.json
kofl call block.list --input list.json       # {"topology": "pipe-split.json"}
```

Other edits: `block.set_count`, `block.set_distribution`,
`block.set_edge_curve`, `block.move_vertex`, `block.add_block`,
`block.remove_block`, `block.set_patch`, `block.set_zone` ([block-mesher.md](../block-mesher.md#editing-a-topology)).

<a id="triangle-split"></a>
## 71. Split a flat corner into three blocks

Let the trigger decide (it splits where a corner reaches 150° and the
optimised grid gets measurably better):

```json
{"topology": "wedge.json", "output": "wedge-split.json"}
```

```
kofl call block.optimize_layout --input optimize.json
```

`result.layout.triangle_splits` lists what was `kept` (block, vertex,
corner angle, worst angle before and after) and what was `skipped`, with
the reason. `"triangle_splits": false` runs the optimiser alone.

Split by hand (any corner of 120° or more):

```json
{"topology": "wedge.json", "output": "wedge-hand.json", "block": 0, "vertex": 1}
```

```
kofl call block.split_triangle --input split-by-hand.json
```

Limits: one layer of blocks (2-D extruded topologies). The tetrahedron
and prism templates are standalone shapes; a tetrahedron is not yet
injected into a larger 3-D topology.

<a id="explode-blocks"></a>
## 76. Look at the blocks: colour by block and explode in MurmelCraft

Open the grid's `volume.vtu` (it carries `BlockId`) in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft) and choose
**Colour by: Category** and **Explode** in the toolbar; the number beside
Explode sets how far the blocks move. 2-D meshes stay in their plane.

Headless, as the gallery does it (`murmel run --script shot.json`):

```json
[{"tool": "mesh.open", "input": {"path": "pipe-mesh/volume.vtu"}},
 {"tool": "display.color_by", "input": {"by": "category", "field": "BlockId"}},
 {"tool": "display.explode", "input": {"factor": 0.35}},
 {"tool": "view.standard", "input": {"view": "front_right"}},
 {"tool": "view.fit", "input": {}},
 {"tool": "export.image", "input": {"path": "pipe-exploded.png", "width": 1600, "height": 1000, "scale": 2, "theme": "light"}}]
```

Needs MurmelCraft with `display.explode` (MurmelCraft PR #124). To make
every gallery picture again:
`MURMEL=/path/to/murmel python3 tools/gallery/block_gallery.py target/release/kofl target/gallery`.

<a id="propose-blocks"></a>
## 176. Let KoflCraft propose the blocks of a pipe, look, confirm

For a part that is one pipe from an inlet to an outlet (straight, bent,
with a reducer, square to round, a square duct with a mitre, or a duct
with another section: half round, L-shaped, a slot) you need no
template. The STL needs its patch map with the roles inlet, outlet and
wall, as for every `kofl mesh` (recipe 30 or 62 writes one).

```
kofl mesh duct.stl plan --mesher block --plan
```

Open `plan/blocks.svg`: the part from four sides with the block edges on
it (solid in view, dashed behind the surface) and a line per region, for
example `0: 25 blocks, layout ogrid (pipe, 100 % of the volume), quality
0.81 (good)`. Quality is the smallest scaled Jacobian of a trial grid; a
yellow region is kept but flagged (0.2 to 0.4), an orange one is not
blocked and its line says why. Nothing is meshed yet.

If the blocking is right, confirm and grid it:

```
kofl mesh plan/blocks.json duct-mesh --confirm
```

Without `--confirm` the proposal is refused and the message names the
picture.

The layout of a region is the best of those measured for it: `ogrid`
(round sections) and `h_block` (four sharp corners) are the templates,
`cross_field` is found from the section itself and is the layout of a
section without a template, for example `0: 4 blocks, layout cross_field
(pipe, 100 % of the volume), quality 0.85 (good)` for a half-round duct.
The line gives what the others reached: `other layouts: ogrid (0.50)`
under a slot, where the cross-field layout wins with 0.80. To try another
layout of a region, edit `mesher.layouts` in `plan/settings.json` and
propose again:

```json
{"mesher": {"default": "block", "layouts": {"0": "ogrid"}}}
```

```
kofl mesh duct.stl plan-2 --plan --settings plan/settings.json
```

Finer blocks: `--level medium` or `fine` (24 or 32 cells around a
section; 16 by default). A wall spacing: `"layers": {"first_height":
0.01, "growth": 1.2}` in the settings (the height of the first cell in
model units; a pipe of diameter 1 with a 90° bend then has 5,632 cells
instead of 1,536, and the proposal takes about twice as long because its
trial grid has the wall cells). The spacing is set on the block edges
that leave the wall and holds on every grid line between them, also where
a block is thicker in its middle (under the arc of a half round);
`proposal.json` has what each region reached under `gate.wall_spacing`,
and the region's line says `wall cells up to … tall (… asked)` when a wall
cell came out more than 1.5 times as tall. Single counts and spacings are
set on `plan/blocks.json` with the tools of recipe 48 before you confirm.

A part with a junction or a chamber is blocked only in its pipes (the
result says "proposed blocking of a part of the domain"), and `--confirm`
does not grid it: mesh such a part with `kofl mesh part.stl out --mesher
auto`.

<a id="propose-coil"></a>
## 180. Block a coil or a ring that has no opening

A tube that closes on itself (a cooling coil, a ring line) has no inlet
and no outlet, and needs none. Its patch map has walls only;
`patch.propose` writes it for a bare STL:

```
kofl call patch.propose --input propose.json    # {"surface": "coil.stl", "output": "coil.patches.json"}
kofl mesh coil.stl plan --mesher block --plan --patches coil.patches.json
```

`plan/blocks.svg` then has one line, for example `0: 145 blocks, layout
ogrid (pipe that closes on itself, 100 % of the volume), quality 0.81
(good); other layouts: cross_field (0.84)`: the blocks run once round
the loop and the last ones end on the first, so nothing is left open
inside. Confirm and grid as in recipe 176:

```
kofl mesh plan/blocks.json coil-mesh --confirm
```

The mesh has one boundary, the wall (8,112 hexahedra for a coil of five
lobes, 35 diameters long, at the default 16 cells around; the proposal
takes about 30 s, the grid 2 s). A part without openings that is no
closed tube (a pipe whose caps are walls) is refused at once with what
to do: give it an inlet and an outlet with `patch.set_role`.

<a id="propose-sector"></a>
## 187. Block a sector of a part of revolution

A bowl or a chamber that is a body of revolution is often meshed as one
sector, cut between two planes through its axis. The two cut faces are
symmetry planes, everything else is wall; the sector needs no inlet and
no outlet. For a bare STL, `patch.propose` finds the two cut faces by
itself, wherever the axis lies and whatever the angle:

```
kofl call patch.propose --input propose.json   # {"surface": "sector.stl", "output": "proposed.patches.json"}
kofl call patch.set_role --input head.json     # {"surface": "sector.stl", "patches": "proposed.patches.json", "name": "zmax", "role": "wall", "output": "sector.patches.json"}
kofl mesh sector.stl plan --mesher block --plan
```

The result of `patch.propose` says what it found, in `proposal.sector`
(the axis, the angle, how many sectors make the part) and in words in
`proposal.next`: `The part looks like one of 8 sectors of 45° of a body
of revolution about the line through (0, 0, -0.6898) along (0, 0, 1):
its cut faces symmetry_1 and symmetry_2 are proposed as symmetry planes,
one patch each. If they are walls after all, change them with
patch.set_role. Give zmax a role with patch.set_role (...)`. A flat face
on the bounding box, here the bowl's flat head `zmax`, gets no role from
a proposal: it could be a wall or an opening, so you say which.
`kofl mesh` picks up `sector.patches.json` beside `sector.stl` by
itself.

A result without `sector` means the cut faces were not found: a ring
that does not reach its axis (recipe 204), two cut faces that are not
alike. Then give each one the role `symmetry` by hand: with
`patch.set_role` where the proposal has it as a patch of its own, else
with `patch.select_plane` (a point and the normal of the face, a name of
its own, role `symmetry`). A half model, with both cut faces in one
plane, is recipe 203.

`plan/blocks.svg` then has one line, for example `0: 8
blocks, layout cross_field (sector blocked round its axis, 100 % of the
volume), quality 0.59 (good)`. Seen from above, the blocks at the axis
are a kite with two blocks outside it, so none of them collapses on the
axis. Confirm and grid as in recipe 176:

```
kofl mesh plan/blocks.json sector-mesh --confirm
```

The mesh has the walls, the head as a wall patch of its own (`zmax`)
and one symmetry patch for each cut face (`symmetry_1`, `symmetry_2`: a
flow solver wants a symmetry boundary flat). The proposal takes well under a second. Ask for a wall spacing as for any
proposal (`{"layers": {"first_height": 0.01, "growth": 1.2}}` in
`settings.json`, then `--settings`): 6,928 hexahedra for a bowl sector 4
wide, the most skewed face at 0.22 (`gate.max_skewness` in
`plan/proposal.json`, measured as a flow solver measures it). With bumps
on its wall the same bowl has 7,528 hexahedra and the line ends with
`skewness up to 1.17 (a solver warns above 0.9)`: four cells span the
turn of a wall that waves. A finer level puts more cells along the turn:
`--level medium` gives 11,130 hexahedra and 0.52, `--level fine` 14,624
and 0.36. A section with a fillet: recipe 190.

<a id="propose-rounded-sector"></a>
## 190. Block a sector whose section has a fillet, with a wall spacing

A bowl whose floor meets its wall in a fillet is blocked by the commands
of recipe 187: the fillet counts as a corner of the section, with the
layout's corner on the fillet itself. Such a section is proposed with two layouts:
`cross_field`, and `cross_field_ring` with a ring of thin blocks along
the wall. Ask for the wall spacing in `settings.json` before you propose:

```
{"layers": {"first_height": 0.01, "growth": 1.2}}
```

```
kofl mesh sector.stl plan --mesher block --plan --patches sector.patches.json --settings settings.json
```

`plan/blocks.svg` then reads, for a bowl sector of 45° with radius 4 and
a fillet of 0.5: `0: 22 blocks, layout cross_field_ring (sector blocked
round its axis, 100 % of the volume), quality 0.46 (good), wall cells up
to 0.0223 tall (0.01 asked); other layouts: cross_field (0.27)`. The ring
is recommended because its tallest wall cell is more than 2 times
smaller than that of the plain layout (0.221 on the fillet); without a
wall spacing the plain layout has the better quality and is recommended.
To take the other one, change `"0": "cross_field_ring"` under
`mesher.layouts` in `plan/settings.json` to `"0": "cross_field"` and
propose again into a new folder with `--settings plan/settings.json`
(8 blocks, quality 0.27, kept and flagged). Confirm and grid:

```
kofl mesh plan/blocks.json sector-mesh --confirm
```

The proposal takes about 7 s (both layouts are trial gridded with the
wall spacing), the grid 5 s: 11,984 hexahedra, the most skewed face at
0.33 and no cell more than 2.8 times the volume of its neighbour (as
FoehnCraft's `foehn mesh` reads it back). Roundings that are no plain
fillets: recipe 199.

<a id="propose-reentrant-bowl"></a>
## 199. Block a re-entrant bowl: a rounding beside a sharp rim, a rounded lip, a wide torus

A piston bowl that turns back under its rim has roundings that are no
plain fillets: a small one right beside the sharp rim, a rounded lip
that turns the other way, and a torus too wide to show as one corner.
They are corners of the section all the same, found without a setting:
the rim and its rounding one each, the lip one, the torus one. The
commands are those of recipe 187, here with the wall spacing of recipe
190 (without one: below):

```
{"layers": {"first_height": 0.05, "growth": 1.3}}
```

```
kofl call patch.propose --input propose.json   # {"surface": "sector.stl", "output": "proposed.patches.json"}
kofl call patch.set_role --input head.json     # {"surface": "sector.stl", "patches": "proposed.patches.json", "name": "zmax", "role": "wall", "output": "sector.patches.json"}
kofl mesh sector.stl plan --mesher block --plan --settings settings.json
```

`plan/blocks.svg` then reads, for a bowl sector of 45° with its rim at
the radius 4, roundings of 0.25 and 0.2 and a torus of 0.8: `0: 22
blocks, layout cross_field_ring (sector blocked round its axis, 100 % of
the volume), quality 0.51 (good); other layouts: cross_field (0.21)`.
`plan/proposal.json` has `section.corners: 6`: the two ends on the axis,
the rim, its rounding, the lip and the torus. The section is three
blocks; the ring along the wall adds one per wall side, and the blocks
at the axis are split as in recipe 187. Confirm and grid:

```
kofl mesh plan/blocks.json sector-mesh --confirm
```

The proposal takes about 4 s, the grid 3 s: 2,304 hexahedra, no
inverted face, the largest non-orthogonality 44°, the most skewed face
at 0.42 and no cell more than 8 times the volume of its neighbour (1.2
in the mean; as FoehnCraft's `foehn mesh` reads it back). The ring is
0.09 thick on this bowl, thinner than two cells of the spacing grown by
1.3, so it has two cells of 0.046 across: the first cell at the wall is
the one asked for to a tenth (`gate.wall_spacing.median`: 0.045). The
largest step in size (`gate.max_growth`: 9) is where the rim and its
rounding lie close: the block under the head ends there in a tip 0.15
wide. A spacing far below the ring's thickness (0.01 with a growth of
1.2) takes about 90 s to propose: 13,216 hexahedra, quality 0.46, and
the line ends with `skewness up to 1.09 (a solver warns above 0.9)`.

Without a wall spacing (no `--settings`) the proposal takes about a
second and the plain layout is the one recommended: `0: 8 blocks, layout
cross_field (sector blocked round its axis, 100 % of the volume),
quality 0.63 (good); other layouts: cross_field_ring (0.53)`. Its grid
at the default level is a first look of 64 hexahedra (largest
non-orthogonality 42°, most skewed face at 0.23, as `foehn mesh` reads
it back); `--level medium` and `--level fine` give 0.50 in one to two
seconds. A thin disc with a half-round rim is
blocked by the same commands (two corners on the half round, one block
in the section). A rim that is a knife edge is not: the picture and
`proposal.json` say that one of its corners turns by far more than a
quarter turn.

<a id="propose-half-model"></a>
## 203. Block a half model: a part of revolution cut by one plane through its axis

Half a bowl, half a tank, half a chamber: a body of revolution cut by
one plane through its axis. The cut face is the symmetry plane,
everything else is wall, and the part needs no inlet and no outlet. No
axis is typed in: KoflCraft finds the line in the cut plane that the
walls turn about. The commands are those of a sector (recipe 187):

```
kofl call patch.propose --input propose.json   # {"surface": "half.stl", "output": "proposed.patches.json"}
kofl call patch.set_role --input head.json     # {"surface": "half.stl", "patches": "proposed.patches.json", "name": "zmax", "role": "wall", "output": "half.patches.json"}
kofl mesh half.stl plan --mesher block --plan
```

`patch.propose` writes the cut face as the patch `symmetry` with the
role symmetry and says what it found in `proposal.sector` (the axis,
`angle_deg` 180, `count` 2, `patches` with the one name) and in words in
`proposal.next`: `The part looks like half of a body of revolution about
the line through (0, 0, -0.6898) along (0, 0, 1): its cut face symmetry
is proposed as a symmetry plane. If it is a wall after all, change it
with patch.set_role. Give zmax a role with patch.set_role (...)`. The
flat head `zmax` is a face on the bounding box and gets no role from a
proposal, as for a sector; half a tank with domed ends has no such face,
and its proposal is complete as it is (`Every patch has a role`). With a
map written by hand, give the cut face the role `symmetry` and every
other patch `wall`.

`plan/blocks.svg` then has one line, for example `0: 16 blocks, layout
cross_field (half model blocked round its axis, 100 % of the volume),
quality 0.78 (good)`: the blocks of a sector carried through half a
turn, with the kite at the axis. `plan/proposal.json` has the axis under
`sector` (`axis_point`, `axis_direction`, `half_model`, and `revolved`,
the share of the walls that is a surface of revolution about the axis).
Confirm and grid as in recipe 176:

```
kofl mesh plan/blocks.json half-mesh --confirm
```

The half bowl 8 wide takes 0.3 s to propose and 0.1 s to grid (224
hexahedra; read back by FoehnCraft: no inverted face, largest
non-orthogonality 16.6°, largest skewness 0.17). With a wall spacing
(`{"layers": {"first_height": 0.01, "growth": 1.2}}` in `settings.json`,
then `--settings`) it has 26,880 hexahedra, quality 0.66, and takes 14 s
to propose and about as long to grid; FoehnCraft reads it back with
47.3° and 0.20. Half a tank with domed ends (22 blocks): the trial grid
of the default level is coarse on the domes and misses 12 % of the
volume, `--level medium` 3 %, `--level fine` 1.4 %.

What makes a part a half model, for `patch.propose` and for the
blocking alike:

- its walls turn about one line in the cut plane (found from the
  directions the walls face: every one of a surface of revolution points
  at its axis);
- at least half of the walls that can tell (all but flat faces square to
  the line) are a surface of revolution about it. A bowl with small
  bumps on its wall is still a half model (bumps of 0.06 on the bowl
  above: 74 %); `revolved` then says how much of the wall is round;
- the cut face lies on both sides of the line. A sector with only one
  of its two cut faces marked is not half of anything, and the refusal
  says so.

When the blocking refuses a part with one symmetry plane, its message
names the sign that is missing: `A part with one symmetry plane is
blocked round its axis as a half model when its walls turn about a line
in that plane: here 23 % of them are a surface of revolution about the
best such line, and 50 % are needed. When the part is a half model all
the same (bumps, pockets), name its axis in the settings: mesher.axis
{"point": [0, 0, -0.66912], "direction": [0, 0, 1]}, a line in the
symmetry plane (...). A sector cut out between two planes needs the role
symmetry on both of its cut faces`. Naming the axis is recipe 206.

Half a ring, a half model that does not reach its axis, is recipe 204.
Not blocked yet: a mirror-symmetric part that is not
a body of revolution (half a duct with its flow: block it as a sweep,
recipe 176), a full body of revolution without a cut. A wall of flat
facets wider than 30° round the axis (fewer than 12 round a full
circle) is not read as round.

<a id="propose-ring-sector"></a>
## 204. Block a sector of a ring: a part of revolution that does not reach its axis

A ring chamber, a gallery, a groove: a quarter or an eighth of it cut
out between two planes through the axis, or half of it cut by one. The
two cut faces are symmetry planes and everything else is wall, as for a
sector that reaches the axis (recipe 187). The one difference is the
first step: `patch.propose` cannot tell the cut faces of a ring from the
two ends of a bent pipe, so it names them and you give them the role:

```
kofl call patch.propose --input propose.json    # {"surface": "ring.stl", "output": "proposed.patches.json"}
kofl call patch.set_role --input one.json       # {"surface": "ring.stl", "patches": "proposed.patches.json", "name": "opening_1", "role": "symmetry", "output": "one.patches.json"}
kofl call patch.set_role --input two.json       # {"surface": "ring.stl", "patches": "one.patches.json", "name": "opening_2", "role": "symmetry", "output": "ring.patches.json"}
kofl mesh ring.stl plan --mesher block --plan
```

The cut faces of a ring with a round section come out as `opening_1` and
`opening_2`. Flat cut faces on the bounding box come out as box sides:
half a ring with a square section has `ymin` and `ymin_2` for its two
cut faces, which lie in one plane, and `zmin` and `zmax` for its flat
bottom and top, which get the role `wall`. `proposal.next` lists the
patches that still need a role.

`plan/blocks.svg` then has one line, for a quarter of a torus `0: 10
blocks, layout ogrid (sector blocked round its axis, 100 % of the
volume), quality 0.81 (good); other layouts: cross_field (0.84)`: a
round section has no corners and gets the O-grid of a round pipe, its
ring sides along the axis and across it. A section with corners gets
the layouts of a sector: half a ring with a square section is `4 blocks,
layout h_block (half model blocked round its axis, 100 % of the volume),
quality 1.00 (good)`, with the axis read from its walls as in recipe
203. Confirm and grid as in recipe 176:

```
kofl mesh plan/blocks.json ring-mesh --confirm
```

The quarter torus (radius 2, section radius 0.5) takes 2.1 s to propose
and 0.2 s to grid: 864 hexahedra, read back by FoehnCraft with no
inverted face, a largest non-orthogonality of 8.3° and a largest
skewness of 0.16. The half ring with a square section takes 0.3 s: 512
hexahedra, 1.7° and 0.02. With a wall spacing (`{"layers":
{"first_height": 0.01, "growth": 1.2}}` in `settings.json`, then
`--settings`) the torus has 3,168 hexahedra with wall cells of 0.0099
(quality 0.82; FoehnCraft: 10.8° and 0.26) and the half ring 25,088
with wall cells of 0.0100 (1.00, 18 s to propose; 2.8° and 0.03).

Also blocked this way (a quarter each, default level): a square section
with fillets (2 blocks, 0.89), a D (8 blocks, 0.84), an L (6 blocks,
1.00), an ellipse (8 blocks, 0.85), a section that changes round the
axis (a square whose outer side waves: 0.98). Not blocked: a round
section drawn with fewer than 14 flat pieces, whose points count as
corners.

If the ring has an inlet and an outlet on its two end faces, it is a
bent pipe and not this: recipe 176.

<a id="propose-half-model-axis"></a>
## 206. Name the axis of a half model whose walls do not say it

A half model whose wall is bumps or pockets for more than half (a
chamber whose bowl has eight bumps round it, a part with many pockets)
is refused by recipe 203: too little of its wall turns about the line
that KoflCraft finds, so it does not take that line for the axis on its
own. Name the axis in the settings and the part is blocked round it.
The map is that of recipe 203 (the cut face `symmetry`, the rest
`wall`). Without an axis the refusal ends with the line it found, in
the form of the setting:

```
kofl mesh half.stl plan --mesher block --plan
# ... here 23 % of them are a surface of revolution about the best such
# line, and 50 % are needed. When the part is a half model all the same
# (bumps, pockets), name its axis in the settings: mesher.axis
# {"point": [0, 0, -0.66912], "direction": [0, 0, 1]}, a line in the
# symmetry plane (these numbers are the best line found here: check them
# against the part) ...
```

Check the line against the part (take it from the CAD if you can: an
axis off the part's own by 0.5 % of its size is not blocked) and put it
in a settings file, `axis.json`:

```json
{"mesher": {"default": "block", "axis": {"point": [0, 0, -0.66912], "direction": [0, 0, 1]}}}
```

```
kofl mesh half.stl plan --mesher block --plan --settings axis.json
kofl mesh plan/blocks.json half-mesh --confirm
```

The point is any point of the axis and the direction either way along
it. The line must lie in the cut plane: a direction within 1° of it and
a point within 1 % of the part's size are taken as rounding and laid
into the plane; more is refused, with both numbers (`the direction
given leaves that plane by 5.0° and the point by 0.000 (up to 1° and
0.092, 1 % of the part's size, are taken as rounding)`). A line beside
the cut face, so that the face lies on one side of it, is refused too.
With `block.propose` the same object is the input `axis`.

`plan/blocks.svg` then says where the axis came from: `0: 16 blocks,
layout cross_field (half model blocked round the axis the settings
name, 100 % of the volume), quality 0.77`. `plan/proposal.json` has
`sector.axis_from` `settings` and, beside the named line, `walls_axis`,
the best line the walls give with the share that turns about it (0.23
here). `plan/settings.json` keeps `mesher.axis`, so a rerun with it
blocks round the same line; a proposal whose axis was found from the
walls writes none.

The half bowl 8 wide with eight bumps of 0.25 takes 0.5 s to propose and
0.3 s to grid: 224 hexahedra, read back by FoehnCraft with no inverted
face, a largest non-orthogonality of 20.9° and a largest skewness of
0.15. With bumps of 0.1 and of 0.4 the quality is 0.78 and 0.76. With a
wall spacing (`"layers": {"first_height": 0.01, "growth": 1.2}` added to
`axis.json`) the bowl with bumps of 0.25 has 27,520 hexahedra and
quality 0.53, takes 92 s to propose and as long to grid, and its thin
wall cells over the bumps are skewed: the picture says `skewness up to
5.88 (a solver warns above 0.9)`, and FoehnCraft reads it back with no
inverted face but 320 faces above 70° of non-orthogonality. Bumps of
0.06 with the same spacing take 8 s, quality 0.64 and a skewness of
0.76: deep bumps under thin wall cells are a limit of the sector
blocking, whether the axis is named or found.

If the blocking fails about a named axis, the region's reason says that
the axis came from the settings and gives the best line the walls give,
to compare: `... The axis is the one the settings name (mesher.axis): a
line off the part's own axis by a few thousandths of its size already
puts block corners off the wall; the best line the walls give is
{"point": [0, 0, -0.68981], "direction": [0, 0, 1]} (100 % of the walls
that can tell turn about it)`.

`mesher.axis` names the axis of a half model or of a whole part of
revolution (recipe 209). On a part with an inlet or an outlet, with two
symmetry planes (a sector: its axis is the line the planes meet in), or
with a hole through it (a ring, a coil: a closed tube) it is refused with
the reason, and the polyhedral and auto meshers refuse it too.

<a id="propose-whole-part"></a>
## 209. Block a whole part of revolution: no opening, no cut face

A whole bowl, a tank, a dome under a flat head: a body of revolution
that is not cut at all and has no opening. Every facet is wall, and the
part needs no inlet, no outlet and no symmetry face. No axis is typed
in: KoflCraft finds the line its walls turn about, wherever it lies. The
commands are those of a half model (recipe 203):

```
kofl call patch.propose --input propose.json   # {"surface": "whole.stl", "output": "proposed.patches.json"}
kofl call patch.set_role --input head.json     # {"surface": "whole.stl", "patches": "proposed.patches.json", "name": "opening_1", "role": "wall", "output": "whole.patches.json"}
kofl mesh whole.stl plan --mesher block --plan
```

`patch.propose` writes the walls as `walls` and the flat head, a round
plane face like the end of a pipe, as `opening_1` without a role
(`Give opening_1 a role with patch.set_role ...`): make it a wall. A part
without a flat round face (a tank with domed ends) has `walls` alone.
With a map written by hand, give every patch the role `wall`.

`plan/blocks.svg` then has one line: `0: 32 blocks, layout cross_field
(part of revolution blocked round its axis, 100 % of the volume),
quality 0.78 (good)`: the blocks of a sector carried through a whole
turn, the last ones ending on the first, with the kite at the axis.
`plan/proposal.json` has the axis under `sector` (`axis_point`,
`axis_direction`, `whole_part` true, `angle_deg` 360, `axis_from`
`walls`, and `revolved`, the share of the walls that is a surface of
revolution about the axis); the region is `closed` and has no `ends`.
Confirm and grid as in recipe 176:

```
kofl mesh plan/blocks.json whole-mesh --confirm
```

The whole bowl 8 wide takes 0.5 s to propose and 0.3 s to grid: 448
hexahedra, read back by FoehnCraft with no inverted face, a largest
non-orthogonality of 16.6° and a largest skewness of 0.17, as its half.
With a wall spacing (`{"layers": {"first_height": 0.01, "growth": 1.2}}`
in `settings.json`, then `--settings`) it has 53,760 hexahedra and
quality 0.66, and takes 24 s to propose and 23 s to grid; FoehnCraft
reads it back with 47.3° and 0.20.

A part that is no whole part of revolution is refused as a part without
openings, and the message says why: `A part without openings and without
symmetry faces is blocked round its axis as a whole part of revolution
when its walls turn about a line: here 23 % of them are a surface of
revolution about the best line, and 50 % are needed. When the part is
one all the same (bumps, pockets, a ball), name its axis in the
settings: mesher.axis {"point": [0, 0, -0.5857], "direction": [0, 0, 1]}
(...)`. A ball turns about every line through its centre, and the
message says that there is no single line. Name the axis as in recipe
206, in a settings file:

```json
{"mesher": {"default": "block", "axis": {"point": [0, 0, 0], "direction": [0, 0, 1]}}}
```

The point is any point of the axis and the direction either way along
it; the part is blocked round that line whatever its walls say
(`sector.axis_from` `settings`, and `walls_axis` beside it when the
walls give one). Take the line from the CAD when you can: a line off the
part's own axis by 0.2 % of its size puts a block corner off the wall,
and the region is not blocked (the reason says the axis came from the
settings and gives the walls' line).

A pocket or a bump on one side of the part pulls the line the walls
give off the part's own axis (a pocket of 0.3 in the bowl's wall: 0.02),
and the region is then not blocked although the part counts as one of
revolution: its reason ends `The axis is the line the walls turn about,
{"point": [-0.0213, 0, -0.5953], "direction": [0.000462, 0, 1]} (85 %
of the walls that can tell turn about it): pockets or bumps on one side
pull it off the part's own axis (...). Name the axis in the settings
when it is known: mesher.axis`. Named, the bowl with that pocket is
blocked (0.76).

A ring or a coil has a hole through it and stays a closed tube (recipe
180); it refuses `mesher.axis`. Half a part is recipe 203, a sector
recipe 187.

<a id="propose-revolved-stretch"></a>
## 211. Block a pipe with a chamber on its axis: the revolved stretch is cut off

A pipe that steps out into a chamber (and perhaps a wider collector) and
back into a pipe, with a bend at one end or at both, or with a port on
the axis at one end. The STL needs its patch map with the roles inlet,
outlet and wall, as for one pipe (recipe 176), and the commands are the
same:

```
kofl mesh part.stl plan --mesher block --plan
kofl mesh plan/blocks.json part-mesh --confirm
```

`plan/blocks.svg` has a line for the stretch and one for each piece
beyond it, for a stepped chamber between two bends: `0: 72 blocks,
layout cross_field (stretch along the axis cut off and blocked round it,
81 % of the volume), quality 0.80 (good)`, and `1: 48 blocks, layout
joined (pipe, 9 % of the volume), quality 0.78 (good)` for each bend.
`plan/proposal.json` has under `revolved_stretch` the axis (`point`,
`direction`), the share of the walls that turns about it (`revolved`,
`turned`), and its two `ends`, each with the point on the axis and
`cut` true where the part was cut there (false where the stretch reaches
a port on the axis) and, at a cut, `join` (`conformal`, or `interface`
with `join_reason`). The stretch is region 0, of the kind
`revolved_stretch`; the pieces beyond are numbered after it.

The part is cut where its straight pipes end: at the last ring of facet
corners square to the axis before the first facet that does not turn
about it (a bend's first facets turn about it nearly, so the cut lies
just before the bend). The bend's region at the cut takes the stretch's
block faces there as its layout (`joined`), and the two are welded into
one grid with no patch at the cut (recipe 212).

The stepped chamber between two bends (pipes of diameter 1, chamber 2.4,
collector 3.6, 48 facets round) takes 6.1 s to propose and about 2 s
to grid: 5,064 hexahedra, read back by FoehnCraft as valid with the
boundaries walls, inlet and outlet alone, a largest non-orthogonality of
8.8° and a largest skewness of 0.21. On main the same part was a fourth
blocked (the bends): the chamber was a box and remainders.

When the part has no revolved stretch, `revolved_stretch` is `null` and
the part takes the route of pipes as before: no axis that half of the
walls turn about, no step in the stretch that turns about it (a straight
pipe stays a sweep), or no ring of corners square to the axis between
the facets that do not turn about it and the steps. When it has one
that is not blocked, it takes that route too, and `revolved_stretch`
has `blocked` false and a `reason`: a piece beyond holds both the inlet
and the outlet or neither, a piece has no flow potential, or the
stretch itself is not blocked round its axis (`tried` then gives what
each layout reached). A chamber off the pipe's axis, a junction or a
branch is not a revolved stretch.

<a id="propose-joined-cuts"></a>
## 212. See that the cuts of a revolved stretch are joined, or keep one as an interface

The stretch of recipe 211 and the pipes beyond it are one grid: the
pipe at each cut is laid out with the stretch's block faces there (four
kites about the axis and a ring of eight blocks), and its block corners
on the cut are welded onto the stretch's. `plan/proposal.json` says it
under `revolved_stretch`:

```json
"ends": [{"cut": true, "join": "conformal", "point": [0, 0, 0]},
         {"cut": true, "join": "conformal", "point": [7, 0, 0]}],
"joined_gate": {"verdict": "good", "min_scaled_jacobian": 0.793, ...}
```

The regions on the two sides name each other (`"kind": "joined",
"region": 0` at the bend's end), the bend's layout is `joined`, and
`topology.patches` has no `cut_*` patch. A line of block edges through a
cut takes the larger of the two sides' cell counts, so the pipes have
the stretch's 24 cells round where they would have 16 on their own.
`joined_gate` is the trial grid of the whole: 0.79 on the stepped
chamber, its largest growth 1.7 (recipes 213 and 214 have how the
stretch's cells were graded along the axis and across it).

To keep a cut as an interface, choose another layout for the pipe's
region in `plan/settings.json` (the bend beyond the upper cut is region
1 when the stretch is cut at one end) and propose again:

```json
{"mesher": {"default": "block", "layouts": {"1": "ogrid"}}}
```

```
kofl mesh part.stl plan-2 --plan --settings plan/settings.json
```

The cut is then two patches of the role `interface`, `cut_0_end` on the
stretch's side and `cut_1_start` on the bend's, with as many cells round
but not the same points, and `join` is `interface` with `join_reason`
`the layout ogrid was chosen for the region`. A cut whose piece beyond is
not blocked stays an interface the same way, with the reason.

<a id="propose-graded-stretch"></a>
## 213. See how the cells of a revolved stretch were graded along its axis

The stretch of recipe 211 is blocked from its meridional section, whose
cells along the axis are about as long as the section is wide; the pipes
joined to it at its cuts (recipe 212) have cells several times shorter.
The proposal grades the stretch's cells along the axis so that they grow
from the pipe's at each cut by at most the proposal's largest growth
per cell (1.25, or `layers.growth` when a wall spacing
`layers.first_height` is set), and no cell is longer than it was. `plan/proposal.json` says it under `revolved_stretch`:

```json
"along_axis": {"growth": 1.25, "sheets": 4, "raised": 4,
               "beside_cuts": [{"at": -3.93, "cell_length": 0.168},
                               {"at": 3.07, "cell_length": 0.168}]}
```

`beside_cuts` gives, for each joined cut, where it lies along the axis
(from the axis point) and the mean length of the pipe's first cells
there; `sheets` the lines of block edges along the axis that were graded
(those that do not run into a pipe), `raised` how many of them took more
cells. On the stepped chamber between two bends at 48 facets round the
stretch's first cells at a cut are now about the pipe's (they were 1.5
long against 0.13 to 0.17), the largest step from one cell to the next
along the axis is 1.6 (it was 11.5), and the grid has 5,064 hexahedra in
place of 4,152 (5,688 with the grading across the axis of recipe 214).
FoehnCraft reads it back as before: 8.8° and 0.21 at most. The largest
volume ratio, 15 before the grading across the axis, lay in the chamber,
where the thin cells at the pipe's radius meet the ring outside them, one
cell across, not at the cuts (recipe 214).

The growth follows the wall layers: with `layers.first_height` and
`layers.growth` set in the settings, the cells along the axis grow by
`layers.growth`, and a larger growth gives fewer of them. A cut that stays an interface (recipe 212) gives no cells beside, and when
an edge cannot hold its graded law, `along_axis` has a `reason` and the
joined grid keeps its cells.

<a id="propose-graded-across"></a>
## 214. See how the cells of a revolved stretch were graded across its axis

The stretch of recipe 211 is blocked with a ring of thin cells at the
pipe's radius and, in the chamber and the collector, rings outside it
whose blocks were one cell across. The proposal grades the stretch's
cells across the axis the way recipe 213 grades them along it: by their
distance from the axis, they grow from the thinner cells nearer the axis
by at most the proposal's largest growth per cell (1.25, or
`layers.growth`), and no cell is thicker than it was.
`plan/proposal.json` says it under `revolved_stretch`:

```json
"across_axis": {"growth": 1.25, "sheets": 2, "raised": 2}
```

`sheets` gives the lines of block edges across the axis that were
graded (those that lie in the stretch alone: the ring at the pipe's
radius runs on into the pipes and keeps its cells), `raised` how many of
them took more cells. On the stepped chamber between two bends at 48
facets round the chamber's outer ring has five cells across in place of
one and the collector's two, the joined grid's largest growth is 1.7 (it
was 8.0), and the grid has 5,688 hexahedra in place of 5,064. FoehnCraft
reads it back with a largest volume ratio of 1.9 (it was 15), and 8.8°
and 0.21 at most as before.

The growth is the one of recipe 213: with `layers.first_height` and
`layers.growth` set, the cells across the axis grow by `layers.growth`.
A stretch whose cuts all stay interfaces (recipe 212) is not graded, and
when an edge cannot hold its graded law, `across_axis` has a `reason`
and the joined grid keeps its cells.

<a id="icem-import"></a>
## 232. Take over an ICEM CFD blocking

An ICEM CFD blocking (the text `.blk` file) can be read into a KoflCraft
block topology, with its geometry file (`.tin`) for the patch names.
Write `import.json`:

```json
{
  "blocking": "draft_tube.blk",
  "geometry": "draft_tube.tin",
  "scale": 0.001,
  "output": "draft_tube.json"
}
```

and run `kofl call icem.import --input import.json`. `scale` turns the
blocking's length unit into metres (0.001 for millimetres); `geometry` can
be left out, and the patches are then named after the blocking's families
without checking which ones hold surfaces.

What is taken over: the vertices, the live blocks (dead ones are left
out), the node counts of each block, the edge spacings as `growth` laws
(first and last cell, their ratios, the largest cell) and one patch per
family on the boundary faces. The result says what it read under
`import`: blocks, cells, edges with laws, faces whose family was a guess,
and edges whose bunching rows hold numbers whose meaning is not known.
Block edges follow the curves of the `.tin` they are tied to and the
surfaces of their faces; an edge without a spacing of its own, or with
ICEM's spline law (named in `spline_edges`), takes the one of an opposite
edge. The layout of the `.blk` file was read from sample files, not from a
published format; `research/icem-blk-format.md` lists every rule with its
evidence.

**Guessed vertices.** A blocking with split blocks does not list all of its
vertices. The import places the missing ones and moves them where a block
would fold: `folded_blocks` and `placed_vertices_moved` say how many and how
far. When a part repeats around an axis (the passages of a wheel), a guess
that went wrong takes its place from the copies where it is right
(`blocks_repaired_from_copies`). Compare the farthest moves with the size of
your part, and look at such a place before you trust the flow there.

Then mesh it like any topology (recipe 37), or look at it first with
`block.check`. A large blocking (millions of cells) is meshed in minutes
without the smoother:

```json
{ "format": "koflcraft.mesh-settings", "mesher": { "block": { "kind": "tfi" } } }
```

as `settings.json`, then `kofl mesh draft_tube.json out --settings
settings.json`. Places where cells fold are repaired on their own, with
everything else left as it is (`smoothing.unfolded` in the report). The
cells of strongly bent or flat blocks stay skewed then: read
`min_scaled_jacobian` of each block in the report. The smoother (the
default) makes them better, at a few seconds per step for every million
cells.

<a id="mesh-connect"></a>
## 234. Connect ready-made meshes of a machine's parts (a whole turbine)

When the parts of a machine come as separate meshes (a spiral casing, one
guide vane passage, one runner passage, a draft tube, each a Fluent `.msh`
file), `mesh.connect` joins them into one mesh. Write
`connect.json`:

```json
{
  "parts": [
    {"name": "casing", "mesh": "casing.msh",
     "rename": {"casing-inlet": "inlet", "*": "wall"}},
    {"name": "guide_vanes", "mesh": "guide_vane_passage.msh", "copies": 24},
    {"name": "runner", "mesh": "runner_passage.msh", "copies": 13,
     "rotating": {"rpm": -300.0}, "rename": {"*": "wall"}},
    {"name": "draft_tube", "mesh": "draft_tube.msh"}
  ],
  "interfaces": [
    {"name": "casing_to_vanes", "between": ["casing:casing-outlet", "guide_vanes:velocity-inlet"], "join": "imprint"},
    {"name": "vanes_to_runner", "between": ["guide_vanes:outflow", "runner:velocity-inlet"], "join": "imprint"},
    {"name": "runner_to_draft_tube", "between": ["runner:outflow", "draft_tube:velocity-inlet"], "join": "imprint"}
  ],
  "output": "turbine"
}
```

and run `kofl call mesh.connect --input connect.json`.

- `copies` turns the passage round `axis` (default z) through `origin`
  (default the origin) and welds each copy to the next along the periodic
  face pairs of the file; the pairs must lie 360°/copies apart and match
  node for node, else the call says by how much they miss.
- Every part is a cell zone named like the part; `rotating` gives its
  speed (rpm, right-handed about the axis) for FoehnCraft.
- A side of an interface is `part:zone`, the zone by its name in the file
  or by its Fluent boundary type (`velocity-inlet`, `outflow`,
  `pressure-outlet`, ...), which helps when the zones have no names.
- `join` says what the interface becomes:
  - `patches` (the default): two patches `<interface>_<part>` with the
    role `interface` whose faces need not match; the report gives both
    areas and the largest distance between the sides.
  - `imprint`: both sides are put onto one cylinder, cone or disc about
    the axis and cut into each other, so the cells on both sides share
    faces: a conformal mesh. Use it for a fixed interface and for every
    interface of a rotor that FoehnCraft runs with `[[mrf]]`. The two sides
    must cover the same band (else the call says by how much they do
    not); nodes move onto the surface by at most what the files differ
    (micrometres for meshes of one machine) and the report gives that move.
  - `sliding`: both sides are put onto the surface and written as the two
    boundaries of FoehnCraft's `[[sliding]]`,
    `<rotor>_rotor_interface` and `<rotor>_stator_interface`, one pair for
    all sliding interfaces of a rotor (a cylinder and a cone together make
    one surface of revolution of two pieces). One side must turn, the other
    stand still.
  - `axis` and `origin` on an interface name its surface's axis (default:
    the rotating part's, else the first part's).
- `rename` gives boundary zones new names: a zone name or a pattern with
  `*` → the name its faces get (`<part>_<name>`). Zones that get one name
  become one patch; an exact name wins over a pattern, a longer pattern
  over a shorter one. The role follows the new name (`inlet`, `outlet`,
  `wall`, ...), else the zone's type. The interface sides are taken before
  the renames.
- Every other boundary zone becomes `<part>_<zone name or type>`.

`turbine/` holds `foehncraft.vtkhdf`, `report.json`, `foehncraft-tables.toml`
and `mesh-evidence.json`. The tables hold an `[[mrf]]` table for a rotor
whose interfaces are all imprinted, a `[[sliding]]` table for one with
sliding interfaces, and a line per interface; copy them into the case.

A whole turbine of tens of millions of cells connects in a few minutes
with about 10 GB of memory. With all interfaces imprinted it is one
conformal mesh for a steady `[[mrf]]` run; with the rotor's interfaces
`sliding` (the casing to the vanes stays imprinted) it is the mesh of a
transient `[[sliding]]` run. FoehnCraft's memory model (about 2 kB per
interior face) says what a run needs before it starts:
`foehn flow case.toml --check` prints the estimate without running.


<a id="finned-pipe-cht"></a>
## 242. Mesh a finned pipe with water, metal and air, and solve it

One call writes the blocks and the FoehnCraft case, a second one the mesh:

```
cd examples/gallery/block/finned-pipe
kofl call block.template --input template.json   # pipe.json, case-skeleton.toml
kofl mesh pipe.json pipe-mesh                    # 165,168 cells in about 2 s
foehn flow case.toml --check
foehn flow case.toml --out result
```

`case.toml` is `case-skeleton.toml` with its `TODO` lines filled in and
the usual settings for a steady case of this kind added:

- `[turbulence]` k-ω SST with the automatic wall treatment: the water is
  turbulent (Re 8,000), and so is the wake of the air.
- `[solver] algorithm = "coupled"`, started from rest, with first-order
  convection of momentum (`scheme = "upwind"`). Second order
  (`linear-upwind`) does not settle on this mesh: the residuals grow again
  and the heat balance does not close, most likely because the wake behind
  the pipe sheds vortices, which a steady run cannot follow. First order
  smears the flow, so take the heat flow as a first estimate.
- `[solver.energy] relaxation = 1.0`, `tolerance = 1e-10`, `max_iter = 300`.
  With the default relaxation of 0.9 the metal, which holds far more heat
  than the air, warms too slowly: a run may call itself converged while
  30 times more heat enters the metal than leaves it.

**Check the heat first.** In the log's block "Energy balance, first law:
domain", `interface-metal into metal` (from the air) and
`interface-water-metal into water` are the same number, or the
temperature is not finished (ENE007 says so too).

**Change it.** Sizes, fins and air box are in `template.json`: give `fins`
a list to size each fin on its own, `refine` 0.5 or 1.5 for a mesh study
([template](../block-mesher.md#finned-pipe)). The mesh file, the zones and
the patches keep their names, so `case.toml` stays as it is, but for the
water's `mass_flow` when the bore changes. The solved case with its
numbers: [gallery 242](../gallery/block.md#finned-pipe).

<a id="tee-proposed"></a>
## 293. Block a round T-junction from its STL

Give the two or three ends their roles (`patch.propose` and
`patch.set_role`, or in MurmelCraft); of a half model the cut face has the
role `symmetry`. Then:

```
kofl mesh tee.stl plan --mesher block --plan --settings settings.json
kofl mesh plan/blocks.json tee-mesh --confirm
```

```json
{"format": "koflcraft.mesh-settings", "format_version": 2,
 "mesher": {"sweep": {"cells_around": 32}},
 "layers": {"first_height": 1.2, "growth": 1.2}}
```

- **Look at `plan/blocks.svg` first.** The line must read *round T blocked
  by the junction template* and *good*. If it lists pipes and a junction
  instead, the part is no round T: a step, a taper, an oblique branch or
  square pipes. Use `--mesher auto` for it.
- **Cells.** `cells_around` goes round the main pipe; the branch gets as
  many. The cells along the pipes are as long as those round the main pipe.
- **Wall.** `first_height` is the height of the wall cell, `growth` the
  growth towards the core; the two set the number of cells across.
- **In FoehnCraft** use `[solver] algorithm = "coupled"`. The junction of
  [gallery 293](../gallery/block.md#tee-proposed) did not converge in 1,000
  iterations without it and converged in 198 with it.

[Gallery 293](../gallery/block.md#tee-proposed)
