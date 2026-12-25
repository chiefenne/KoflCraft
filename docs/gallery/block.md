# Block-structured meshes

Part of the [Example gallery](../gallery.md): multi-block hexahedral meshes
from KoflCraft's block mesher ([block-mesher.md](../block-mesher.md)),
built from templates and edited with the `block.*` tools. Each picture is
the mesh's `volume.vtu` opened in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft), coloured by block
(`display.color_by` `category`, field `BlockId`) and, where it says so,
exploded (`display.explode`), written by its headless `export.image`.

Every entry runs from the folder of its inputs in
[examples/gallery/block/](../../examples/gallery/block/). `kofl` is
`target/release/kofl` (`cargo build --release -p mesh-cli`), and outputs
must not exist yet. A template writes the topology and `kofl mesh` builds
its grid ([block-mesher.md](../block-mesher.md)); `--paraview` adds the
`volume.vtu` the pictures show, and an entry's `settings.json` names the
grid algorithm where it is not the default (the variational grid, whose boundary nodes slide on the walls; elliptic before 0.6.0). The whole page is made again with
`MURMEL=/path/to/murmel python3 tools/gallery/block_gallery.py target/release/kofl target/gallery`
([tools/gallery](../../tools/gallery/README.md)). How to explode and colour
your own block mesh in MurmelCraft: [recipe 76](../recipes/block.md#explode-blocks).

| # | Example | Template or tool | Blocks, cells |
|---|---|---|---|
| 37 | [A channel with two-sided wall clustering](#channel) | `channel` | 1, 23,040 |
| 37b | [A pipe as an O-grid](#pipe-ogrid) | `pipe_ogrid` | 5, 36,000 |
| 44 | [A 90° elbow](#elbow) | `elbow` | 25, 39,360 |
| 44b | [A C-grid around a NACA 2412](#naca-cgrid) | `airfoil_cgrid`, variational | 6, 8,800 |
| 48 | [Splitting the core of a pipe](#pipe-split) | `block.split_block` | 10, 36,000 |
| 67 | [A three-element airfoil with an optimised layout](#multi-element) | `multi_element_airfoil` | 40, 3,432 |
| 71 | [A flat corner split into three blocks](#triangle-split) | `block.optimize_layout`, `block.split_triangle` | 2 → 5, 144 → 274 |
| 71b | [A triangle and a tetrahedron as hexahedra](#tri-center) | `triangle`, `tetrahedron` | 3, 74; 4, 864 |
| 143 | [A round T-junction: TFI against the variational grid](#tee-variational) | variational | 29, 61,632 |
| 154 | [A chamber under a barrel roof, on the faces of a STEP file](#barrel-step) | `step` surface, variational | 2, 6,144 |
| 242 | [A finned pipe: water, metal and air in one mesh, solved by FoehnCraft](#finned-pipe) | `finned_pipe` | 118, 165,168 |
| 293 | [A round T-junction blocked from its STL](#tee-proposed) | `--mesher block --plan` | 27, 22,672 |

Every mesh below passed the block mesher's checks: positive Jacobians at
every hexahedron corner, conforming faces, the cell volumes summing to the
volume the boundary encloses, and no inverted face.

---

<a id="channel"></a>
## 37. A channel with two-sided wall clustering

<img src="../figures/gallery/block_channel.jpg" alt="Left: a square channel 0.4 m long as one block of 40 by 24 by 24 hexahedra, in the iso view, the cells growing smaller toward all four walls. Right: the channel seen along its axis, the cell lines bunching at every wall." width="800" height="250">

One block, the simplest template: cells shrink toward the four walls from
a first height of 0.3 mm (`wall_spacing`), so a wall-resolved RANS case
starts from here.

```
kofl call block.template --input template.json   # channel/
kofl mesh channel.json channel-mesh --settings settings.json --paraview   # TFI
```

Check: 23,040 cells, minimum scaled Jacobian 1.0 (every cell a box),
largest aspect ratio 27.8 at the walls.

<a id="pipe-ogrid"></a>
## 37b. A pipe as an O-grid

<img src="../figures/gallery/block_pipe_ogrid.jpg" alt="Left: the inlet of a pipe: a square core block in the middle and four O-grid blocks around it reaching to the circular wall, each in its own colour, the cells thin at the wall. Right: the same pipe exploded, the core and the four O-grid blocks pulled apart." width="800" height="250">

A square core (an H-block) and four O-grid blocks to the wall avoid the
degenerate cells at the axis of a polar grid. The exploded view shows the
five blocks; the elliptic smoother makes the grid lines meet the wall at
right angles.

```
kofl call block.template --input template.json   # pipe/
kofl mesh pipe.json pipe-mesh --settings settings.json --paraview   # elliptic
```

Check: 36,000 cells, minimum scaled Jacobian 0.707 (the core's corners),
first cell 0.15 mm at the wall.

<a id="elbow"></a>
## 44. A 90° elbow

<img src="../figures/gallery/block_elbow.jpg" alt="Left: a 90 degree pipe elbow with straight legs, cut flat through its middle plane and seen from above, the blocks of the O-grid coloured along the bend. Right: the elbow exploded, its 25 blocks pulled apart along the bend." width="800" height="250">

The pipe O-grid swept through a bend of radius 0.15 m, with straight inlet
and outlet legs. The walls are projected onto the cylinders and the torus,
so the wall nodes lie on the true surface.

```
kofl call block.template --input template.json   # elbow/
kofl mesh elbow.json elbow-mesh --settings settings.json --paraview   # elliptic
```

Check: 25 blocks, 39,360 cells, minimum scaled Jacobian 0.706.

<a id="naca-cgrid"></a>
## 44b. A C-grid around a NACA 2412

<img src="../figures/gallery/block_naca_cgrid.jpg" alt="Left: the whole C-grid around a NACA 2412 airfoil, a half circle in front and a wake region behind, six blocks in six colours. Right: a close-up of the airfoil, the grid lines leaving the surface at right angles and the cells growing from the wall." width="800" height="250">

Six blocks around a NACA 4-digit airfoil (or a Selig or Lednicer
coordinate file), the farfield 5 chords out and a wake of 5 chords. The
elliptic smoother with `wall_sliding` moves the wall nodes along the
contour until the grid lines leave the wall at right angles. Since 0.6.0
the default is the variational grid (entry [143](#tee-variational)); the
elliptic one is `{"kind": "elliptic", "wall_sliding": true}`.

```
kofl call block.template --input template.json   # naca/
kofl mesh naca.json naca-tfi --settings settings-tfi.json --paraview   # the TFI grid, for comparison
kofl mesh naca.json naca-mesh --paraview          # the default: variational, wall sliding
```

Check: 8,800 cells; the largest angle between a grid line and the wall
normal falls from 60.7° (TFI) to 0.9° (`report.json`, `smoothing.wall_angle_deg`),
the minimum scaled Jacobian rises from 0.47 to 0.84 (elliptic: 8.9° and 0.57).

<a id="pipe-split"></a>
## 48. Splitting the core of a pipe

<img src="../figures/gallery/block_pipe_split.jpg" alt="The pipe O-grid after splitting its core block along the axis, exploded: ten blocks, the core and the four O-grid blocks each cut into a front and a back half." width="400" height="250">

The edit tools change a topology without rebuilding it. `block.split_block`
cuts the core block (block 0) after 10 of its 30 axial cells, and the
split runs through the whole chain of blocks that share those edges, so
the topology stays point-matched: five blocks become ten.

```
kofl call block.template --input ../pipe/template.json   # pipe.json
kofl call block.split_block --input split.json           # pipe-split/
kofl mesh pipe-split.json pipe-split-mesh --settings settings.json --paraview   # TFI
```

Check: 10 blocks, 36,000 cells (the cell count does not change).

<a id="multi-element"></a>
## 67. A three-element airfoil with an optimised layout

<img src="../figures/gallery/block_multi_element.jpg" alt="Left: a slat, a NACA 0012 main element and a flap in an H-grid of 40 blocks, close up, each block in its own colour and thin wall rings around each element. Right: the same layout exploded, the wall rings and the blocks between the elements pulled apart." width="800" height="250">

A slat (NACA 4410, 25°) and a flap (NACA 4412, 30°) around a NACA 0012.
Each element gets a six-block wall ring, the main element a cove, and the
layout optimiser (`block::layout`) moves the inner vertices and bends the
inner edges toward orthogonal cells. The exploded view shows how the 40
blocks fit around the gaps.

```
kofl call block.template --input template.json   # multi-element/
kofl mesh three.json three-mesh --settings settings.json --paraview   # elliptic
```

Check (the template's `layout` report): largest non-orthogonality of the
TFI grid 90.0° → 60.5°, cells over 70° 44 → 0, folded corners 8 → 0.

<a id="triangle-split"></a>
## 71. A flat corner split into three blocks

<img src="../figures/gallery/block_triangle_split.jpg" alt="Left: a quadrilateral block with a corner of 171 degrees, in effect a triangle, beside a second block; the cells near the flat corner are badly skewed. Middle: after block.optimize_layout the triangle is three blocks meeting at a centre and the new row of cells runs through the neighbour; the cells are nearly square. Right: the same five blocks exploded." width="1200" height="250">

A block with a corner close to 180° is a triangle in disguise and gives
skewed cells. `block.optimize_layout` finds such corners (150° or more),
tries the tri-center split (three blocks around a centre, a new row of
cells running through the neighbours to the boundary) together with the
layout optimiser, and keeps it only where the grid measurably improves.

```
kofl mesh wedge.json wedge-before --settings settings.json --paraview   # triangle-split/, TFI
kofl call block.optimize_layout --input optimize.json
kofl mesh wedge-split.json wedge-after --settings settings.json --paraview
```

To split a block by hand instead: `kofl call block.split_triangle --input
split-by-hand.json` (`block`, `vertex` of the flat corner, optionally the
`cells` of the new row). Turn the automatic split off with
`"triangle_splits": false` in `optimize.json`.

Check (`result.layout` of `block.optimize_layout`): largest
non-orthogonality 64.0° → 26.5°; kept: block 0 at vertex 1 (170.9°),
no other candidate. Minimum scaled Jacobian 0.16 → 0.77.

<a id="tri-center"></a>
## 71b. A triangle and a tetrahedron as hexahedra

<img src="../figures/gallery/block_tri_center.jpg" alt="Left: a triangle meshed as three quadrilateral blocks meeting at its centroid, exploded. Right: a regular tetrahedron meshed as four hexahedral blocks meeting at its centroid, exploded in 3-D." width="800" height="250">

The building blocks of the split: a triangle (extruded) as three
hexahedral blocks and a tetrahedron as four, around the centroid. `cells`
gives one count per corner; the edge from corner i to corner j gets
`cells[i] + cells[j]`.

```
kofl call block.template --input template-triangle.json      # tri-center/
kofl mesh triangle.json triangle-mesh --settings settings.json --paraview   # TFI
kofl call block.template --input template-tetrahedron.json
kofl mesh tetrahedron.json tetrahedron-mesh --settings settings.json --paraview
```

Check: triangle 74 cells, minimum scaled Jacobian 0.866; tetrahedron 864
cells, 0.707, volume conserved to 10⁻¹⁰. Automated tests:
`cargo test -p mesh-algorithms tri_center`, `cargo test -p mesh-engine
block_triangle`, `cargo test -p mesh-cli --test kofl tri_center`.

<a id="tee-variational"></a>
## 143. A round T-junction: TFI against the variational grid

<img src="../figures/gallery/block_tee_variational.jpg" alt="A round T-junction, main pipe along x and a branch going up, cut flat through its middle plane and coloured by non-orthogonality. Left: the TFI grid, with dark red cells up to about 65 degrees in the corners where the branch meets the main pipe. Right: the variational grid of the same topology, the grid lines bent round the junction and the worst cells near 38 degrees; note that each picture has its own colour scale." width="800" height="250">

The round T-junction of the block smoother benchmark (main pipe radius
0.5, branch radius 0.35, 29 blocks). TFI places the nodes from the block
edges alone; the variational grid (the default of `kofl mesh` for block
topologies) moves every node off the boundary, block corners and edges
included, to the minimum of one fold-free energy (Garanzha et al. 2021),
and slides the wall nodes along the cylinders and their intersection
curve. The two pictures have their own colour scales.

```
kofl mesh tee.json tee-tfi --settings settings-tfi.json --paraview   # tee/, TFI
kofl mesh tee.json tee-mesh --paraview                               # the default: variational
```

Check: 61,632 cells both; largest non-orthogonality 66.7° (TFI) and
38.2° (variational); largest angle between a grid line and the wall normal
60.0° and 2.3°; minimum scaled Jacobian 0.31 and 0.56; no tangled cell.
The topology is `test-fixtures/block-bench/tee.json`; the whole benchmark:
`cargo run --release -p mesh-engine --example block_smoother_benchmark`.

<a id="barrel-step"></a>
## 154. A chamber under a barrel roof, on the faces of a STEP file

<img src="../figures/gallery/block_barrel_step.jpg" alt="Left: a box-shaped chamber under a curved barrel roof, two blocks in orange and blue. Middle: a section across the chamber, TFI grid, coloured by non-orthogonality, dark red cells up to about 29 degrees in the upper corners under the roof. Right: the same section of the variational grid, worst cells about 13 degrees; each picture has its own colour scale." width="800" height="167">

A chamber of 2 × 1 m under a barrel roof, read from a STEP file of six
faces. The topology's walls are one `step` surface: grid nodes go to the
nearest point inside the trimmed faces, the twelve sharp CAD edges are
kept, and the variational grid slides the nodes along them, including the
two circular arcs where the roof meets the end walls. `kofl call
step.inspect` lists a STEP file's bodies and numbered faces;
`block.set_surface` puts block faces on them.

```
kofl mesh barrel_chamber.json barrel-tfi --settings settings-tfi.json --paraview   # barrel/, TFI
kofl mesh barrel_chamber.json barrel-mesh --paraview                               # variational
```

Check: 6,144 cells both; largest non-orthogonality 28.6° (TFI) and
13.1°; largest wall angle 28.9° and 15.3°; every wall node within
4e-15 m of the exact STEP faces (`report.json`, `surface_deviation`); no
tangled cell. The fixture and its writer are in `test-fixtures/block-bench/`
(`make_step_cases.py`).

<a id="finned-pipe"></a>
## 242. A finned pipe: water, metal and air in one mesh, solved by FoehnCraft

<img src="../figures/gallery/block_finned_pipe.jpg" alt="Left: the whole section, a finned pipe in a box of air, grid lines running from the pipe out to the box. Right: the pipe with its eight fins, water in blue, metal in orange, air in light blue, the grid lines crossing from one material to the next without a gap." width="800" height="250">

A piece of a heat exchanger, 60 mm long and periodic along the pipe: outer
diameter 20 mm, wall 2 mm, eight fins of 1 × 20 mm, in an air box of
240 × 160 mm. One call gives the blocks and the FoehnCraft case, with the
cell zones `water`, `metal` and `air` ([template](../block-mesher.md#finned-pipe)).
Fins of different sizes go in as a list.

```
kofl call block.template --input template.json   # finned-pipe/: pipe.json, case-skeleton.toml
kofl mesh pipe.json pipe-mesh
foehn flow case.toml --out result                # case.toml: the skeleton filled in
```

Check: 118 blocks, 165,168 cells (water 72,432, metal 11,904, air 80,832)
in about 2 s, smallest scaled Jacobian 0.44; the contacts water to metal
(30.2 cm²) and metal to air (229.8 cm²) share every face; `foehn mesh` calls
the mesh valid and finds the three periodic pairs.

<img src="../figures/gallery/block_finned_pipe_temperature.jpg" alt="Left: the temperature round the pipe, air at 60 °C from the left, cool pockets of air between the fins, a warm wake to the right. Right: the metal alone on its own scale, coolest at the pipe and warmest at the fins' tips." width="800" height="224">

Result: converged to 1e-6 in 245 iterations (about 10 min on 4 threads).
9.54 W go from the air into the metal and 9.54 W from the metal into the
water (9.535 and 9.536 W). The metal is between 21.1 and 23.2 °C, warmest at
the fins' tips.

What this result is not: the air's 60 °C and the metal (aluminium 6061) are
assumed values, to be changed in `case.toml`. The flow is solved with the
first-order scheme; the second-order one did not settle on this mesh. It is
one mesh in one air box, so there is no mesh study behind the number, and it
is not compared with a measurement.

The pictures are drawn from FoehnCraft's `fields.vtkhdf` by
`python3 tools/gallery/finned_pipe_gallery.py result/fields.vtkhdf` (with
PyVista, not MurmelCraft). The steps in detail: [recipe 242](../recipes/block.md#finned-pipe-cht).

<a id="tee-proposed"></a>
## 293. A round T-junction blocked from its STL

<img src="../figures/gallery/block_tee_proposed.jpg" alt="Left: the half junction with its 27 proposed blocks drawn on it. Right: the symmetry plane of the finished mesh, hexahedra in rows along both pipes that bend round the rounded edge of the branch" width="800" height="300">

The half T-junction of the [quick start](../quickstart.md): a pipe of 50 mm,
a branch of 28 mm, a rounded edge between them. Nobody placed a block: the
command reads both pipes from the openings of the STL, proposes 27 blocks
and checks them on a trial grid. With the files of FoehnCraft's
[examples/quickstart](https://github.com/chiefenne/Foehncraft/tree/main/examples/quickstart):

```
kofl mesh t_junction.stl plan_block --patches patches_ready.json --mesher block --plan --settings mesh_block.json
kofl mesh plan_block/blocks.json mesh_block --confirm
```

Check: 22,672 hexahedra, smallest scaled Jacobian 0.43 (at the rounded edge),
no folded cell; the volume is 0.6 % below the STL's, because 32 straight
cells go round the pipe. FoehnCraft runs it with its coupled algorithm in 198
iterations and finds the outlet temperature of the heat balance. A full T
gives the mirror image too, 54 blocks. Steps:
[recipe 293](../recipes/block.md#tee-proposed); test:
`cargo test --release -p mesh-engine --test block_propose round_tee`.
