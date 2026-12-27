# Block-structured meshes

KoflCraft's second mesher (OBJ-21, milestone MB1, requirements section 4c)
builds multi-block hexahedral meshes of classic CFD shapes: channels,
pipes, elbows and airfoils. A **block topology** (`koflcraft.block-topology`
1.0, a JSON file) holds the vertices, the hexahedral blocks with their cell
counts, the edge curves and spacing laws and the boundary patches. Version
1.1 adds [periodic pairs](#periodic-pairs), 1.2 [zones and
materials](#zones-and-materials) and 1.3 the recipes of MurmelCraft's
blocking editor ([below](#recipes-of-the-blocking-editor-format-13)); a
file is written at the lowest version that holds it.
`kofl mesh` turns it into a validated mesh ([mesh.md](mesh.md#block-topologies)). Everything runs through the
tool registry, so the same calls work from `kofl call`, from a journal
script and from an agent over MCP ([tools.md](tools.md)).

Pictures and commands of every template: [Example gallery](gallery/block.md); short recipes: [recipes/block.md](recipes/block.md).

A topology does not have to be written by hand: for a pipe-like part
`kofl mesh PART.stl PLAN_DIR --mesher block --plan` (tool `block.propose`)
proposes one from the surface, with a picture to look at, and
`kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm` grids it once you
have confirmed it ([mesh.md](mesh.md#proposed-blocks---mesher-block---plan-then---confirm)).
A proposed topology is an ordinary one with the extra key `proposal`
(`confirmed`, `complete`, and the names of its picture and report); every
tool on this page reads and edits it, `block.check` and `block.list` show
the state, and an edit keeps it.

The concept and the literature are in
[research/block-structured-concept.md](../research/block-structured-concept.md);
the grade and the gaps of every part are on the [status page](status.md).

## From a template to a mesh

Build `kofl` once (`cargo build --release -p mesh-cli`, binary
`target/release/kofl`). Every tool reads one JSON input file; outputs must
not exist yet.

1. Write a topology from a template. `template-airfoil.json`:

   ```json
   {"config": {"template": "airfoil_cgrid", "naca": "2412", "span": 0.1,
               "farfield": 5, "wake_length": 5, "surface_cells": 40,
               "normal_cells": 20, "wake_cells": 20, "wall_spacing": 2e-3},
    "output": "naca2412.json"}
   ```

   ```
   kofl call block.template --input template-airfoil.json
   ```

   The topology is checked before it is written (6 blocks, 2,400 cells).

2. Check or list it at any time (`{"topology": "naca2412.json"}`):

   ```
   kofl call block.check --input check.json
   kofl call block.list --input check.json
   ```

3. Build the grid:

   ```
   kofl mesh naca2412.json naca2412-mesh
   ```

   The directory `naca2412-mesh` holds `foehncraft.vtkhdf` (read by
   FoehnCraft's `foehn mesh` and by MurmelCraft), `report.json` (per
   block: cells, Jacobians, aspect ratio; wall angles before and after
   smoothing), `mesh-evidence.json` with the BLAKE3 hash of every file and
   `settings.json`. `--paraview` adds `volume.vtu`, `--gmsh` adds
   `mesh.msh` (Gmsh MSH 4.1) and `--handoff vtu` writes `foehncraft.vtu`
   instead. The grid is variational unless `mesher.block` in the settings
   names another algorithm. A grid with a non-positive corner Jacobian, a
   gap or a volume error is refused, never written. A topology without a
   wall patch gets the variational grid without the wall terms (no wall
   spacing to keep), and the result says so.

## Templates

| `template` | Shape | Main inputs |
|---|---|---|
| `channel` | one block, optional two-sided wall clustering | `length`, `width`, `height`, `cells` (three counts), `wall_spacing` |
| `pipe_ogrid` | H-core and four O-grid blocks | `radius`, `length`, `core_cells`, `radial_cells`, `axial_cells`, `wall_spacing` |
| `elbow` | the pipe O-grid swept through a bend, optional straight legs; walls projected onto cylinders and the torus | as `pipe_ogrid`, plus `bend_radius`, `angle`, `inlet_length`, `outlet_length` |
| `airfoil_cgrid` | extruded C-grid of six blocks | `naca` (4 digits) or `coordinates` (Selig or Lednicer file), `span`, `farfield`, `wake_length`, `surface_cells`, `normal_cells`, `wake_cells`, `wall_spacing` |
| `multi_element_airfoil` | extruded H-grid around a main element with an optional slat and flap; layout optimised, triangle blocks split where it helps | `main`, `slat`, `flap` (each `naca` or `coordinates`, with `chord`, `deflection`, `gap` and a negative `overlap`), and the C-grid inputs |
| `finned_pipe` | a piece of a pipe with fins along +z, a fluid inside and one that flows across (+x): three materials, periodic ends ([below](#finned-pipe)) | `outer_diameter`, `wall_thickness`, `length`, `fins`, `air_box`, `refine` |
| `triangle`, `tetrahedron` | three or four hexahedra around the centroid | `corners`, `cells` per corner; the triangle also `span`, `span_cells` |

A three-element airfoil (40 blocks, 3,432 cells, elliptic grid in about 7 s):

```json
{"config": {"template": "multi_element_airfoil",
            "main": {"naca": "0012"},
            "slat": {"naca": "4410", "chord": 0.16, "deflection": 25, "gap": 0.05, "overlap": -0.04},
            "flap": {"naca": "4412", "chord": 0.3, "deflection": 30, "gap": 0.03, "overlap": -0.02},
            "span": 0.1, "farfield": 5, "wake_length": 5, "surface_cells": 24,
            "normal_cells": 12, "wake_cells": 12, "wall_spacing": 0.002},
 "output": "three.json"}
```

### Finned pipe

One piece of a heat exchanger that repeats along the pipe, for conjugate
heat transfer: water in the pipe, the metal of pipe and fins, air across.
One call writes the topology and the FoehnCraft case that goes with it:

```json
{"config": {"template": "finned_pipe",
            "outer_diameter": 0.02, "wall_thickness": 0.002, "length": 0.06,
            "fins": {"count": 8, "thickness": 0.001, "length": 0.02},
            "air_box": {"upstream": 0.08, "downstream": 0.16, "side": 0.08}},
 "output": "pipe.json", "case": "case.toml", "mesh": "mesh/foehncraft.vtkhdf"}
```

`kofl mesh pipe.json mesh` then builds the mesh: 118 blocks and 165,168
hexahedra in 2 s, smallest scaled Jacobian 0.44. The way on to a solved case
is in [recipe 242](recipes/block.md#finned-pipe-cht), its result in the
[gallery](gallery/block.md#finned-pipe).

- **Fins.** `count` equal ones evenly round the pipe (`first_angle` turns
  them), or a list with sizes for each:
  `"fins": [{"angle": 0, "thickness": 0.001, "length": 0.02}, {"angle": 50, "thickness": 0.0015, "length": 0.012}]`.
  Angles run from +x (downstream) towards +y. `separate_fins` gives the pipe
  and every fin a zone of its own (`pipe`, `fin_1`, …).
- **Zones** `water`, `metal`, `air`, with the names `water`, `aluminium` and
  `air` as their materials; `materials` sets others (`{"metal": "copper"}`).
- **Patches** `air_inlet`, `air_outlet`, `air_side_y0`, `air_side_y1`
  (symmetry) and the periodic pairs `water_z0`/`water_z1`,
  `metal_z0`/`metal_z1`, `air_z0`/`air_z1`. The wetted walls are contacts
  between zones, not patches.
- **Fineness.** `refine` 2 halves every cell of the section, the first cells
  and the steps between them too: a series for a mesh study. At 1 the first
  cell is a 200th of the outer diameter outside (`air_spacing`) and a 400th
  inside (`water_spacing`), with `growth` 1.2. `wall_cells`, `fin_cells` and
  `length_cells` count the cells through the wall, across a fin and along
  the pipe (at least two for FoehnCraft's periodic pairs).
- **Grid.** The template lays its lines out for the interpolated grid, so
  `kofl mesh` takes `tfi` for it unless the settings name another. The
  smoothers take minutes and move next to nothing.

**The case** ([`bc.skeleton`](tools.md) writes it for any topology) has the
three regions, the partners of the pairs and the types of the patches. Every
physical value is a `TODO` line: velocities, temperatures, the metal's
density, heat capacity and conductivity, and the water's `mass_flow`. The
water has no inlet, so its periodic pair drives it, with the heat it takes up
carried from end to end (`periodic = "heat-flux"`). A turbulence model, the
solver and where the run starts from are FoehnCraft's to choose.

## Grid algorithms

`kofl mesh` takes the algorithm from `mesher.block` in its settings
(default `{"kind": "variational"}` since 2026-12-05; before, the elliptic
grid with wall sliding).

- `{"kind": "tfi"}`: transfinite interpolation of faces and
  blocks from the edge curves and laws. A law with a spacing (geometric,
  two-sided) holds on every grid line between the block edges that carry
  it, where it sets the cell at a boundary face (a wall above all), not on
  those edges alone: each line keeps the spacing the interpolation gave
  it, mapped smoothly so that its cell at that face is the edges' one, and
  its nodes slide along the curve through them. So where a block is
  thicker between its edges than at them (a ring under an arc, a pipe's
  O-grid between its core corners) the first cell off the wall keeps the
  spacing asked for. The same holds at a contact between two
  [zones](#zones-and-materials). Clustering toward a face between two
  blocks of one zone, or along
  a wall (an airfoil's leading and trailing edge), and blocks whose edges
  are all uniform, are as before.
- `{"kind": "elliptic"}`: TFI, then Thompson–Thames–Mastin smoothing of
  every node off the boundary, across block faces, with orthogonality and
  first-spacing control at wall patches (`wall_orthogonality: false`
  switches that off). Nodes on planar `symmetry` patches slide in their
  plane.
- `"wall_sliding": true` lets wall nodes slide along curved walls
  (section contours, cylinders, the torus) toward orthogonal grid lines;
  corners sharper than 30° stay fixed.
- `{"kind": "variational"}`: TFI, then the fold-free variational smoother
  (B1): every node off the boundary, block corners and edges included,
  moves to minimise one energy that wants orthogonal cells with the TFI
  spacing and no folded cell (Garanzha et al. 2021), with orthogonality and
  first-spacing terms at wall patches. Boundary nodes slide on the
  geometry they lie on (B2): in the plane of flat pieces (symmetry planes,
  flat walls, inlets, outlets), on the topology's cylinders and tori, and
  on curved faces made by edge curves (airfoil sections, faces between
  curved edges, gridded four times finer from the edge curves); along the
  curve where two of them cross (a pipe rim, a tee's intersection curve);
  along a sharp crease inside one wall (a pent roof's ridge, a closed
  trailing edge of a wing); fixed where three meet and at corners and
  ends of creases. Optional keys: `wall_orthogonality` (default true when there is a
  wall patch), `wall_sliding` (default true; false keeps curved walls
  where TFI put them, as before 2026-12-06), `volume_weight` (1),
  `wall_weight` (10), `max_iterations` (20,000). It runs on all CPU threads. On the ten-case
  benchmark it has the lowest worst-cell non-orthogonality of all grid
  algorithms ([research/block-smoother-benchmark.md](../research/block-smoother-benchmark.md),
  [research/block-geometry-attachment.md](../research/block-geometry-attachment.md)).
  The report of `kofl mesh` counts the nodes by freedom (`free`,
  `in_plane`, `on_line`, `fixed`, `on_curved_walls`, `on_creases`,
  `held_on_creases`) and the curved pieces.

The acceptance run (`cargo m1 --require-foehn`) builds the pipe, the elbow
and the airfoil with each of them and fails if smoothing raises FoehnCraft's
largest non-orthogonality above the TFI grid's.

## Walls on an STL

A block face can lie on an STL instead of an analytic cylinder or torus
(B2): the topology's `surfaces` list names the STL and the patches whose
facets the faces follow.

```json
{"name": "port_wall",
 "shape": {"kind": "stl", "file": "port.stl", "patches": ["port_wall"]},
 "faces": [[0, 1, 5, 4], [1, 2, 6, 5]]}
```

- `file` (and an optional `patch_map`) are read relative to the topology
  file's folder. Without `patches` every facet counts. The STL need not be
  closed: one wall patch is enough. A MurmelCraft surface file works too.
- `kofl call block.set_surface` writes the entry for you: `name`, `shape`
  and `patch` (all faces of a block patch) or `faces`. With `name` alone it
  removes the surface. Write `output` into the same folder as the topology.
- TFI projects the faces' grids onto the facets (curved by Phong
  tessellation, sharp edges above 30° kept), and the variational grid
  slides the wall nodes on them.
- A sharp crease inside the STL (facets meeting at more than 30°, such as
  a pent roof's ridge) is a curve: a straight block edge whose two ends
  lie on it follows it (its nodes spaced along the crease with the edge's
  law), and the variational grid slides the nodes on it along it. Any
  other straight block edge whose faces all lie on the STL is put on the
  STL. A crease needs a block edge on it; nodes stay at the crease's
  corners and ends.
- The report of `kofl mesh` gives `surface_deviation` per surface: how far
  the grid's nodes on it are from the STL's facets and from the smooth
  surface (largest and mean; largest also as a fraction of the STL's
  bounding-box diagonal), and for a cylinder or torus from the exact
  surface.
- Every face corner must lie on the STL, within 1e-4 of its bounding-box
  diagonal; `block.check` names a vertex that is off and how far, and
  `block.move_vertex` puts it on. A patch the STL lacks is refused with the
  patches it has.

The elliptic grid's `wall_sliding` does not slide on STL walls (use the
variational grid, the default).

## Walls on STEP faces

A block face can also lie on the exact faces of a STEP file (B2): no
facets, no sag. The `surfaces` entry names the file, optionally bodies,
and optionally the faces by number:

```json
{"name": "wall",
 "shape": {"kind": "step", "file": "elbow.step", "bodies": ["elbow"], "faces": [0, 1, 2]},
 "faces": [[0, 1, 5, 4], [1, 2, 6, 5]]}
```

- Find the numbers with `kofl call step.inspect` (input `{"file":
  "elbow.step"}`): every body with its faces, every face with its kind
  (plane, cylinder, cone, sphere, torus, bspline), size, a point on it and
  its box, in metres. Without `faces` every face of the named bodies
  counts; without `bodies` every face of the file.
- `file` is read relative to the topology's folder; `block.set_surface`
  writes the entry (`shape` `{"kind": "step", ...}`).
- A node goes to the nearest point of the faces, inside their boundary
  loops (trimmed faces). Edges between two of the faces that meet at more
  than 30° are kept by default (see [Keep or relax edges](#keep-or-relax-edges)),
  exactly as the CAD has them (lines, circles,
  B-splines): a straight block edge whose ends lie on one follows it
  (report `follows: cad_edge`), the variational grid slides the nodes on
  it along it, and corners hold. Other straight edges on the faces are put
  on them (`cad_surface`).
- The report's `surface_deviation` gives kind `step` and
  `from_exact_faces` (largest and mean distance of the grid's nodes, and
  `at`, the node farthest off).
- Where two surfaces of the topology meet, a node on both stays on both.
  Where they meet tangentially (outward normals within 30°), it stays on
  the first and slides in the plane across the seam. Outward normals
  that are opposed, as in a narrow wedge (a stem boss leaving a port wall
  at 29°), are not tangential.
- A body or face the file lacks is refused with what it has; so is a face
  whose loops cannot be used (a loop that does not close).

Example: the benchmark's elbow on `test-fixtures/block-bench/elbow.step`
grids exactly like the elbow on its analytic cylinders and torus
(13.6° largest non-orthogonality both, wall nodes 1e-16 m off the faces),
and the chamber under the barrel roof of `barrel_chamber.step` goes from
28.6° (TFI) to 13.1° with 124 nodes sliding along its sharp edges.

## Keep or relax edges

A CAD model has edges the flow does not care about: the split line of a
cylinder that the CAD system cut in two halves, the border of a tangent
fillet, a sliver edge or a chamfer narrower than a grid cell. A block grid
that kept every one of them would need a block edge on each. So every edge
where two faces of an STL or STEP surface meet has a class:

- **keep**: the edge is exact. A block edge (straight, or an arc or spline
  lying on it) whose ends lie on it follows it, and the grid nodes on it
  slide only along it, also where the faces meet tangentially.
- **relax**: its two faces act as one surface. Nodes go to the nearest
  face and slide across the edge; the grid's faces cut across it.

`block.check` proposes the classes and lists them under `surface_edges`,
each with its reason, the angle the faces meet at, its length, its faces
and the grid's cell size there:

| Edge | Class | Reason |
|---|---|---|
| both sides one face | relax | `seam` |
| tangent, both faces on one surface | relax | `split line` |
| tangent, two surfaces | relax | `tangent` (fillet border, a pipe into its bend) |
| up to 30° | relax | `shallow` |
| sharper, its chain of sharp edges shorter than the cell there | relax | `sliver` |
| sharper, beside a face narrower than the cell (2 × area / perimeter) | relax | `narrow face` |
| sharper | keep | `sharp` |

The cell there is the spacing of the nearest block face on the surface, so
the proposal follows the grid when it is refined. A kept edge that no block
edge runs along (in part or at all) is named in `warnings`: its nodes
cannot stay on it.

The engineer confirms or flips classes with `block.set_edges`:

```json
{"topology": "chamber.json", "output": "chamber-2.json", "surface": "chamber",
 "class": "keep", "faces": [4, 5]}
```

`class` is `keep`, `relax` or `auto` (the proposal again); `edges` names
edges by number (STEP edge numbers, STL crease numbers, as
`block.check` lists them), `faces` takes every edge between two of the
STEP faces named (a face group). The choices are stored in the surface's
entry, `"edges": {"keep": [14], "relax": [...]}`; a changed shape drops
them. The mesh report's `surface_deviation` gives `grid_faces`: how far
the centres of the grid's boundary faces are from the surface, overall and
beside each relaxed edge where the faces meet at an angle (what crossing
it costs).

Example: `test-fixtures/block-bench/split_chamber.step` is the barrel
chamber with its roof and floor split at x = 1 and a 10 mm chamfer along a
floor edge. `block.check` relaxes the two split lines, the chamfer's three
edges along it (a face 14 mm wide beside 56 mm cells) and its two 14 mm
end edges, keeps the 14 box edges, and warns that the end walls' floor
edges have no block edge on them (the block corners sit at the chamfer's
top). Kept by the engineer, the chamfer's top edge holds the 31 grid nodes
on it (held in place before); the grid's faces are 5 mm off the chamfer
where they cut across it.

## Rotationally symmetric blocks

A valve, its seat and the port throat above it are surfaces of revolution
about the valve axis, and their grid should be too: the same grid in every
meridian plane, so that the flow around the valve does not see the blocks'
corners. A topology names such blocks in `revolutions`:

```json
"revolutions": [{"name": "valve_in1", "point": [-0.0175, -0.019, 0.0133],
                 "axis": [-0.342, 0.0, 0.94], "blocks": [12, 13, 14]}]
```

The blocks' grid must be symmetric already after TFI: the same lattice of
meridian positions (radius and axial position) at every azimuth, with
spokes straight in their meridian planes. The sectors between spokes may
have different angles (and different cell counts around). The variational
grid then keeps every node of those blocks in its meridian plane, the plane
through the axis and its TFI position, as a constraint and not as a weight.
A node on the axis stays on the axis. Inside the blocks a node moves in its
plane. On a wall it moves along the meridian curve of the wall. A node on a
circle of the walls (a valve's edge), or on two walls, stays where it is.
The planes alone keep every azimuth but not the rings: each node would find
its own radius. So the nodes that share a meridian position after TFI form a
ring, and a ring moves as one: one radius and one axial position for all of
its nodes, the energy summed over the ring. A ring with a fixed node stays
fixed. The descent scales a ring's steps by one over its node count, so
the ties cost no extra time (the engine head below: 35 minutes without that
scaling, 6.6 minutes with it, on 4 cores).
One ring of blocks around the symmetric ones takes the asymmetry between
the valve and the rest of the chamber. The elliptic grid cannot hold the
planes and refuses a topology with revolutions.

The mesh report gives, per revolution under `revolutions`, how symmetric
the grid came out. Its fields:

- `rings`: the nodes that share a meridian position in the TFI grid, ring by ring.
- `nodes_in_rings`: how many nodes are in a ring.
- `ring_spread`: the largest spread of a ring's radius and axial position
  after the grid algorithm.
- `off_meridian`: the largest distance of a node from its meridian plane.

All lengths are in metres. In `smoothing.nodes`, `on_meridians` counts the
nodes held on their planes, `held_on_meridians` the nodes the hold fixes and
`in_tied_rings` the nodes that move with a ring. `smoothing.tied_rings`
counts the rings, `smoothing.untied_rings` the rings whose nodes could not
move alike (one on a wall, one inside) and so move on their own.

Block edits keep a revolution. A removed block leaves it, and the other
blocks keep their numbers there. A split block's new half joins it. A
triangle or tet split of one of its blocks is refused, because its pieces do
not follow the meridian lattice. `block.optimize_layout` with splits is
refused too.

Example: the hand-made template of the 4-valve pent-roof head
(`test-fixtures/engine-head/`, B3) holds each valve's bands, recess and
seat-to-throat channel, from the first level below the valve down to the
roof. It does not hold the layer down to the piston, because the piston
plane is not normal to the valve axes. Without the intake notches, with 3 mm
cells (97,552 cells), the variational grid keeps every ring within 0.3 µm, as
TFI made it, and every node within 1e-17 m of its meridian plane; the minimum
scaled Jacobian goes from 0.20 (TFI) to 0.47 in 6.6 minutes on 4 cores.

The intake recesses cut up to 0.9 mm into the liner top. There the template
adds a pocket block on the crescent floor and strip blocks beside the two
tips, outside the held rings (857 blocks, 144,904 cells). At a tip three
walls meet, which fixes one cell's scaled Jacobian near 0.11 for any exact
hex grid: the minimum is 0.112, every block away from the tips reaches 0.37,
the rings stay within 2.4 µm (as TFI) and the wall nodes within 0.1 µm of
the faces. The descent stalls just above its stopping rule there, so the
check caps it at 4,000 steps (`mesher.block.max_iterations`, 38 minutes on
4 cores). Details: `research/engine-head-template.md`.

## Periodic pairs

One sector of a part that repeats round its axis (a bowl, a vaned
passage), or one piece of a part that repeats along a line, is meshed with
its two cut faces as a periodic pair (BC-04, BS-26): the solver takes the
cells behind the one face as the neighbours of the cells behind the other.
For that the two faces must match node for node under the motion between
them (FC-13). In a topology the pair is two patches with the role
`periodic`, each naming the other in `periodic` with the motion that
carries it there; the partner carries the motion back, and a topology with
a pair has the version 1.1:

```json
{"format": "koflcraft.block-topology", "format_version": "1.1", ...
 "patches": [
  {"name": "cut_0", "role": "periodic", "faces": [[0, 1, 5, 4], ...],
   "periodic": {"partner": "cut_1",
                "motion": {"rotation": {"point": [0, 0, 0], "axis": [0, 0, 1], "angle_deg": 45}}}},
  {"name": "cut_1", "role": "periodic", "faces": [[2, 3, 7, 6], ...],
   "periodic": {"partner": "cut_0",
                "motion": {"rotation": {"point": [0, 0, 0], "axis": [0, 0, 1], "angle_deg": -45}}}}]}
```

A translation is `{"translation": [x, y, z]}`. The motion of a patch map's
pair (`patch.set_role` with a `partner`, [periodic pairs](m2-stl.md#periodic-pairs))
is the same object. The check of the topology refuses a pair whose two
sides do not repeat block for block: every block face of the first side,
its corners carried by the motion, must have the corners of a block face of
the second within a quarter of the first side's shortest block edge (the
two cut faces of a faceted part lie on different facets, so their corners
differ by a little), and the partner's motion must bring them back.

The grid makes the match. After TFI each node of the second side is taken
for the image of the nearest node of the first; the variational smoother
moves the two sides as one: each node of the second side shares the free
coordinates of its node of the first, its directions those of that node
carried by the motion, so a move is weighed with the cells on both sides
(TFI and the elliptic grid hold the sides); then every node of the second
side is set to the image of its node of the first, and a node on
both sides (on the axis of a half turn) onto the axis. The written mesh is
checked as FoehnCraft pairs it: every face of the first side, carried by
the motion, must be a face of the second, node for node within 1e-6 of the
face's size, their area vectors facing each other. A grid that does not
match is refused. In the report, `smoothing.periodic` gives each pair's
nodes and the largest move that closed it, `smoothing.periodic_nodes` how
many node pairs the variational smoother moved as one and how many it left
apart (their freedoms differ: a node on a wall line on one side only), and
`periodic` the faces, the largest node gap and area-vector gap of the
written mesh.

`block.set_patch` keeps a pair through a rename (the partner names the new
name) and ends it when it gives one side another role: the other side gets
the role unspecified (`change.unpaired`). It does not make a pair: give
`periodic` on both patches in the topology, or pair the two patches in the
patch map with `patch.set_role` before the proposal: `kofl mesh PART PLAN
--mesher block --plan` then writes the pair into `blocks.json`, and its
gate measures the pair's faces as inner faces.

The whole part from the sector (`"output": {"full_part": true}` in the
settings of `kofl mesh`): the written sector is turned `n` times by the
pair's motion, where the turn is 360°/n, and the second cut face of each
copy is welded node for node to the first cut face of the next, so the
cut faces become inner faces and the two periodic patches leave the mesh;
a node on the axis is one node of every copy. Every copy has the cells
of the sector, so the whole part repeats exactly. Refused, with the
reason: a translated pair, a topology with no pair or more than one, a
turn that does not divide the full turn, a topology with non-conformal
interfaces, and `output.gmsh` (`mesh.msh` holds one sector). The report's
`cells`, `blocks` and `edges` are the sector's grid; `summary` and
`full_part` (copies, turn, axis, cells) the written whole part.

FoehnCraft pairs both kinds of pair: a translation (`translation`) and a
turn (`rotation_origin`, `rotation_axis`, `rotation_angle`, given on one
side only, as `bc.skeleton` writes them). It pairs a turn for steady
laminar flow and passive scalars so far, and names what else it refuses.
It refuses a sector that reaches its axis (a bowl cut to one eighth): the
cell at the axis corner has a face on each cut plane and would be its own
neighbour across the pair. Mesh such a sector as the whole part
(`output.full_part`).

## Zones and materials

A block's `domain` names the cell zone its cells go to. A topology whose
blocks have several domains is one conformal mesh of several zones, water,
a metal wall and air for example: the cells on the two sides of a contact
share its faces, and the solver mesh has one named zone per domain. What
each zone is stands in `zones` (MD-07); a topology with it has the version
1.2 (it may have periodic pairs too):

```json
{"format": "koflcraft.block-topology", "format_version": "1.2", ...
 "zones": [
  {"name": "water", "kind": "fluid", "material": "water"},
  {"name": "metal", "kind": "solid", "material": "aluminium"},
  {"name": "air", "kind": "fluid", "material": "air"}]}
```

`kind` is `fluid`, `solid` or `porous`, `material` a name FoehnCraft gives
properties to (KoflCraft sets none). `block.set_zone` sets both, and puts
blocks into a zone:

```json
{"topology": "tubes.json", "output": "tubes-2.json",
 "name": "metal", "kind": "solid", "material": "aluminium", "blocks": [4, 5, 6, 7]}
```

**Contacts keep their shape.** The faces between two domains are surfaces
of the part, like its boundary. TFI puts their nodes on the topology's
edge curves; the elliptic grid leaves them there; the variational grid
slides them along the contact: in the plane of a flat piece, on the
cylinder of a round one, both to rounding, on other curved pieces as on a
curved wall made by edge curves. Where two pieces meet (the root of a fin
on a pipe) the nodes slide along their intersection, and corners stay. This
needs no `zones`: different `domain` names are enough.

**Thin cells at a contact.** A spacing an edge law sets at a contact holds
on every grid line that leaves it, on that edge's side, as at a wall. With
`zones`, the variational grid also takes a contact between a solid and a
fluid for a wall of the fluid: orthogonal first cells of the height asked.

**What the report says.** `summary.zones` gives each zone's cells, volume,
kind and material, `summary.contacts` each contact of two zones with its
faces and area (one number: every face is shared, so both sides have it),
`smoothing.contacts` the surfaces and nodes held, and
`undeclared_fluid_contacts` every contact between two fluid zones (MD-08):
right for two parts of one fluid, a leak between two separate ones.
`mesh-evidence.json` carries the same summary, and the solver mesh the
field data `zone_kinds` and `zone_materials` (`name=value`, separated by
`;`).

## Editing a topology

Each edit tool reads a topology and writes a new, checked one, or refuses
the edit and names the blocks, edge or face concerned:

| Tool | Edit |
|---|---|
| `block.set_count` | cell count of the chain of opposite edges through an edge |
| `block.set_distribution` | spacing law of an edge: `uniform`, `geometric` (one end cell), `tanh` (both end cells, each as long as given), `growth` (cell and ratio per end, optional largest cell, even middle), `tabulated` (node positions 0 to 1) |
| `block.set_edge_curve` | `line`, `arc` through a point, `spline` through points |
| `block.move_vertex` | move a vertex `to` a point or `by` an offset |
| `block.add_vertex`, `block.remove_vertex` | vertices |
| `block.weld_vertices` | put the first vertex of each pair onto the second; faces brought together become shared |
| `block.add_block`, `block.remove_block` | blocks, with the patches of their faces |
| `block.split_block` | split a block (and its chain) along an axis after `at` cells |
| `block.split_triangle` | turn a block with a flat corner into three around a centre |
| `block.optimize_layout` | move inner vertices and bend inner edges toward orthogonal cells |
| `block.set_surface` | put a patch's faces on an STL, STEP faces, a cylinder or torus; remove a surface |
| `block.set_patch` | rename a patch or set its role (a [periodic pair](#periodic-pairs) is kept by a rename and ended by another role) |
| `block.set_zone` | say what a [zone](#zones-and-materials) is (kind, material) and put blocks into it |
| `block.set_faces` | put boundary faces of blocks on a patch and on a surface or none |
| `block.set_tie` | tie a corner to a point, a line or the wall of an STL or STEP surface, or free it (1.3) |
| `block.set_edge_way` | how an edge finds its way on the geometry, with must-pass points (1.3) |
| `block.set_block_name` | name a block (1.3) |

For example, split the core block of a pipe halfway along its axis:

```json
{"topology": "pipe.json", "block": 0, "axis": 2, "at": 20, "output": "pipe-split.json"}
```

```
kofl call block.split_block --input split.json
```

### The blocking editor's gate

`kofl`'s tools check the topology before and after each edit and refuse an
edit that would leave it failing the check. MurmelCraft's blocking editor
calls the same edits from the shared crate with a lighter gate
(`mesh_blocking::edit::apply_with(file, edit, Gate::Sound)`, BS-38): the
topology must only be sound (format, recipes, revolutions and edge laws
whole, every point finite, every index naming a vertex that exists). What
the whole check finds (a block turned inside out, counts that clash, a file
without blocks yet) the editor lists and warns about, and the edit stands,
so an empty file takes its first corner and a drag that folds a block can
be dragged back. The splits (`split_block`, `split_triangle`, `split_tet`)
still ask the whole check of the topology they start from. The gate reads
no wall, so the editor may leave `TopologyFile::meshes` out of an edit.

A weld (`block.weld_vertices`) joins blocks: weld the four corners of one
block's face onto the four of another's, and the face is shared, leaves its
patches and surfaces, and the four welded vertices go.

## The unit of a topology (format 1.4)

`"units": "mm"` (also `cm`, `m`, `in`) says the unit of every length in the
file: corners, curves, spacings, surfaces, pairs. The proposal of an STL
writes it when the STL is not in metres. The grid is written in metres, the
report keeps the numbers of the file ([mesh.md](mesh.md#units)). Without
`units` the topology is in metres and is written at the version it needs
otherwise, so older builds still read it; a file that says an older version
but holds `units` is refused.

## Recipes of the blocking editor (format 1.3)

MurmelCraft's blocking editor builds a blocking on a loaded surface. Besides
the blocks it keeps how each corner and edge was put on the geometry, so a
dragged corner stays on its line or wall and a changed geometry can be
snapped again (BS-42). Format 1.3 holds these recipes; every entry is
optional:

```json
{
  "format": "koflcraft.block-topology",
  "format_version": "1.3",
  "vertices": [[0, 0, 0], [1, 0, 0], ...],
  "ties": {
    "0": {"on": "fixed", "surface": "wall", "at": "line_corner"},
    "1": {"on": "line", "surface": "wall", "line": 4},
    "5": {"on": "wall", "surface": "wall"}
  },
  "edges": [
    {"vertices": [0, 1], "curve": {"kind": "spline", "through": [[0.5, 0.02, 0]]},
     "way": {"kind": "line", "surface": "wall", "line": 4}},
    {"vertices": [1, 5], "way": {"kind": "shortest", "surface": "wall"},
     "must_pass": [[1.0, 0.3, 0.1]]}
  ],
  "blocks": [{"vertices": [0, 1, 2, 3, 4, 5, 6, 7], "cells": [8, 8, 8], "name": "inlet core"}],
  ...
}
```

| Entry | What it says |
|---|---|
| `ties` | by vertex index; a corner without a tie is free. `fixed`: it stays at a point of the surface, `at` `line_corner` (where kept lines end or meet) or `triangle_corner` (a corner of the STL's triangles; not on STEP surfaces). `line`: it slides along line `line`, numbered as `block.check` lists them under `surface_edges` (STL crease numbers, STEP edge numbers). `wall`: it slides on the surface. |
| `way` of an edge | `rule` (the default rule: along a kept line where both ends lie on it, else the shortest path on the wall, else straight), `line` (along a line; `forward` false takes the other way round a closed line), `shortest`, `plane_cut` (with a `normal`), `nearest`, `straight`, `mean_bend` (bent as the four edges `of` bend on average: the inner edge of an O-grid). |
| `must_pass` of an edge | points the way passes through, in order from the edge's first vertex; not with `line` or `mean_bend`. |
| `name` of a block | the block's own name, for lists and messages; two blocks never share one. |

`surface` always names an STL or STEP surface of the file. A surface that a
tie or a way names stays in the file without faces, so a corner can be
tied before its block has a wall face; removing the surface
(`block.set_surface` with only its name) takes its ties and ways along.

The grid reads none of the recipes: the path an edge found is its `curve`,
as in 1.0, and `kofl mesh` grids a 1.3 file to the same mesh as the file
without them. A file that holds no recipe is written at the version it had
before, byte for byte, so older builds keep reading what the editor did not
touch; a file that says 1.0 or 1.2 but holds a recipe is refused. The
editor's first builds wrote recipes as version 1.1; such a file is read, and
written as 1.3 by the next edit.

The edits keep the recipes whole: a removed vertex takes its tie along and
the ties of later vertices move down with them; a vertex that a
`mean_bend` follows is not removed. A split keeps the way of an edge on
both halves, gives each must-pass point to the half it lies by, ties the
new corner to the line both ends are on (or to the wall when both ends are
on one surface and the edge runs on it), and leaves the block's name on the
half that keeps its index. A triangle or tet split ties none of its new
corners and names none of its new blocks. A way given from the edge's
other end is stored in the file's edge direction (a `line` way's
`forward` and the must-pass order turn with it).

## The wall of the blocking editor

MurmelCraft's blocking editor asks its questions of the surface through the
shared crate, so the window and the grid see the same wall (BS-39).
`mesh_blocking::Walls::of(&file)` makes one `Wall` of every STL or STEP
surface whose facets or faces are read; each has the grid's own shape and
its lines numbered as `block.check` lists them under `surface_edges`.

| Query | What it answers |
| --- | --- |
| `snap(p, &Snap)` | the point a corner put at `p` goes to and its tie: the nearest line corner within reach, else a line, else (when asked for) a triangle corner, else the closest point of the wall; `WallPoint::tie` writes the tie for `block.set_tie` |
| `ray(origin, direction)` | the first triangle the pointer's ray meets and the point of the curved wall over it |
| `normal(p)`, `inset_normal(p, radius, toward)` | the wall normal; for an inset averaged over the triangles on the same side of a crease and turned to the side asked for |
| `place(tie, p)`, `gap(tie, p)` | where a tied corner dragged to `p` goes (it slides on the wall or its line; a fixed corner goes to the nearest point of its kind), and how far `p` lies from it |
| `cut`, `section`, `duct_normal`, `square`, `section_corners` | the loops a plane cuts, the one round a point, the plane of a duct through a wall point, a section turned square to its duct, the four corners of a block face on a section |
| `march(centre, normal, distance)` | the section moved along the duct; it stops where the duct ends (`end`) or branches (`branch`) |

Every query walks the triangle tree: on a pipe of a million triangles a
ray takes about 0.01 ms, a section under 1 ms and a squared section some
40 ms. Exact STEP surfaces have no triangles, so the ray, the cuts and
triangle corners find nothing on them yet. The open rim of an STL is no
line: `block.check` numbers creases only.

`block.check` checks every tie of a file against its target and lists
the result under `ties`: how many were checked, the warnings (a corner off
its target by more than 10⁻⁴ of the surface's diagonal, a line number the
surface does not have, a surface not read) and hints (a corner tied to the
wall that lies on a line). They are warnings: the grid reads no tie.

```json
"ties": {"checked": 7, "off": 1, "warnings": [
  {"vertex": 12, "on": "line", "surface": "wall", "problem": "off_target",
   "gap": 0.005, "tolerance": 4.2e-5, "message": "corner 12 is tied to line 3 of `wall` but lies 5.000e-3 from it ..."}],
 "hints": []}
```

## Building blocks in the blocking editor

MurmelCraft's blocking editor builds blocks through the shared crate's
module `build` (BS-40), so a blocking the window builds is one `kofl`
reads and grids. Each function returns the edits of one undo step, all run
with the editor's gate, and the file they make:

| Function | What the person does |
| --- | --- |
| `block_of_corners` | clicks eight corners, old or new, the four of one face in any order, then the four across; the rings are ordered and paired, the block turned right-handed |
| `block_on_face` | pulls four corners on the wall off it (along the inset normal), sweeps a section along its duct (the march stops where the duct ends or branches), or goes straight (Alt) |
| `extrude`, `front_of` | grows outside faces of blocks, together, along their mean normal; `front_of` gives the faces joined to one that look the same way (Shift) |
| `section_under`, `duct_line` | the four tied corners of a squared section under a wall point; the duct's centre line a pull is read along |
| `split`, `split_preview` | cuts the chain through an edge at the cell border nearest the pointer; new corners on a wall face edge go onto the wall or its line, tied; the preview gives the cut's quads under the pointer |
| `remove_blocks` | removes blocks together; their faces left outside go to `open` |

A new block takes its counts from the chains it joins; the others come from
the editor. Its faces left outside are sorted: a face whose four corners
are tied to one wall, whose normal lies within 60° of the wall's and whose
middle lies on the wall goes to the patch named as that surface (role
`wall`) and onto the surface, so the grid lies on the wall; any other face
goes to the patch `open` (role unspecified), which the person names later.
`block.set_faces` does the same by hand:

```json
{"topology": "duct.json", "output": "duct2.json",
 "faces": [[12, 13, 17, 16]], "patch": "inlet", "role": "inlet"}
```

The editor may remove the last block (the file then has corners and no
blocks, which its live check lists); `block.remove_block` keeps it.

## Connecting blocks in the blocking editor

The editor's Connect tool clicks two outside faces of blocks; the shared
crate's module `build` answers with the edits of one undo step (BS-41):

| Function | What the person does |
| --- | --- |
| `connect` | clicks two faces apart: a bridge on their eight corners; or two faces that share an edge and look into one corner: a block in that corner |
| `gap_behind`, `fill_gap` | points at a face of a gap whose twelve edges are all block edges already: its four far corners, and one block that fills it |
| `weld_faces` | welds one outside face onto another (Shift + click): one `WeldVertices` edit of its four corners |
| `block_quads` | the six outward quads of a block, which the editor draws before a connection is made |

The second face's corners go over the first's with the least twist: of the
four pairings that turn one outside-wound ring against the other, the
shortest. The far corners of a corner fill complete the parallelograms
(`a + b - s` for the shared corner `s` and its neighbours `a`, `b` on the
two faces) and settle within an eighth of the faces' side on a corner of
the blocking, else on a line corner, a line or the wall, tied there. Where
the chains a connection joins disagree, a bridge takes the first face's
counts and a weld those of the face welded onto. In the file a weld is
the edit `block.weld_vertices` with four pairs:

```json
{"topology": "two.json", "output": "welded.json",
 "pairs": [[8, 1], [9, 2], [11, 6], [10, 5]]}
```

## T-junctions

A block corner may sit inside an edge of a bigger block: a T-junction
(BS-21). The topology lists such edges under `junctions`, each with the
vertices it passes through in order:

```json
"junctions": [{"edge": [1, 2], "through": [8]}]
```

The big block keeps its edge 1–2 whole; on the other side, 1–8 and 8–2 are
edges of two smaller blocks. The big edge's cell count is the sum of the
pieces' counts, and the face of the big block is gridded first, so the
smaller blocks' faces take its nodes: the cells still meet node for node,
and the mesh is plain hexahedra for every solver. `block.check` lists the
junction edges and the coarse faces they make (`t_junctions`).

`block.split_triangle` with `"stop": "t_junction"` uses them: the new row of
cells stops at the neighbouring blocks instead of cutting every block on its
way to the boundary. The neighbours keep their blocks and carry the new cells
in their counts; a count solve picks one integer per chain, close to the
counts before the split, so that every sum adds up. The result reports what
the solve did (`counts`). In a conforming mesh the new cells still run along
the chain to the boundary; what stops at the T-junction are the block cuts.

`block.optimize_layout` on a topology that is not extruded along z (or that
has T-junctions) finds prism-shaped blocks by geometry (a block edge flatter
than 150° at both ends), and tet-shaped blocks (see below), and tries the
split there, with the T-junction stop
and with the sheet. It keeps a split only when the blocks it touches get a
worst angle at least 2° lower and a worst scaled Jacobian of 0.4 or more, and
the whole grid gets no worse and grows by at most 10 % of its cells. There is
no 3D layout optimisation; the report (`mode: 3d`) lists every split kept and
every candidate left, with the reason.

Faces must be covered in strips (the cuts run from one side of the big face
to the other). Elliptic smoothing and the edits that add, remove or split
blocks or set chain counts refuse a topology with T-junctions for now; use
the TFI grid.

## Tet blocks

A block shaped like a tetrahedron (three faces at one corner P0 are
triangles, each with a nearly flat corner, and the other three faces form the
fourth triangle) has poor cells near its flat corners. `block.split_tet`
splits it into the four hexahedra of the tetrahedron, one at each corner:

```json
{"topology": "tet.json", "output": "tet-split.json", "block": 0}
```

```sh
kofl call block.split_tet --input split-tet.json
```

The fourth triangle keeps its grid, so a block on it is untouched. The three
edges at P0 get `cells` more cells (the mean of the block's counts when
absent). A block on one of the three triangles at P0 is split into three with
the tet, together with every block stacked on it, so the faces still meet
node for node; the new cells run on as one row, through blocks on the edges
at P0, ended as `stop` says (`sheet` cuts them, `t_junction` keeps them whole
with a T-junction). `block.optimize_layout` in 3D tries tet-shaped blocks
too, with the same keep rule as the prism splits.

## Limits

- Proposed blocks (`block.propose`) cover pipe regions and round
  T-junctions so far; other junctions, chambers and bodies in the flow are listed as not blocked.
- Hexahedral blocks only; one layer of blocks for the 2D-extruded tools
  (`split_triangle`, `optimize_layout`).
- The block mesher writes `foehncraft.vtu`, not yet the blocked
  `foehncraft.vtkhdf` of the polyhedral bundles.
- A contact between two zones is held on its TFI shape in the elliptic
  grid, without the wall terms there; contacts across a T-junction keep
  their shape too, but a spacing holds only on the block edges there.
- Joining a block region to a polyhedral one (MD-23) is decided but not
  built.
