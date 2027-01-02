# Polyhedral and layered meshes

Part of the [Example gallery](../gallery.md): unstructured meshes from
KoflCraft's Voronoi and median-dual generators, from a box with four sites
up to FoehnCraft's seven-tube furnace. Every mesh but the M1 box is built
by `kofl mesh` ([mesh.md](../mesh.md)); what differs between the entries
is their settings, not the command. Each picture is the mesh's
`foehncraft.vtu` (or the exported `.vtu`) opened in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft), coloured by patch
or by cell type, cut open with a clip plane where it says so, and written
by its headless `export.image`.

Every entry runs from the repository root. `kofl` is `target/release/kofl`
(`cargo build --release -p mesh-cli`), outputs go to `out/` and must not
exist yet. The inputs are the test fixtures in
[test-fixtures/](../../test-fixtures/) and the files in
[examples/gallery/polyhedral/](../../examples/gallery/polyhedral/). The
whole page is made again with
`MURMEL=/path/to/murmel python3 tools/gallery/poly_gallery.py target/release/kofl target/gallery`
([tools/gallery](../../tools/gallery/README.md)); the times below are
from that run on a 4-core cloud machine (the build time of
`report.json`, `generation_seconds`).

Entries M1 to M3 show the basics; the others carry the number of the
pull request that added the feature. The channel, the analytic sweeps and the bulk and
layered elbow of the first milestones had commands of their own, which
went with the one meshing command (2026-11-30).

| # | Example | Command or tool | Cells, time |
| --- | --- | --- | --- |
| M1 | [Four Voronoi cells in a box](#box) | `generate` | 4, < 0.1 s |
| M2 | [A box STL with local sizes](#box-sizes) | `size.sources` | 13,911, 6 s |
| M3 | [The elbow, polyhedral and auto](#elbow) | `--mesher auto` | 14,797 and 19,200, 3 s each |
| 26 | [The Manifold duct](#manifold) | settings from a file | 138,115, 41 s |
| 30 | [From a bare STL](#bare-stl) | `patch.detect_ports` | 59,580, 21 s |
| 57 | [A furnace with flush openings](#furnace) | named patches, `layers.none_on` | 16,917, 4 s |
| 57b | [The seven-tube furnace](#furnace-7) | FoehnCraft gallery 259 | 223,340, 67 s |
| 60 | [Yielding layers and a hex core](#furnace-variants) | `layers.yield_on`, `mesher.core` | 38,441 and 18,930, 4 and 7 s |
| 70 | [Baffle, plate and probe in a pipe](#pipe-shells) | `patch.propose`, `bc.skeleton`, `shell.add`, `grading.add` | 36,311, 21 s |
| 290 | [The T-junction of the quick start, coarse and finer](#quickstart-t-junction) | `size`, `layers`, a MurmelCraft surface file or a patch map | 21,966 and 70,838, 25 and 66 s |
| 352 | [Wall layers in the corners of a square tee](#layer-corners) | `layers`, `advanced.plain_layer_growth` | 36,686, 9 s |
| 257 | [A STEP part on its exact faces](#step-elbow) | `kofl mesh part.step` | 28,267, 12 s |
| 302 | [A broken STL repaired](#heal) | `kofl heal` | surface |
| 362 | [Own layers at each inlet and outlet](#opening-layers) | `layers.openings` | 21,467, 42 s |
| 376 | [Cubes cut at the wall layers (experimental)](#hex-cut) | `mesher.core: hex_cut` | 88,937, 11 s |

Every mesh below has no inverted face and no tangled cell and passes the
solver rules KoflCraft checks before it writes the hand-off
(`mesh-evidence.json`, `summary.inverted_faces` and
`summary.tangled_cells` 0). The cell counts are those since 2026-12-04,
when cells that would be tangled came to be split (CORE-09): 0.2 to 6.6 %
more than before.

---

<a id="box"></a>
## M1. Four Voronoi cells in a box

<img src="../figures/gallery/poly_box.jpg" alt="A unit cube cut into four Voronoi cells, coloured by their number of faces from 6 (light) to 8 (dark red)." width="400" height="250">

The smallest case: a unit box and four sites, clipped Voronoi cells that
fill the box exactly. It is the reference for the polyhedral cell format
every larger mesh uses.

```
kofl generate test-fixtures/box-4.json out/box.json
kofl export out/box.json vtu out/box.vtu
```

Check: 4 cells, total volume 1 to roundoff (`kofl check out/box.json`).

<a id="box-sizes"></a>
## M2. A box STL with local sizes

<img src="../figures/gallery/poly_box_sizes.jpg" alt="Left: a unit box meshed from an STL, cut open, polyhedra and wall layers coloured by cell type. Right: a flat cut at a quarter height, small cells near the probe point at the lower left and along a diagonal band." width="800" height="250">

A closed STL with local sizes from the settings (`size.sources`): a point
datum (`probe`, size 0.02 near (0.25, 0.25, 0.25)) and a coordinate
region (`band`, a diagonal slab of size 0.03 in its own frame), at most
0.25 elsewhere. The patch map names the inlet, the outlet and the walls
(`patch.init`, then `patch.merge` of the four side solids).

```
B=examples/gallery/polyhedral/box-sizes
kofl mesh test-fixtures/unit-box.stl out/box-sizes --patches $B/patches.json --settings $B/settings.json --handoff vtu
```

Check: 13,911 cells, 6 s; median cell size (cube root of the volume)
0.021 at the probe, 0.031 in the band and 0.041 elsewhere (the walls and
the gradation keep the rest of this small box well under 0.25). The
build report's `grading` gives the achieved sizes of each source; the
sources are described in [m2-stl.md](../m2-stl.md#size-sources).

<a id="elbow"></a>
## M3. The elbow, polyhedral and auto

<img src="../figures/gallery/poly_elbow.jpg" alt="Two L-shaped elbows of five unit cubes, cut flat and seen from above. Left: polyhedra with wall layers. Right: hexahedra swept from port to port." width="800" height="250">

The same STL and patch map with two settings: the default polyhedral
mesher (a median-dual core with wall layers) at level `fine`, and
`--mesher auto`, which sweeps the elbow from port to port with
hexahedra (an H-grid for its square section) with the same three wall
layers.

```
E=test-fixtures/elbow
kofl mesh $E/elbow.stl out/elbow --level fine --handoff vtu
kofl mesh $E/elbow.stl out/elbow-auto --mesher auto --handoff vtu
```

Check: polyhedral 14,797 cells (9,204 in the wall layers), 3.0 s;
auto one sweep of 19,200 hexahedra, minimum scaled Jacobian 0.50, 2.9 s.
`--plan` shows the regions auto would choose without building. Both
take the patch map `patches.json` beside the STL.

<a id="manifold"></a>
## 26. The Manifold duct

<img src="../figures/gallery/poly_manifold.jpg" alt="Left: the Manifold, an inlet pipe bending into a box with an outlet pipe, coloured by patch. Right: the same mesh cut in half, polyhedra filling the pipes and the box." width="800" height="250">

A real nonconvex STL (90,894 triangles) with pipe roundings and sharp
edges. The wall is remeshed in Rust onto the STL to a chord tolerance of
0.05 and the volume built from it; the patch map is made
by hand, and the sizes are in its settings file
([fixture](../../test-fixtures/manifold/README.md)).

```
M=test-fixtures/manifold
kofl mesh $M/manifold.stl out/manifold --patches $M/patches.json --settings $M/settings.json --handoff vtu
```

Check: 138,115 cells (88,464 in the wall layers), wall within 0.050 of
the STL both ways (`scaffold.wall_deviation`), volume 0.029 % below the
STL.

<a id="bare-stl"></a>
## 30. From a bare STL

<img src="../figures/gallery/poly_bare_stl.jpg" alt="Left: the Manifold meshed from the bare STL, coloured by patch, the detected inlet cap in red. Right: the same mesh cut in half." width="800" height="250">

The same STL with no patch map and no settings: `patch.detect_ports`
finds the two pipe end caps (score 1.0 each, the next candidate 0.78),
and `kofl mesh` sizes the mesh from the smaller port at its default
level `coarse`.

```
mkdir -p out/bare && cp test-fixtures/manifold/manifold.stl out/bare/ && cd out/bare
echo '{"surface": "manifold.stl", "output": "ports.json"}' > detect.json
kofl call patch.detect_ports --input detect.json
kofl mesh manifold.stl mesh --patches ports.json --handoff vtu
```

Check: 59,580 cells, wall within 0.10 of the STL, volume 0.065 % below
the STL. Which cap is the inlet is a guess: check the centres in the
result and pass `inlet` and `outlet` to swap them
([nonconvex-duct.md](../nonconvex-duct.md#from-a-bare-stl)).

<a id="furnace"></a>
## 57. A furnace with flush openings

<img src="../figures/gallery/poly_furnace.jpg" alt="Left: a box furnace cut open, coloured by patch: the roof, the front wall with the burner disc, the side walls. Right: a close-up of the tube under the roof, a ring of hexahedral layers around it and polyhedra in the chamber." width="800" height="250">

FoehnCraft's radiation furnace (gallery 259) with one tube: a burner disc
and an outlet flush with their walls, six named patches (`walls`,
`front`, `tubes`, `sides`, `burner`, `outlet`), three layers on every
wall except the side walls (`"layers": {"none_on": ["sides"]}`, PR #59),
so the tube layers run straight into them.

```
F=test-fixtures/furnace
kofl mesh $F/furnace.stl out/furnace --patches $F/furnace.patches.json --settings $F/settings.json --handoff vtu
```

Check: 16,917 cells, every patch keeps its name and role in the hand-off
(the burner is a `velocity-inlet`, the outlet a `static-pressure-outlet`).

<a id="furnace-7"></a>
## 57b. The seven-tube furnace

<img src="../figures/gallery/poly_furnace_7.jpg" alt="Left: the furnace with seven tubes under the roof, cut open and coloured by patch. Right: a close-up of three tubes, each in its ring of layers, polyhedra between them." width="800" height="250">

The furnace of FoehnCraft's gallery 259 as FoehnCraft runs it: seven
tubes, five layers (first 2 mm, growth 1.2), wall sizes 0.021 to 0.125 m.
The STL and its patch map are made with Gmsh (`pip install gmsh
numpy`); the sizes are in `settings-7.json`.

```
mkdir -p out/furnace-7-input && cd out/furnace-7-input
sed 's/"Mesh.MeshSizeFromCurvature", 24/"Mesh.MeshSizeFromCurvature", 48/' \
  ../../test-fixtures/furnace/make_furnace.py > make_furnace7.py
python3 make_furnace7.py furnace-7.stl 7
kofl mesh furnace-7.stl ../furnace-7 --patches furnace-7.patches.json \
  --settings ../../examples/gallery/polyhedral/furnace-7/settings-7.json --handoff vtu
```

Check: 170,542 STL facets, 223,340 cells (156,405 in the layers), wall
within 0.00075 m of the STL, built in 67 s.

<a id="furnace-variants"></a>
## 60. Yielding layers and a hex core

<img src="../figures/gallery/poly_furnace_variants.jpg" alt="Left and middle: the tube of the one-tube furnace where it meets a side wall, cut flat at the tube's height and seen from above; left the side wall has no layers, middle its layers yield and the tube layers run through them down to the wall. Right: the furnace cut open with the hex core, octree cubes in the middle of the chamber." width="800" height="167">

Two opt-in variants of the furnace settings. `"layers": {"yield_on":
["sides"]}` (PR #60) keeps the side walls' layers and lets the tube
layers run through them; `"mesher": {"core": "hex_core"}` (PR #68) fills
the bulk with the cubes of a balanced octree and joins them to the layers
with the median dual.

```
F=test-fixtures/furnace V=examples/gallery/polyhedral/furnace-variants
kofl mesh $F/furnace.stl out/furnace-yield --patches $F/furnace.patches.json --settings $V/settings-yield.json --handoff vtu
kofl mesh $F/furnace.stl out/furnace-hex-core --patches $F/furnace.patches.json --settings $V/settings-hex-core.json --handoff vtu
```

Check: yield 38,441 cells (the side walls now have 7,500 faces instead
of 1,190); hex core 18,930 cells with 380 cubes (258 of 0.25 m, 80 of
0.125 m, 42 of 0.0625 m, `scaffold.build.hex_core`). Both settings are
the fixture's with one line changed.

<a id="pipe-shells"></a>
## 70. Baffle, plate and probe in a pipe

<img src="../figures/gallery/poly_pipe_shells.jpg" alt="Left: a round pipe with its walls hidden, showing the inlet and outlet discs, a half baffle across the pipe and a small tilted plate, each shell side in its own patch colour. Right: a flat cut along the pipe, the cells finer along the plate and around the probe sphere." width="800" height="250">

The whole agent workflow on a bare STL, one tool per step: propose the
patches (PR #62), name them and give them roles, write the FoehnCraft
boundary-condition skeleton, add a half baffle and a free plate
(zero-thickness shells, PR #70 and #72) and a sphere datum of size 0.25
(`grading.add`, PR #64) to the settings, then mesh at level `fine`. Each
tool writes a new file, so every step can be checked or undone.

```
mkdir -p out/pipe-shells && cp examples/gallery/polyhedral/pipe-shells/* out/pipe-shells/ && cd out/pipe-shells
python3 make_pipe.py pipe.stl
kofl call patch.propose --input propose.json      # opening_1, opening_2, walls
kofl call patch.rename --input name-in.json       # opening_1 -> inlet
kofl call patch.rename --input name-out.json      # opening_2 -> outlet
kofl call patch.set_role --input role-in.json
kofl call patch.set_role --input role-out.json    # -> patches.json
kofl call bc.skeleton --input skeleton.json       # -> case.toml for FoehnCraft
kofl call shell.add --input baffle.json           # -> settings-1.json
kofl call shell.add --input plate.json            # -> settings-2.json
kofl call grading.add --input probe.json          # -> settings.json
kofl mesh pipe.stl mesh --patches patches.json --settings settings.json --level fine --handoff vtu
```

Check: 36,311 cells; the shells are the patches `baffle`/`baffle_back`
(337 and 338 faces, equal areas) and `plate`/`plate_back` (area equal
to the polygon, 12.24); the probe's 1,598 core cells have a median size
of 0.27 against 0.38 elsewhere (`report.json`, `grading`). `case.toml`
has `[boundary.inlet]` (`velocity-inlet`), `[boundary.outlet]`
(`static-pressure-outlet`) and `[boundary.walls]` (`wall`), each value a
TODO for FoehnCraft.

<a id="quickstart-t-junction"></a>
## 290. The T-junction of the quick start, coarse and finer

A pipe of 50 mm with a branch of 28 mm, one half with a symmetry plane:
two inlets, one outlet. The two meshes differ only in the cell size inside
(2 to 5 mm and 1.2 to 2.5 mm). The two wall layers stay the same, 1.2 mm
and 1.44 mm, because the wall functions of the solver need a thick first
cell (mean y⁺ 31 and 30). The [quick start](../quickstart.md) explains
the settings, and the [FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md)
solves both meshes.

![A cut through the pipe on the coarse and the finer mesh: thin layers along the wall, polyhedral cells inside](../figures/quickstart/cut.jpg)

The inputs are in FoehnCraft's
[examples/quickstart](https://github.com/chiefenne/Foehncraft/tree/main/examples/quickstart);
from that folder:

```
kofl mesh t_junction.stl mesh_coarse --patches patches_ready.json --settings mesh_coarse.json
kofl mesh t_junction.stl mesh_fine --patches patches_ready.json --settings mesh_fine.json
```

Check: 21,966 and 70,838 cells, no inverted face, no tangled cell; the
fitted volume differs from the STL by -0.30 % on the coarse mesh. FoehnCraft
counts 2 faces with a skewness above 0.9 on the coarse mesh and none on the
finer one.

<a id="layer-corners"></a>
## 352. Wall layers in the corners of a square tee

![A cut across the square duct with six wall layers, coloured by the worst face angle of each cell. Left: the layers are pressed thin in the corners and red cells sit at their tips. Right: the layers keep their height into the corners and the red cells are gone](../figures/gallery/poly_layer_corners.jpg)

Six wall layers, 0.128 high in all, in a duct of side 1 whose wall cells are
up to 0.15 wide. Along the wall normals the layers beside a corner run into
the layers of the other wall and are pressed thin. Now the layers next to a
corner turn towards it and keep their height. This is the default; the left
mesh uses `"advanced": {"plain_layer_growth": true}`.

```
kofl mesh test-fixtures/tee/tee.stl out/tee-corners --patches test-fixtures/tee/tee.patches.json --settings examples/gallery/polyhedral/layer-corners/settings.json
kofl mesh test-fixtures/tee/tee.stl out/tee-plain --patches test-fixtures/tee/tee.patches.json --settings examples/gallery/polyhedral/layer-corners/settings-plain.json
```

| `layer_growth` in report.json | wall normals | now |
|---|---|---|
| height kept, mean over the wall (`mean_share`) | 80.3 % | 98.2 % |
| wall points below the full height (`squeezed`) | 1,871 of 2,733 | 289 of 2,733 |
| faces between layer cells above 70° (`beside.above_70`) | 63 | 14 |
| mean angle of those faces | 13.4° | 17.2° |

The mean angle rises because the full layers lean towards the corners. The
picture is made by
`python3 tools/gallery/layer_corners_gallery.py target/release/kofl target/gallery`;
more parts are in the
[research note](../../research/smooth-layer-growth.md). Recipe
[352](../recipes/polyhedral.md#layer-heights).

<a id="step-elbow"></a>
## 257. A STEP part on its exact faces

<img src="../figures/gallery/poly_step_elbow.jpg" alt="A pipe bend meshed from its STEP file: the patches in their colours, and the bend cut open with polyhedra inside and prism layers at the wall." width="800" height="250">

The same elbow as [M3](#elbow), from CAD instead of an STL: the wall
follows the exact cylinder and torus, not the facets of a file.

```
mkdir -p out/step-elbow && cp test-fixtures/block-bench/elbow.step examples/gallery/polyhedral/step-elbow/*.json out/step-elbow/
cd out/step-elbow
kofl call patch.propose --input propose.json     # opening_1, opening_2, walls
kofl call patch.set_role --input inlet.json
kofl call patch.set_role --input outlet.json     # -> elbow.patches.json
kofl mesh elbow.step mesh --handoff vtu
```

Check: 28,267 cells. Recipe: [Mesh a STEP part](../recipes/polyhedral.md#step).

<a id="heal"></a>
## 302. A broken STL repaired

<img src="../figures/gallery/poly_heal.jpg" alt="The Manifold duct from below. Left, with a round hole in its wall; right, the hole is closed." width="800" height="250">

A small script breaks the Manifold duct on purpose: a hole in the wall,
triangles turned round, triangles doubled. `kofl heal` lists what is wrong
with the place of each, and `--all` repairs it into a new file.

```
mkdir -p out/heal && cd out/heal
python3 ../../examples/gallery/polyhedral/heal/break_stl.py ../../test-fixtures/manifold/manifold.stl broken.stl
kofl heal broken.stl                              # what is wrong, and where
kofl heal broken.stl healed.vtkhdf --all          # repaired into a new file
```

Check: 1 hole, 2,173 turned and 25 doubled triangles found, all repaired.
Recipe: [Repair a broken STL](../recipes/polyhedral.md#heal).

<a id="opening-layers"></a>
## 362. Own layers at each inlet and outlet

<img src="../figures/gallery/poly_opening_layers.jpg" alt="A T-junction cut in half: on the left the whole cut; on the right, close up, the outlet with five straight rows of cells that grow towards it, over the wall layers." width="800" height="250">

Straight rows of cells at an opening give a clean inflow and a calm
outlet. Here the outlet gets five growing rows, the hot inlet two thin
ones, and the cold inlet the default.

```
J=test-fixtures/quickstart-junction
kofl mesh $J/t_junction.stl out/opening-layers --patches $J/patches_ready.json \
  --settings examples/gallery/polyhedral/opening-layers/settings.json --handoff vtu
```

Settings: [settings.json](../../examples/gallery/polyhedral/opening-layers/settings.json).
Check: 21,467 cells. Recipe [362](../recipes/polyhedral.md#opening-layers).

<a id="hex-cut"></a>
## 376. Cubes cut at the wall layers (experimental)

<img src="../figures/gallery/poly_hex_cut.jpg" alt="The furnace cut open: cubes fill the chamber, finer towards the walls and the tube, and are cut where the thin wall layers begin; on the right a close-up of the ring of layers round the tube." width="800" height="250">

FoehnCraft's furnace once more, filled with cubes that are cut where the
wall layers begin. It suits large boxes with few curved walls; the
[meshing guide](../meshing-guide.md) says when to use it.

```
F=test-fixtures/furnace
kofl mesh $F/furnace.stl out/hex-cut --patches $F/furnace.patches.json \
  --settings examples/gallery/polyhedral/hex-cut/settings.json --handoff vtu
```

Settings: [settings.json](../../examples/gallery/polyhedral/hex-cut/settings.json).
Check: 88,937 cells.
