# Example gallery

What KoflCraft can do, one picture per feature. Click a picture to
jump to its example and the exact commands that make it, or scroll down
through [all examples](#all-examples).

<table>
  <tr>
    <td align="center"><a href="#polyhedral-furnace"><img src="figures/gallery/overview/layers.jpg" alt="A furnace tube wrapped in prism layers, polyhedra round it" width="280" height="175"><br>Polyhedra with wall layers</a></td>
    <td align="center"><a href="#polyhedral-box-sizes"><img src="figures/gallery/overview/sizes.jpg" alt="A box cut open: small cells along a diagonal line, large ones elsewhere" width="280" height="175"><br>Finer cells where you say</a></td>
    <td align="center"><a href="#polyhedral-hex-cut"><img src="figures/gallery/overview/hex-cut.jpg" alt="Cubes of two sizes round a tube with thin wall layers" width="280" height="175"><br>Cubes in large boxes</a></td>
  </tr>
  <tr>
    <td align="center"><a href="#assemblies-heat-exchanger"><img src="figures/gallery/overview/assembly.jpg" alt="A heat exchanger cut along its axis, water, air and metal parts in their own colours" width="280" height="175"><br>STEP assemblies: fluids and solids</a></td>
    <td align="center"><a href="#assemblies-flow-space"><img src="figures/gallery/overview/flow-space.jpg" alt="The flow space of a valve body cut open: a channel with a stepped branch" width="280" height="175"><br>The flow inside a metal part</a></td>
    <td align="center"><a href="#polyhedral-heal"><img src="figures/gallery/overview/heal.jpg" alt="A bent pipe with a hole in its wall and scattered red triangles that face the wrong way" width="280" height="175"><br>Repair a broken STL</a></td>
  </tr>
  <tr>
    <td align="center"><a href="#2d-channel-yplus"><img src="figures/gallery/overview/2d.jpg" alt="Five vanes in triangles, each wrapped in 22 thin layers" width="280" height="175"><br>2D parts with layers for a y+</a></td>
    <td align="center"><a href="#2d-channel-layouts"><img src="figures/gallery/overview/2d-quads.jpg" alt="A bent channel divided into 75 blocks of quads" width="280" height="175"><br>2D parts in quad blocks</a></td>
    <td align="center"><a href="#blocking-by-hand-tee-by-hand"><img src="figures/gallery/overview/by-hand.jpg" alt="The window of MurmelCraft with a see-through tee and blocks drawn on it" width="280" height="175"><br>Blocking by hand in MurmelCraft</a></td>
  </tr>
  <tr>
    <td align="center"><a href="#proposed-blocks-swept-vane-passage"><img src="figures/gallery/overview/proposed.jpg" alt="A wheel with swept-back vanes meshed with hexahedra" width="280" height="175"><br>Blocks proposed for you</a></td>
    <td align="center"><a href="#block-naca-cgrid"><img src="figures/gallery/overview/template.jpg" alt="A C-grid round an airfoil, each block in its own colour" width="280" height="175"><br>Blocks from a template</a></td>
    <td align="center"><a href="#polyhedral-pipe-shells"><img src="figures/gallery/overview/shells.jpg" alt="Inlet, half-moon baffle, small plate and outlet of a pipe" width="280" height="175"><br>Baffles and thin plates</a></td>
  </tr>
  <tr>
    <td align="center"><a href="#motion-valve-in-pipe"><img src="figures/gallery/overview/moving.jpg" alt="A valve in a pipe at two positions, the cells below it following" width="280" height="175"><br>Meshes that move</a></td>
    <td align="center"><a href="#porous-porous-cells"><img src="figures/gallery/overview/porous.jpg" alt="A block of gyroid" width="280" height="175"><br>Lattices and honeycombs</a></td>
    <td align="center"><a href="#block-finned-pipe"><img src="figures/gallery/overview/heat.jpg" alt="The air temperature round a finned pipe" width="280" height="175"><br>Solved in FoehnCraft</a></td>
  </tr>
</table>

## Find your case

| I have | I want | Go to |
|---|---|---|
| an STL or STEP part | a mesh in one command | [polyhedra and layers](gallery/polyhedral.md) |
| a broken STL | a closed one | [repair](gallery/polyhedral.md#heal) |
| a STEP file with several bodies | fluids and solids in one mesh | [assemblies](gallery/assemblies.md) |
| only the metal of a part | the flow space inside | [flow space](gallery/assemblies.md#flow-space) |
| a thin or flat part | a fast 2D mesh | [2D parts](gallery/2d.md) |
| a pipe, a chamber or a vaned wheel | hexahedra, without drawing blocks | [proposed blocks](gallery/proposed-blocks.md) |
| a standard shape (pipe, elbow, airfoil) | hexahedra from a few numbers | [templates](gallery/block.md) |
| my own idea of the blocks | to draw and change them | [blocking by hand](gallery/blocking-by-hand.md) |
| a piston or a valve | meshes for a whole cycle | [moving meshes](gallery/motion.md) |
| a catalyst or a lattice | the geometry from a short file | [porous structures](gallery/porous.md) |

Short command sequences for everyday tasks are in [Recipes](recipes.md),
complete engineering cases in the [Application gallery](applications.md),
and the choice between the meshers in the
[meshing guide](meshing-guide.md).

## Categories

Click a category to see only its examples.

Each page says from which folder its commands run; `kofl` is built by
`cargo build --release -p mesh-cli` (`target/release/kofl`). The pictures
are the meshes opened in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft) and written by its
headless `export.image`, or drawn by `kofl` itself; the scripts that make
them are in [tools/gallery](../tools/gallery/README.md).

An example's number is the pull request that added the feature it shows
("gallery 71" always means the same entry); its recipe carries the same
number.

| Category | What it covers | Examples |
|---|---|---|
| [Block-structured meshes](gallery/block.md) | multi-block hexahedral meshes from templates (channel, pipe O-grid, elbow, airfoil C-grid, three-element airfoil, triangle and tetrahedron), the variational grid against TFI, block grids on the exact faces of a STEP file, the edit tools, the tri-center split of flat corners; blocks coloured and exploded | 37, 37b, 44, 44b, 48, 67, 71, 71b, 143, 154, 242, 293 |
| [Proposed blocks](gallery/proposed-blocks.md) | KoflCraft draws the blocks, you confirm: a bent pipe, a stepped chamber, a wheel with straight and with swept-back vanes | 176, 211, 227, 296 |
| [Blocking by hand](gallery/blocking-by-hand.md) | draw the blocks of a tee in MurmelCraft, change 2D blocks there with the mouse or with `kofl` by number | 245, 344, 348 |
| [Polyhedral and layered meshes](gallery/polyhedral.md) | Voronoi and median-dual meshes: a box, a box STL with local sizes, an elbow polyhedral and with `--mesher auto`, the Manifold duct (by hand and from a bare STL), FoehnCraft's furnace with one and seven tubes, yielding layers, a hex core, a pipe with a baffle, a plate and a probe made tool by tool, a STEP part on its exact faces, a broken STL repaired, own layers at each opening, and cubes cut at the wall layers | M1, M2, M3, 26, 30, 57, 57b, 60, 70, 257, 290, 302, 352, 362, 376 |
| [STEP assemblies and flow spaces](gallery/assemblies.md) | fluids and solids in one mesh: a finned tube, a ball valve, a heat exchanger with its materials; the flow space of a valve body | 252, 252b, 253, 254 |
| [2D parts](gallery/2d.md) | a flue gas channel with vanes: triangles with quad layers, layers for a y+ and a finer wake, quads in blocks with two layouts to pick from, rounded ends | 319, 319c, 341, 342 |
| [Meshes that move](gallery/motion.md) | the motion bundle for FoehnCraft: the meshes of one cycle of a cylinder with a piston and of a valve in a pipe, node weights, renewed cell layers and their hand-over files; cuts through the axis coloured by the weight; the hand-over between two meshes that share no cell, with a field carried across | 134, 134b, 136, 136b |
| [Porous structures](gallery/porous.md) | a gyroid, a catalyst honeycomb, a wall that changes across the part | 237, 271 |
| [README slideshow](gallery/readme-tour.md) | the Manifold duct (polyhedral core, prism layers) as still images with captions | — |

<!-- examples:start -->
<details>
<summary><b>List of all examples by number</b></summary>

| # | Example | Category |
|---|---|---|
| M1 | [Four Voronoi cells in a box](#polyhedral-box) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| M2 | [A box STL with local sizes](#polyhedral-box-sizes) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| M3 | [The elbow, polyhedral and auto](#polyhedral-elbow) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 26 | [The Manifold duct](#polyhedral-manifold) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 30 | [From a bare STL](#polyhedral-bare-stl) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 37 | [A channel with two-sided wall clustering](#block-channel) | [Block-structured meshes](gallery/block.md) |
| 37b | [A pipe as an O-grid](#block-pipe-ogrid) | [Block-structured meshes](gallery/block.md) |
| 44 | [A 90° elbow](#block-elbow) | [Block-structured meshes](gallery/block.md) |
| 44b | [A C-grid around a NACA 2412](#block-naca-cgrid) | [Block-structured meshes](gallery/block.md) |
| 48 | [Splitting the core of a pipe](#block-pipe-split) | [Block-structured meshes](gallery/block.md) |
| 57 | [A furnace with flush openings](#polyhedral-furnace) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 57b | [The seven-tube furnace](#polyhedral-furnace-7) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 60 | [Yielding layers and a hex core](#polyhedral-furnace-variants) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 67 | [A three-element airfoil with an optimised layout](#block-multi-element) | [Block-structured meshes](gallery/block.md) |
| 70 | [Baffle, plate and probe in a pipe](#polyhedral-pipe-shells) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 71 | [A flat corner split into three blocks](#block-triangle-split) | [Block-structured meshes](gallery/block.md) |
| 71b | [A triangle and a tetrahedron as hexahedra](#block-tri-center) | [Block-structured meshes](gallery/block.md) |
| 134 | [A cylinder with a piston](#motion-cylinder-piston) | [Meshes that move](gallery/motion.md) |
| 134b | [A valve in a pipe](#motion-valve-in-pipe) | [Meshes that move](gallery/motion.md) |
| 136 | [A hand-over between two different meshes](#motion-cylinder-alternate) | [Meshes that move](gallery/motion.md) |
| 136b | [A hand-over between two meshes of an elbow](#motion-elbow-handover) | [Meshes that move](gallery/motion.md) |
| 140 | [A valve that moves in a mesh of kofl mesh](#motion-engine-chamber-valve) | [Meshes that move](gallery/motion.md) |
| 143 | [A round T-junction: TFI against the variational grid](#block-tee-variational) | [Block-structured meshes](gallery/block.md) |
| 144 | [KoflCraft chooses the meshes of a valve cycle](#motion-engine-planner) | [Meshes that move](gallery/motion.md) |
| 154 | [A chamber under a barrel roof, on the faces of a STEP file](#block-barrel-step) | [Block-structured meshes](gallery/block.md) |
| 176 | [A bent pipe](#proposed-blocks-bent-pipe) | [Proposed blocks](gallery/proposed-blocks.md) |
| 211 | [A pipe with a stepped chamber](#proposed-blocks-stepped-chamber) | [Proposed blocks](gallery/proposed-blocks.md) |
| 227 | [A wheel with straight vanes](#proposed-blocks-vaned-passage) | [Proposed blocks](gallery/proposed-blocks.md) |
| 237 | [A gyroid and a catalyst honeycomb](#porous-porous-cells) | [Porous structures](gallery/porous.md) |
| 242 | [A finned pipe: water, metal and air in one mesh, solved by FoehnCraft](#block-finned-pipe) | [Block-structured meshes](gallery/block.md) |
| 245 | [A tee blocked with the mouse](#blocking-by-hand-tee-by-hand) | [Blocking by hand](gallery/blocking-by-hand.md) |
| 252 | [A finned tube across a duct](#assemblies-finned-tube) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 252b | [A ball valve](#assemblies-ball-valve) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 253 | [The flow space of a valve body](#assemblies-flow-space) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 254 | [A shell and tube heat exchanger with its materials](#assemblies-heat-exchanger) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 257 | [A STEP part on its exact faces](#polyhedral-step-elbow) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 271 | [A wall that changes across the part](#porous-porous-graded) | [Porous structures](gallery/porous.md) |
| 290 | [The T-junction of the quick start, coarse and finer](#polyhedral-quickstart-t-junction) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 293 | [A round T-junction blocked from its STL](#block-tee-proposed) | [Block-structured meshes](gallery/block.md) |
| 296 | [A wheel with swept-back vanes](#proposed-blocks-swept-vane-passage) | [Proposed blocks](gallery/proposed-blocks.md) |
| 302 | [A broken STL repaired](#polyhedral-heal) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 307 | [A valve that closes](#motion-valve-closing) | [Meshes that move](gallery/motion.md) |
| 319 | [A flue gas channel with five vanes](#2d-channel-2d) | [2D parts](gallery/2d.md) |
| 319c | [Wall layers for a y+, and a finer wake](#2d-channel-yplus) | [2D parts](gallery/2d.md) |
| 341 | [Quads only: pick between two block layouts](#2d-channel-layouts) | [2D parts](gallery/2d.md) |
| 342 | [Rounded ends: free quads, or an O-grid](#2d-slots) | [2D parts](gallery/2d.md) |
| 344 | [2D blocks from the command line](#blocking-by-hand-blocks-by-command) | [Blocking by hand](gallery/blocking-by-hand.md) |
| 348 | [2D blocks with the mouse](#blocking-by-hand-flat-view) | [Blocking by hand](gallery/blocking-by-hand.md) |
| 352 | [Wall layers in the corners of a square tee](#polyhedral-layer-corners) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 362 | [Own layers at each inlet and outlet](#polyhedral-opening-layers) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 376 | [Cubes cut at the wall layers (experimental)](#polyhedral-hex-cut) | [Polyhedral and layered meshes](gallery/polyhedral.md) |

</details>

## All examples

Scroll through everything, or jump to a category:
[Polyhedral and layered meshes](#all-polyhedral) ·
[STEP assemblies and flow spaces](#all-assemblies) ·
[2D parts](#all-2d) ·
[Block-structured meshes](#all-block) ·
[Proposed blocks](#all-proposed-blocks) ·
[Blocking by hand](#all-blocking-by-hand) ·
[Meshes that move](#all-motion) ·
[Porous structures](#all-porous).

---

<a id="all-polyhedral"></a>
## Polyhedral and layered meshes

[Only these examples, and how to run them →](gallery/polyhedral.md) · [to the top](#example-gallery)

<a id="polyhedral-box"></a>
### M1. Four Voronoi cells in a box

<img src="figures/gallery/poly_box.jpg" alt="A unit cube cut into four Voronoi cells, coloured by their number of faces from 6 (light) to 8 (dark red)." width="400" height="250">

The smallest case: a unit box and four sites, clipped Voronoi cells that
fill the box exactly. It is the reference for the polyhedral cell format
every larger mesh uses.

```
kofl generate test-fixtures/box-4.json out/box.json
kofl export out/box.json vtu out/box.vtu
```

Check: 4 cells, total volume 1 to roundoff (`kofl check out/box.json`).

<a id="polyhedral-box-sizes"></a>
### M2. A box STL with local sizes

<img src="figures/gallery/poly_box_sizes.jpg" alt="Left: a unit box meshed from an STL, cut open, polyhedra and wall layers coloured by cell type. Right: a flat cut at a quarter height, small cells near the probe point at the lower left and along a diagonal band." width="800" height="250">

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
sources are described in [m2-stl.md](m2-stl.md#size-sources).

<a id="polyhedral-elbow"></a>
### M3. The elbow, polyhedral and auto

<img src="figures/gallery/poly_elbow.jpg" alt="Two L-shaped elbows of five unit cubes, cut flat and seen from above. Left: polyhedra with wall layers. Right: hexahedra swept from port to port." width="800" height="250">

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

<a id="polyhedral-manifold"></a>
### 26. The Manifold duct

<img src="figures/gallery/poly_manifold.jpg" alt="Left: the Manifold, an inlet pipe bending into a box with an outlet pipe, coloured by patch. Right: the same mesh cut in half, polyhedra filling the pipes and the box." width="800" height="250">

A real nonconvex STL (90,894 triangles) with pipe roundings and sharp
edges. The wall is remeshed in Rust onto the STL to a chord tolerance of
0.05 and the volume built from it; the patch map is made
by hand, and the sizes are in its settings file
([fixture](../test-fixtures/manifold/README.md)).

```
M=test-fixtures/manifold
kofl mesh $M/manifold.stl out/manifold --patches $M/patches.json --settings $M/settings.json --handoff vtu
```

Check: 138,115 cells (88,464 in the wall layers), wall within 0.050 of
the STL both ways (`scaffold.wall_deviation`), volume 0.029 % below the
STL.

<a id="polyhedral-bare-stl"></a>
### 30. From a bare STL

<img src="figures/gallery/poly_bare_stl.jpg" alt="Left: the Manifold meshed from the bare STL, coloured by patch, the detected inlet cap in red. Right: the same mesh cut in half." width="800" height="250">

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
([nonconvex-duct.md](nonconvex-duct.md#from-a-bare-stl)).

<a id="polyhedral-furnace"></a>
### 57. A furnace with flush openings

<img src="figures/gallery/poly_furnace.jpg" alt="Left: a box furnace cut open, coloured by patch: the roof, the front wall with the burner disc, the side walls. Right: a close-up of the tube under the roof, a ring of hexahedral layers around it and polyhedra in the chamber." width="800" height="250">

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

<a id="polyhedral-furnace-7"></a>
### 57b. The seven-tube furnace

<img src="figures/gallery/poly_furnace_7.jpg" alt="Left: the furnace with seven tubes under the roof, cut open and coloured by patch. Right: a close-up of three tubes, each in its ring of layers, polyhedra between them." width="800" height="250">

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

<a id="polyhedral-furnace-variants"></a>
### 60. Yielding layers and a hex core

<img src="figures/gallery/poly_furnace_variants.jpg" alt="Left and middle: the tube of the one-tube furnace where it meets a side wall, cut flat at the tube's height and seen from above; left the side wall has no layers, middle its layers yield and the tube layers run through them down to the wall. Right: the furnace cut open with the hex core, octree cubes in the middle of the chamber." width="800" height="167">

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

<a id="polyhedral-pipe-shells"></a>
### 70. Baffle, plate and probe in a pipe

<img src="figures/gallery/poly_pipe_shells.jpg" alt="Left: a round pipe with its walls hidden, showing the inlet and outlet discs, a half baffle across the pipe and a small tilted plate, each shell side in its own patch colour. Right: a flat cut along the pipe, the cells finer along the plate and around the probe sphere." width="800" height="250">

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

<a id="polyhedral-quickstart-t-junction"></a>
### 290. The T-junction of the quick start, coarse and finer

A pipe of 50 mm with a branch of 28 mm, one half with a symmetry plane:
two inlets, one outlet. The two meshes differ only in the cell size inside
(2 to 5 mm and 1.2 to 2.5 mm). The two wall layers stay the same, 1.2 mm
and 1.44 mm, because the wall functions of the solver need a thick first
cell (mean y⁺ 31 and 30). The [quick start](quickstart.md) explains
the settings, and the [FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md)
solves both meshes.

![A cut through the pipe on the coarse and the finer mesh: thin layers along the wall, polyhedral cells inside](figures/quickstart/cut.jpg)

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

<a id="polyhedral-layer-corners"></a>
### 352. Wall layers in the corners of a square tee

![A cut across the square duct with six wall layers, coloured by the worst face angle of each cell. Left: the layers are pressed thin in the corners and red cells sit at their tips. Right: the layers keep their height into the corners and the red cells are gone](figures/gallery/poly_layer_corners.jpg)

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
[research note](../research/smooth-layer-growth.md). Recipe
[352](recipes/polyhedral.md#layer-heights).

<a id="polyhedral-step-elbow"></a>
### 257. A STEP part on its exact faces

<img src="figures/gallery/poly_step_elbow.jpg" alt="A pipe bend meshed from its STEP file: the patches in their colours, and the bend cut open with polyhedra inside and prism layers at the wall." width="800" height="250">

The same elbow as [M3](#polyhedral-elbow), from CAD instead of an STL: the wall
follows the exact cylinder and torus, not the facets of a file.

```
mkdir -p out/step-elbow && cp test-fixtures/block-bench/elbow.step examples/gallery/polyhedral/step-elbow/*.json out/step-elbow/
cd out/step-elbow
kofl call patch.propose --input propose.json     # opening_1, opening_2, walls
kofl call patch.set_role --input inlet.json
kofl call patch.set_role --input outlet.json     # -> elbow.patches.json
kofl mesh elbow.step mesh --handoff vtu
```

Check: 28,267 cells. Recipe: [Mesh a STEP part](recipes/polyhedral.md#step).

<a id="polyhedral-heal"></a>
### 302. A broken STL repaired

<img src="figures/gallery/poly_heal.jpg" alt="The Manifold duct from below. Left, with a round hole in its wall; right, the hole is closed." width="800" height="250">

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
Recipe: [Repair a broken STL](recipes/polyhedral.md#heal).

<a id="polyhedral-opening-layers"></a>
### 362. Own layers at each inlet and outlet

<img src="figures/gallery/poly_opening_layers.jpg" alt="A T-junction cut in half: on the left the whole cut; on the right, close up, the outlet with five straight rows of cells that grow towards it, over the wall layers." width="800" height="250">

Straight rows of cells at an opening give a clean inflow and a calm
outlet. Here the outlet gets five growing rows, the hot inlet two thin
ones, and the cold inlet the default.

```
J=test-fixtures/quickstart-junction
kofl mesh $J/t_junction.stl out/opening-layers --patches $J/patches_ready.json \
  --settings examples/gallery/polyhedral/opening-layers/settings.json --handoff vtu
```

Settings: [settings.json](../examples/gallery/polyhedral/opening-layers/settings.json).
Check: 21,467 cells. Recipe [362](recipes/polyhedral.md#opening-layers).

<a id="polyhedral-hex-cut"></a>
### 376. Cubes cut at the wall layers (experimental)

<img src="figures/gallery/poly_hex_cut.jpg" alt="The furnace cut open: cubes fill the chamber, finer towards the walls and the tube, and are cut where the thin wall layers begin; on the right a close-up of the ring of layers round the tube." width="800" height="250">

FoehnCraft's furnace once more, filled with cubes that are cut where the
wall layers begin. It suits large boxes with few curved walls; the
[meshing guide](meshing-guide.md) says when to use it.

```
F=test-fixtures/furnace
kofl mesh $F/furnace.stl out/hex-cut --patches $F/furnace.patches.json \
  --settings examples/gallery/polyhedral/hex-cut/settings.json --handoff vtu
```

Settings: [settings.json](../examples/gallery/polyhedral/hex-cut/settings.json).
Check: 88,937 cells.

---

<a id="all-assemblies"></a>
## STEP assemblies and flow spaces

[Only these examples, and how to run them →](gallery/assemblies.md) · [to the top](#example-gallery)

<a id="assemblies-finned-tube"></a>
### 252. A finned tube across a duct

<img src="figures/gallery/assembly_finned_tube.jpg" alt="A duct cut open, with a tube and three fins across it. Each body is a zone with its own colour: duct, tube, fins, the air around them and the water inside." width="800" height="250">

No settings: every body of the STEP file is a zone, and a surface over an
opening closes a fluid. Water runs in the tube, air round the fins.

```
kofl mesh test-fixtures/step-assemblies/finned_tube.step out/finned-tube --handoff vtu
```

Check: 69,219 cells in 7 zones, 33 s. Recipe
[252](recipes/polyhedral.md#assembly).

<a id="assemblies-ball-valve"></a>
### 252b. A ball valve

<img src="figures/gallery/assembly_ball_valve.jpg" alt="A ball valve cut open: the body, the ball in its seat and the water through both, each in its own colour." width="800" height="250">

The ball sits in the body on a sphere; the water goes through both.

```
kofl mesh test-fixtures/step-assemblies/ball_valve.step out/ball-valve --handoff vtu
```

Check: body 15,408, ball 8,924 and water 18,022 cells, 30 s. More small
assemblies to try: [test-fixtures/step-assemblies](../test-fixtures/step-assemblies/README.md).

<a id="assemblies-flow-space"></a>
### 253. The flow space of a valve body

<img src="figures/gallery/assembly_flow_space.jpg" alt="The flow space inside a metal block: a straight channel with a branch, its openings and walls in different colours; on the right cut open to show the wall layers." width="800" height="250">

The CAD file has only the metal. `kofl flow propose` finds the three
openings and writes them to a small text file; change names and roles
there, then mesh the space inside.

```
mkdir -p out/flow-space && cp test-fixtures/flow-parts/valve_body.step out/flow-space/ && cd out/flow-space
kofl flow propose valve_body.step valve_body.flow.toml     # finds the three openings
kofl flow check valve_body.flow.toml
kofl mesh valve_body.flow.toml mesh --handoff vtu
```

Check: 24,486 cells, 11 s; 13,660 mm³ of fluid, 13,665 in the CAD
model. The screw hole stays out of the flow. Recipe
[253](recipes/polyhedral.md#flow-space).

<a id="assemblies-heat-exchanger"></a>
### 254. A shell and tube heat exchanger with its materials

<img src="figures/gallery/assembly_heat_exchanger.jpg" alt="A shell and tube heat exchanger cut open along its axis: seven tubes through two tube sheets and three baffles in a round housing, water in the headers and tubes, air in the shell, each zone in its own colour." width="800" height="250">

13 solids, water and air. The settings give the materials by name:
`tube_*` is copper, the rest steel. The tubes and plates are thin, so
they get rows of prisms through their thickness.

```
kofl mesh test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step out/hx \
  --settings examples/gallery/assemblies/heat-exchanger.json --handoff vtu
```

Settings: [heat-exchanger.json](../examples/gallery/assemblies/heat-exchanger.json).
Check: 216,765 cells in 15 zones, 131 s at these coarse sizes. Recipe
[254](recipes/polyhedral.md#heat-exchanger). The air side on its own, from
its surface: [Application gallery](applications.md#heat-exchanger).

---

<a id="all-2d"></a>
## 2D parts

[Only these examples, and how to run them →](gallery/2d.md) · [to the top](#example-gallery)

<a id="2d-channel-2d"></a>
### 319. A flue gas channel with five vanes

<img src="figures/gallery/2d_channel.jpg" alt="A channel that turns from a narrow inlet leg into a wide outlet leg, filled with triangles; thin blue bands of quads follow the walls. On the right, close up, five teardrop vanes, each outlined in its own colour and wrapped in its own layers." width="800" height="250">

One command on a STEP file. KoflCraft sees that the part is a flat
section of constant thickness, meshes that section, and names `inlet`,
`outlet`, `walls` and `vane_1` to `vane_5`.

```
kofl mesh test-fixtures/flue-gas-channel/Flue_Gas_Channel.step out/channel --level medium
```

Check: 19,802 cells, 4,711 of them wall layers, in under a second; largest
non-orthogonality 25.7°. Recipe [319](recipes/2d.md#mesh-2d).

<a id="2d-channel-yplus"></a>
### 319c. Wall layers for a y+, and a finer wake

<img src="figures/gallery/2d_yplus.jpg" alt="The same channel with 22 wall layers. Blue bands surround every vane and squeeze together where two vanes are close; a strip of small triangles runs down from the middle vane." width="800" height="250">

Say the target y+, the speed and the fluid, and the first cell height
follows (0.059 mm here). Two zones refine the wake of the middle vane and
the inlet of the bend. Where 22 layers do not fit between the vanes, all
of them are made thinner together and none is dropped.

```
kofl mesh test-fixtures/flue-gas-channel/Flue_Gas_Channel.step out/channel-yplus --settings examples/gallery/2d/yplus.json
```

The settings are in [yplus.json](../examples/gallery/2d/yplus.json).
Check: 33,565 cells, 17,930 of them wall layers; the height comes from a
flat plate estimate, so check y+ in the solved flow. Recipe
[319c](recipes/2d.md#y-plus-wake).

<a id="2d-channel-layouts"></a>
### 341. Quads only: pick between two block layouts

<img src="figures/gallery/2d_layouts.jpg" alt="The channel in quads, laid out in blocks with dark blue edges and the cell counts written in each block. Left, 75 blocks that follow the centre lines between the walls; right, 43 longer blocks that run with the flow down the outlet leg." width="800" height="250">

`--plan` lays the blocks in two ways and shows both before anything is
meshed: along the centre lines (left) and along a cross field (right).
It says which one is better; you pick.

```
kofl mesh test-fixtures/flue-gas-channel/Flue_Gas_Channel.step out/channel-plan --cells quads --plan
kofl mesh test-fixtures/flue-gas-channel/Flue_Gas_Channel.step out/channel-quads --settings out/channel-plan/settings.json
kofl mesh test-fixtures/flue-gas-channel/Flue_Gas_Channel.step out/channel-field --settings examples/gallery/2d/cross-field.json
```

Check: 75 blocks, 8,140 cells, worst cell 0.59 (scaled Jacobian, 1 is a
perfect square), and 43 blocks, 6,580 cells, 0.69. To change single
blocks: [Blocking by hand](gallery/blocking-by-hand.md). Recipes
[325](recipes/2d.md#block-proposal) and
[341](recipes/2d.md#block-layouts).

<a id="2d-slots"></a>
### 342. Rounded ends: free quads, or an O-grid

<img src="figures/gallery/2d_slots.jpg" alt="Left, a slot with one round end: four blocks, and the round end filled with orange free quads marked 1. Right, a slot with two round ends as five blocks, an O-grid around one long middle block." width="800" height="134">

Where no block fits, KoflCraft fills the place with free quads, colours it
orange and says why (left: 8.8 % of the area). A section without any
corner becomes an O-grid (right).

```
kofl mesh test-fixtures/slot-rounded-end/slot.stl out/slot --cells quads
kofl mesh test-fixtures/slot-two-rounded-ends/slot.stl out/slot-round --settings examples/gallery/2d/cross-field.json
```

Check: 703 cells, worst 0.77, and 448 cells in 5 blocks, worst 0.84.
Recipes [324](recipes/2d.md#free-quads-in-places) and
[342](recipes/2d.md#blocks-in-round-sections).

---

<a id="all-block"></a>
## Block-structured meshes

[Only these examples, and how to run them →](gallery/block.md) · [to the top](#example-gallery)

<a id="block-channel"></a>
### 37. A channel with two-sided wall clustering

<img src="figures/gallery/block_channel.jpg" alt="Left: a square channel 0.4 m long as one block of 40 by 24 by 24 hexahedra, in the iso view, the cells growing smaller toward all four walls. Right: the channel seen along its axis, the cell lines bunching at every wall." width="800" height="250">

One block, the simplest template: cells shrink toward the four walls from
a first height of 0.3 mm (`wall_spacing`), so a wall-resolved RANS case
starts from here.

```
kofl call block.template --input template.json   # channel/
kofl mesh channel.json channel-mesh --settings settings.json --paraview   # TFI
```

Check: 23,040 cells, minimum scaled Jacobian 1.0 (every cell a box),
largest aspect ratio 27.8 at the walls.

<a id="block-pipe-ogrid"></a>
### 37b. A pipe as an O-grid

<img src="figures/gallery/block_pipe_ogrid.jpg" alt="Left: the inlet of a pipe: a square core block in the middle and four O-grid blocks around it reaching to the circular wall, each in its own colour, the cells thin at the wall. Right: the same pipe exploded, the core and the four O-grid blocks pulled apart." width="800" height="250">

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

<a id="block-elbow"></a>
### 44. A 90° elbow

<img src="figures/gallery/block_elbow.jpg" alt="Left: a 90 degree pipe elbow with straight legs, cut flat through its middle plane and seen from above, the blocks of the O-grid coloured along the bend. Right: the elbow exploded, its 25 blocks pulled apart along the bend." width="800" height="250">

The pipe O-grid swept through a bend of radius 0.15 m, with straight inlet
and outlet legs. The walls are projected onto the cylinders and the torus,
so the wall nodes lie on the true surface.

```
kofl call block.template --input template.json   # elbow/
kofl mesh elbow.json elbow-mesh --settings settings.json --paraview   # elliptic
```

Check: 25 blocks, 39,360 cells, minimum scaled Jacobian 0.706.

<a id="block-naca-cgrid"></a>
### 44b. A C-grid around a NACA 2412

<img src="figures/gallery/block_naca_cgrid.jpg" alt="Left: the whole C-grid around a NACA 2412 airfoil, a half circle in front and a wake region behind, six blocks in six colours. Right: a close-up of the airfoil, the grid lines leaving the surface at right angles and the cells growing from the wall." width="800" height="250">

Six blocks around a NACA 4-digit airfoil (or a Selig or Lednicer
coordinate file), the farfield 5 chords out and a wake of 5 chords. The
elliptic smoother with `wall_sliding` moves the wall nodes along the
contour until the grid lines leave the wall at right angles. Since 0.6.0
the default is the variational grid (entry [143](#block-tee-variational)); the
elliptic one is `{"kind": "elliptic", "wall_sliding": true}`.

```
kofl call block.template --input template.json   # naca/
kofl mesh naca.json naca-tfi --settings settings-tfi.json --paraview   # the TFI grid, for comparison
kofl mesh naca.json naca-mesh --paraview          # the default: variational, wall sliding
```

Check: 8,800 cells; the largest angle between a grid line and the wall
normal falls from 60.7° (TFI) to 0.9° (`report.json`, `smoothing.wall_angle_deg`),
the minimum scaled Jacobian rises from 0.47 to 0.84 (elliptic: 8.9° and 0.57).

<a id="block-pipe-split"></a>
### 48. Splitting the core of a pipe

<img src="figures/gallery/block_pipe_split.jpg" alt="The pipe O-grid after splitting its core block along the axis, exploded: ten blocks, the core and the four O-grid blocks each cut into a front and a back half." width="400" height="250">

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

<a id="block-multi-element"></a>
### 67. A three-element airfoil with an optimised layout

<img src="figures/gallery/block_multi_element.jpg" alt="Left: a slat, a NACA 0012 main element and a flap in an H-grid of 40 blocks, close up, each block in its own colour and thin wall rings around each element. Right: the same layout exploded, the wall rings and the blocks between the elements pulled apart." width="800" height="250">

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

<a id="block-triangle-split"></a>
### 71. A flat corner split into three blocks

<img src="figures/gallery/block_triangle_split.jpg" alt="Left: a quadrilateral block with a corner of 171 degrees, in effect a triangle, beside a second block; the cells near the flat corner are badly skewed. Middle: after block.optimize_layout the triangle is three blocks meeting at a centre and the new row of cells runs through the neighbour; the cells are nearly square. Right: the same five blocks exploded." width="1200" height="250">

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

<a id="block-tri-center"></a>
### 71b. A triangle and a tetrahedron as hexahedra

<img src="figures/gallery/block_tri_center.jpg" alt="Left: a triangle meshed as three quadrilateral blocks meeting at its centroid, exploded. Right: a regular tetrahedron meshed as four hexahedral blocks meeting at its centroid, exploded in 3-D." width="800" height="250">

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

<a id="block-tee-variational"></a>
### 143. A round T-junction: TFI against the variational grid

<img src="figures/gallery/block_tee_variational.jpg" alt="A round T-junction, main pipe along x and a branch going up, cut flat through its middle plane and coloured by non-orthogonality. Left: the TFI grid, with dark red cells up to about 65 degrees in the corners where the branch meets the main pipe. Right: the variational grid of the same topology, the grid lines bent round the junction and the worst cells near 38 degrees; note that each picture has its own colour scale." width="800" height="250">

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

<a id="block-barrel-step"></a>
### 154. A chamber under a barrel roof, on the faces of a STEP file

<img src="figures/gallery/block_barrel_step.jpg" alt="Left: a box-shaped chamber under a curved barrel roof, two blocks in orange and blue. Middle: a section across the chamber, TFI grid, coloured by non-orthogonality, dark red cells up to about 29 degrees in the upper corners under the roof. Right: the same section of the variational grid, worst cells about 13 degrees; each picture has its own colour scale." width="800" height="167">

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

<a id="block-finned-pipe"></a>
### 242. A finned pipe: water, metal and air in one mesh, solved by FoehnCraft

<img src="figures/gallery/block_finned_pipe.jpg" alt="Left: the whole section, a finned pipe in a box of air, grid lines running from the pipe out to the box. Right: the pipe with its eight fins, water in blue, metal in orange, air in light blue, the grid lines crossing from one material to the next without a gap." width="800" height="250">

A piece of a heat exchanger, 60 mm long and periodic along the pipe: outer
diameter 20 mm, wall 2 mm, eight fins of 1 × 20 mm, in an air box of
240 × 160 mm. One call gives the blocks and the FoehnCraft case, with the
cell zones `water`, `metal` and `air` ([template](block-mesher.md#finned-pipe)).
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

<img src="figures/gallery/block_finned_pipe_temperature.jpg" alt="Left: the temperature round the pipe, air at 60 °C from the left, cool pockets of air between the fins, a warm wake to the right. Right: the metal alone on its own scale, coolest at the pipe and warmest at the fins' tips." width="800" height="224">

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
PyVista, not MurmelCraft). The steps in detail: [recipe 242](recipes/block.md#finned-pipe-cht).

<a id="block-tee-proposed"></a>
### 293. A round T-junction blocked from its STL

<img src="figures/gallery/block_tee_proposed.jpg" alt="Left: the half junction with its 27 proposed blocks drawn on it. Right: the symmetry plane of the finished mesh, hexahedra in rows along both pipes that bend round the rounded edge of the branch" width="800" height="300">

The half T-junction of the [quick start](quickstart.md): a pipe of 50 mm,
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
[recipe 293](recipes/block.md#tee-proposed); test:
`cargo test --release -p mesh-engine --test block_propose round_tee`.

---

<a id="all-proposed-blocks"></a>
## Proposed blocks

[Only these examples, and how to run them →](gallery/proposed-blocks.md) · [to the top](#example-gallery)

<a id="proposed-blocks-bent-pipe"></a>
### 176. A bent pipe

<img src="figures/gallery/proposed_bent_pipe.jpg" alt="Left, the proposal: a blue bent pipe from four sides with its block edges. Right, the hexahedral mesh with its blocks pulled apart, a square core and four blocks around it." width="800" height="278">

25 blocks: a square core with four blocks round it, along the whole pipe.

```
mkdir -p out/bent-pipe && cp out/parts/bent-pipe.stl out/bent-pipe/part.stl && cd out/bent-pipe
echo '{"surface": "part.stl", "output": "p0.json"}' > propose.json
kofl call patch.propose --input propose.json
echo '{"surface": "part.stl", "patches": "p0.json", "name": "opening_1", "role": "inlet", "output": "p1.json"}' > role-0.json
kofl call patch.set_role --input role-0.json
echo '{"surface": "part.stl", "patches": "p1.json", "name": "opening_2", "role": "outlet", "output": "part.patches.json"}' > role-1.json
kofl call patch.set_role --input role-1.json
kofl mesh part.stl plan --mesher block --plan
kofl mesh plan/blocks.json mesh --confirm --paraview
```

Check: 1,536 hexahedra, worst scaled Jacobian 0.81; a round section cannot
be all squares. Recipe [176](recipes/block.md#propose-blocks).

<a id="proposed-blocks-stepped-chamber"></a>
### 211. A pipe with a stepped chamber

<img src="figures/gallery/proposed_stepped_chamber.jpg" alt="Left, the proposal: a pipe that steps out into two wider chambers in dark blue, and the bend after them in light blue as a region of its own. Right, the hexahedral mesh, each block in its own colour." width="800" height="278">

The chamber turns about the axis and the bend does not, so the part is cut
in two regions (72 and 48 blocks). The blocks meet node to node at the
cut: one mesh, no interface.

```
mkdir -p out/stepped-chamber && cp out/parts/stepped-chamber.stl out/stepped-chamber/part.stl && cd out/stepped-chamber
echo '{"surface": "part.stl", "output": "p0.json"}' > propose.json
kofl call patch.propose --input propose.json
echo '{"surface": "part.stl", "patches": "p0.json", "name": "opening_1", "role": "inlet", "output": "p1.json"}' > role-0.json
kofl call patch.set_role --input role-0.json
echo '{"surface": "part.stl", "patches": "p1.json", "name": "opening_2", "role": "outlet", "output": "part.patches.json"}' > role-1.json
kofl call patch.set_role --input role-1.json
kofl mesh part.stl plan --mesher block --plan
kofl mesh plan/blocks.json mesh --confirm --paraview
```

Check: 3,384 hexahedra, worst scaled Jacobian 0.79. Recipe
[211](recipes/block.md#propose-revolved-stretch).

<a id="proposed-blocks-vaned-passage"></a>
### 227. A wheel with straight vanes

<img src="figures/gallery/proposed_vaned_passage.jpg" alt="Left, the proposal for one passage between two vanes. Right, the mesh of the whole wheel cut across, with eight vanes in a ring." width="800" height="278">

Only one passage is blocked; its two cut faces are found and paired as
periodic. `"full_part": true` turns the passage into the whole wheel.

```
mkdir -p out/vaned-passage && cp out/parts/vaned-passage.stl out/vaned-passage/part.stl && cd out/vaned-passage
echo '{"surface": "part.stl", "output": "p0.json"}' > propose.json
kofl call patch.propose --input propose.json
echo '{"surface": "part.stl", "patches": "p0.json", "name": "zmin", "role": "inlet", "output": "p1.json"}' > role-0.json
kofl call patch.set_role --input role-0.json
echo '{"surface": "part.stl", "patches": "p1.json", "name": "zmax", "role": "outlet", "output": "part.patches.json"}' > role-1.json
kofl call patch.set_role --input role-1.json
kofl mesh part.stl plan --mesher block --plan
kofl mesh plan/blocks.json mesh --confirm --paraview
echo '{"output": {"full_part": true}}' > wheel.json
kofl mesh plan/blocks.json wheel --confirm --settings wheel.json --paraview
```

Check: 4,224 hexahedra in a passage, worst scaled Jacobian 0.81; 33,792 in
the wheel of eight.

<a id="proposed-blocks-swept-vane-passage"></a>
### 296. A wheel with swept-back vanes

<img src="figures/gallery/proposed_swept_vane_passage.jpg" alt="Left, the proposal for one strongly curved passage that turns from axial to radial. Right, the mesh of the whole wheel." width="800" height="278">

The passage turns from the axis outwards and its vane leans back with a
sharp tail. The blocks go round the vane as a ring and are stacked from
hub to shroud.

```
mkdir -p out/swept-vane-passage && cp out/parts/swept-vane-passage.stl out/swept-vane-passage/part.stl && cd out/swept-vane-passage
echo '{"surface": "part.stl", "output": "p0.json"}' > propose.json
kofl call patch.propose --input propose.json
echo '{"surface": "part.stl", "patches": "p0.json", "name": "zmin", "role": "inlet", "output": "p1.json"}' > role-0.json
kofl call patch.set_role --input role-0.json
echo '{"surface": "part.stl", "patches": "p1.json", "name": "opening_1", "role": "outlet", "output": "part.patches.json"}' > role-1.json
kofl call patch.set_role --input role-1.json
kofl mesh part.stl plan --mesher block --plan
kofl mesh plan/blocks.json mesh --confirm --paraview
echo '{"output": {"full_part": true}}' > wheel.json
kofl mesh plan/blocks.json wheel --confirm --settings wheel.json --paraview
```

Check: 3,047 hexahedra in a passage, worst scaled Jacobian 0.47; 24,376 in
the wheel of eight.

---

<a id="all-blocking-by-hand"></a>
## Blocking by hand

[Only these examples, and how to run them →](gallery/blocking-by-hand.md) · [to the top](#example-gallery)

<a id="blocking-by-hand-tee-by-hand"></a>
### 245. A tee blocked with the mouse

<img src="figures/gallery/hand_tee_editor.jpg" alt="Three screenshots of MurmelCraft with a see-through square tee. First, a yellow outline shows the section of the duct under the pointer. Second, blocks fill the main duct and the branch is being extruded, in pink. Third, all blocks are in place and the panel reads Passed: 2816 cells." width="800" height="189">

In MurmelCraft: **Section (X)** and drag along the duct for the first
block, **Extrude (E)** to grow it through the junction and up the branch,
**Split (S)** where you want a finer part, then **Save**. The panel checks
the blocks as you go. The [step by step guide](https://github.com/chiefenne/MurmelCraft/blob/main/docs/blocking-tutorial.md)
has every click.

<img src="figures/gallery/hand_tee_mesh.jpg" alt="The mesh of the tee, each block in its own colour; on the right the blocks are pulled apart." width="800" height="250">

Then mesh the saved blocks. The file here is the finished tee that comes
with MurmelCraft's guide (5 blocks, 6 cells along most edges):

```
kofl mesh examples/gallery/by-hand/tee/topo.json out/tee-by-hand --paraview
```

Check: 1,080 hexahedra in a second, worst scaled Jacobian 1.00. The tee
you build in the guide has more cells per block and gives 2,816.

<a id="blocking-by-hand-flat-view"></a>
### 348. 2D blocks with the mouse

<img src="figures/gallery/hand_flat_view.jpg" alt="Two screenshots of MurmelCraft with the blocks of the flue gas channel seen flat, every block and corner numbered. Left, block 43 is picked and pink. Right, a right-click menu on block 6 offers to split the block or the whole row, or to delete it, and a yellow line shows where the cut would run." width="800" height="250">

Open the blocks of a 2D plan in MurmelCraft, and they lie flat in front of
you. Drag a corner to move it, type the cells of the picked block, or
right-click to split or delete; the yellow line shows the cut before you
click. Every change shows its new cells at once, and can be undone.

```
kofl mesh test-fixtures/flue-gas-channel/Flue_Gas_Channel.step out/flat-plan --cells quads --plan
murmelcraft out/flat-plan/blocks.json        # change the blocks, Save
kofl mesh out/flat-plan/blocks.json out/flat-mesh
```

Needs a MurmelCraft newer than 1.1.0 (its `main`).

<a id="blocking-by-hand-blocks-by-command"></a>
### 344. 2D blocks from the command line

<img src="figures/gallery/hand_blocks_2d.jpg" alt="Close up of the blocks round the five vanes, with block and corner numbers. Left, as proposed. Right, after the changes: corner 28 below the first vane has moved, and the block there is gone, its place filled with orange free quads." width="800" height="250">

The same changes by number, for a script or an agent: read the numbers in
`blocks.svg`, change, look again. Here one corner moves, one row is split
from wall to wall, and one block is taken out; free quads (orange) fill
its place.

```
kofl mesh test-fixtures/flue-gas-channel/Flue_Gas_Channel.step out/edit-1 --cells quads --plan
kofl section set-blocks out/edit-1/blocks.json out/edit-2 --move 28=-0.01,0.005
kofl section set-blocks out/edit-2/blocks.json out/edit-3 --split-row 4=across
kofl section set-blocks out/edit-3/blocks.json out/edit-4 --delete 14
kofl mesh out/edit-4/blocks.json out/edit-mesh
```

Check: 75 blocks become 77 by the split and 76 by the deletion; 8,164
cells, 60 of them free quads, worst cell 0.50. A change that would fold a
cell is refused, and the reason is given. Recipes
[344](recipes/2d.md#set-block-cells), [345](recipes/2d.md#move-block-corner)
and [346](recipes/2d.md#split-delete-block).

---

<a id="all-motion"></a>
## Meshes that move

[Only these examples, and how to run them →](gallery/motion.md) · [to the top](#example-gallery)

<a id="motion-cylinder-piston"></a>
### 134. A cylinder with a piston

<img src="figures/gallery/motion-cylinder-piston.png" alt="Top: four cuts through the axis of a cylinder at 0, 60, 110 and 180 degrees crank angle. The head is at the top, the grey piston below moves down, and the cell layers between them, coloured from dark blue at the head (weight 0) to yellow at the piston (weight 1), grow from 2 to 18 layers. Bottom: three curves over the crank angle: the piston displacement from 0 to minus 86 mm, the cells of the mesh in use as steps from 312 to 2,808 and back, and the smallest cell volume against the stored mesh, a saw-tooth between 0.63 and 1.65 that restarts at 1 at each of the ten grey event lines." width="100%">

A closed cylinder, bore and stroke 86 mm, compression ratio 10, between a
flat head at x = 0 and a piston on a crank-slider (rod 148 mm). The mesh
is an O-grid with an H-core, 24 cells around. The head is fixed, the
piston nodes move with the piston (weight exactly 1), and the nodes of
the liner slide along it with a weight that grows linearly from the head
to the piston, so the layers between them stay evenly thick.

```
kofl motion build cylinder.json cylinder                  # one mesh for the whole cycle
kofl motion check cylinder
kofl motion build cylinder-layers.json cylinder-layers    # layers kept near 4 mm
kofl motion check cylinder-layers
```

`cylinder.json` asks for 10 layers and no events: one mesh, 1,560 cells,
whose layers stretch from 0.96 mm at top dead centre to 9.6 mm at the
bottom. `cylinder-layers.json` asks for `"layers": {"spacing": 0.004,
"growth": 1.5, "min": 2}`: the mesh is renewed whenever a layer leaves
2.7 to 6 mm, which gives 10 meshes (312 to 2,808 cells) and 10
hand-overs, the last one back to the first mesh at 360°.

Check (`cylinder-layers`): every hand-over closes to 3.8e-15 or better
(rows, columns, moments), the smallest cell volume against the stored
mesh is 0.63, largest non-orthogonality 23.0°, largest aspect ratio 4.2,
smallest clearance between piston and head 9.56 mm (the clearance height
at top dead centre), and no boundary node leaves its patch (2e-18 m).
The volume of the one-mesh bundle follows the crank-slider times the
area of the 24-sided polygon to round-off.

<a id="motion-valve-in-pipe"></a>
### 134b. A valve in a pipe

<img src="figures/gallery/motion-valve-in-pipe.png" alt="Top: four cuts through the axis of a pipe at 0, 70, 120 and 180 degrees. A narrow port comes from the top with a grey valve stem on the axis; below the port exit a grey flat valve head moves down into the wider pipe. The cells in the port are dark blue (weight 0), the cells beside and just below the valve head are yellow (weight 1), the cells further down fade back to dark blue at the outlet, and the gap between the port exit and the valve head gains layers from 2 to 8. Bottom: three curves over the angle: the valve lift from 1 to 8 mm, the cells of the mesh in use as steps from 3,456 to 4,416 and back, and the smallest cell volume against the stored mesh, which stays between 0.5 and 1 and restarts at 1 at each of the seven grey event lines." width="100%">

A pipe of 25 mm radius with a port of 12 mm radius, a stem of 3 mm on
the axis and a flat valve head of 16 mm radius below the port exit, which
opens into the pipe. The port, its wall, the seat plane and the outlet
are fixed; the valve head moves with the valve; the nodes of the pipe
wall slide along it; and the stem is a sliding patch *of the valve*: its
nodes slide along the stem, but its wall velocity is the valve's.

```
kofl motion build valve.json valve                        # one mesh, 4 layers in the gap
kofl motion check valve
kofl motion build valve-layers.json valve-layers          # gap layers kept near 1 mm
kofl motion check valve-layers
kofl motion build valve-lift-table.json valve-lift-table  # a lift table over 720 degrees
kofl motion check valve-lift-table
```

The default law is a table of twelve points of a raised cosine from 1 to
8 mm lift, interpolated with `cubic_periodic`. `valve-layers.json` keeps
the layers of the gap near 1 mm: 7 meshes, 3,456 to 4,416 cells, 7
hand-overs. Only the cells of the gap get rows in a hand-over file; the
3,136 cells of the port, beside and below the valve are identity cells,
which a solver copies. `valve-lift-table.json` gives its own lift table
over a 720° cycle (0.5 mm for the first 330°, then up to 9 mm and back)
with `monotone_cubic`, which keeps the flat part flat.

Check (`valve-layers`): every hand-over closes to 9.3e-15 or better, the
smallest cell volume against the stored mesh is 0.50, largest
non-orthogonality 13.8°, largest aspect ratio 18.6 (the small cells
below the stem), smallest clearance between valve head and seat 1.0 mm
(the smallest lift). `valve-lift-table`: smallest volume ratio 0.26
against the limit of 0.2, clearance 0.5 mm.

<a id="motion-cylinder-alternate"></a>
### 136. A hand-over between two different meshes

<img src="figures/gallery/motion-polyhedral-event.png" alt="Top: two cuts through the axis of the cylinder at 109 degrees, the mesh before the event with 12 cell layers and the mesh after it with 18 layers and other radial lines. Both carry the same smooth field, a yellow bump right of the axis on a dark blue ground, in coarser and finer cells. A third panel shows both meshes inside a dashed frame near the piston: wide blue lines of the old mesh and thin orange lines of the new one, which cross each other and coincide on two layers. Bottom: a bar chart of the old cells a new cell takes from, 1 to 12 with the most at 4; the closure measures rows, columns and moments of all ten hand-overs between 1e-15 and 2e-14, far below the dashed limit at 1e-10; and the values after the hand-over against the field itself, a narrow band on the diagonal." width="100%">

The cylinder of entry 134, but every second mesh of the cycle has another
cross-section: `"alternate": {"radial_cells": 4, "core_fraction": 0.45}`
beside 5 radial cells and a core of 0.6. Layers and cross-section change
together at every event, so no cell of the old mesh is a cell of the new
one, and no overlap is a plain slab between two layers. The hand-over is
found by cutting every new cell against the old cells it meets
(`"kind": "polyhedral"` in `events[]`; [motion-bundle.md, section 6](motion-bundle.md#6-events-and-transfer-files)).

```
kofl motion build cylinder-alternate.json cylinder-alternate
kofl motion check cylinder-alternate
```

10 meshes (312, 396, 780, 1,056, 1,872, 2,376 cells and back) and 10
hand-overs with 1,904 to 11,424 overlaps; the build takes 4.4 s on four
threads, against 0.3 s for the layer overlaps of entry 134. Check: rows
and columns of every hand-over close to 2.2e-15 or better, the moments to
1.9e-14, against the limit of 1e-10.

The picture shows the event at 109°: 1,872 old and 2,376 new cells,
11,424 overlaps, 4.8 old cells per new cell on average and at most 12. The
script puts a smooth field on the old mesh and takes it to the new one
with the formula of the format page, from the hand-over file alone: the
integral of the field is the same to the last digit, and the new values
lie within 1.2 % of the range of the field at the new centroids. That is
the script's arithmetic, not a flow.

`alternate` is a method test: it makes meshes that share nothing but
their walls, for the solver's general hand-over. `"transfer":
"polyhedral"` alone keeps the meshes of entry 134 and finds their layer
overlaps again by cutting (volumes to 6e-15 of a cell, 7.5 s).

<a id="motion-elbow-handover"></a>
### 136b. A hand-over between two meshes of an elbow

<img src="figures/gallery/motion-transfer-elbow.png" alt="Top: two cuts through the middle of an L-shaped duct, meshed with 5,319 and with 8,959 polyhedral cells, thin layers along the walls. Both carry the same smooth field, a yellow bump in the corner of the duct on a dark blue ground. A third panel shows both meshes inside a dashed frame at the inner corner: wide blue lines of the old cells and thin orange lines of the new cells cross each other without a common line except at the walls. Bottom: a bar chart of the old cells a new cell takes from, 1 to 19 with the most at 6; the closure measures there and back, rows and columns near 3e-15 and moments near 4e-13, below the dashed limit at 1e-10; and the values after the hand-over against the field itself, a narrow band on the diagonal." width="100%">

`kofl motion transfer` writes the hand-over between any two mesh files of
the same domain, without a bundle. Here: the elbow fixture, meshed twice
with polyhedra and wall layers. From the repository root (`kofl` does not
create the folder above an output, so `out/` is made first):

```
mkdir -p out
kofl mesh test-fixtures/elbow/elbow.stl out/elbow-coarse --level coarse --units m
kofl mesh test-fixtures/elbow/elbow.stl out/elbow-medium --level medium --units m
kofl --check motion transfer out/elbow-coarse/foehncraft.vtkhdf out/elbow-medium/foehncraft.vtkhdf out/elbow-handover
kofl motion transfer out/elbow-coarse/foehncraft.vtkhdf out/elbow-medium/foehncraft.vtkhdf out/elbow-handover --back
```

The `--check` line prints the estimate (8,959 rows) and writes nothing.
`out/elbow-handover/` holds `transfer.h5` (old to new), `transfer_back.h5`
(new to old, the same overlaps bit for bit) and the report
`transfer.json`. 54,884 overlaps, 6.1 old cells per new cell on average
and at most 19; no cell is the same in both meshes. Closure: rows
3.7e-15, columns 2.9e-15, moments 2.8e-13 (back 5.2e-13), and the two
meshes have the same volume to 5.5e-15. Some cells of these meshes are
not convex; they are handled exactly (765 and 1,480 of the tetrahedra the
cells are made of count negative). 5.7 s on four threads.

The field of the picture: integral kept to 1e-16, values within 3.3 % of
the range of the field at the new centroids (the cells are coarse against
the bump).

Two meshes that do not bound the same domain are refused, and nothing is
written. The same elbow as swept hexahedra (`--mesher auto`, 19,200
cells) has no node on the two corner edges of the bend, so its cells cut
the corners: a volume of 4.99981 against 5.

```
kofl mesh test-fixtures/elbow/elbow.stl out/elbow-hex --mesher auto --units m
kofl motion transfer out/elbow-coarse/foehncraft.vtkhdf out/elbow-hex/foehncraft.vtkhdf out/elbow-refused
```

The second command ends with status 1 and `MOT004`: "the operator between
the two meshes does not close: … domain volume 3.84e-5 (limit 1e-10)".

What these bundles are for: FoehnCraft's reader of motion bundles and its
hand-over between meshes are tested on them. They are method tests, not
engine geometry, and no flow has been computed on them yet.

<a id="motion-engine-chamber-valve"></a>
### 140. A valve that moves in a mesh of kofl mesh

A motion bundle from a mesh file of any geometry: the engine chamber of
[test-fixtures/engine-chamber](../test-fixtures/engine-chamber/README.md)
(bore 86 mm, an offset valve with a 45 degree seat), meshed by `kofl mesh`
and given to `motion.build` with `"case": "mesh"`. From the folder
`examples/gallery/motion/engine-chamber-valve/`:

```
kofl mesh ../../../../test-fixtures/engine-chamber/chamber.stl chamber --settings ../../../../test-fixtures/engine-chamber/settings.json
kofl motion build valve-chamber.json valve-chamber
kofl motion check valve-chamber
```

`valve-chamber.json` names the mesh file, the angle where the valve stands
as the file has it (`rest` 0, lift 8 mm), and the valve by its patches:
`valve_head` moves with it, `valve_stem` slides along it in its guide, the
`liner` is a wall the valve slides along; every other patch is fixed. The
law is harmonic with `amplitude` 1.5 mm, so the valve closes by 1.5 mm at
180 degrees and comes back.

Every node gets a weight by radial basis functions (the default, 5.3 s for
248,251 points): 1 on the valve, 0 on the fixed walls, blending in
between. The mesh has faces of 86.4 degrees at rest, on top of the wall
layers, so the limit of 75 degrees is raised to the stored mesh: its worst
value plus 2 degrees (88.4), capped at 89.9. Moved, the worst face reaches
87.3 degrees at 180 degrees, a face of 82.1 degrees at rest near the edge
of the seat. The report names that face and its
position; `motion check` replays the bundle with every check passed.

One mesh lets the valve close by about 1.75 mm before a face passes the
limit (it opens 8 mm, [research/motion-node-weights.md](../research/motion-node-weights.md)):
a whole valve lift needs several meshes, each stored at its own angle, and
the hand-over between them. Two meshes of this chamber from `kofl mesh`
(lift 8 and 7.6 mm, stored at 0 and 180 degrees) hand over at both events
to 1e-14 in rows and columns (about 297,000 overlaps each), and the bundle replays; that is a step
of `python3 tools/checks/motion_weights.py`. Choosing those angles is the
epoch planner of the next entry.

<a id="motion-engine-planner"></a>
### 144. KoflCraft chooses the meshes of a valve cycle

The same chamber with the flat valve
([test-fixtures/engine-chamber/flat.stl](../test-fixtures/engine-chamber/README.md)),
but no mesh is given: `motion.build` with `"case": "stl"` gets the STL,
the settings of `kofl mesh` and the valve, and plans the cycle itself.
From the folder `examples/gallery/motion/engine-planner/`, with
`flat.stl`, `flat.patches.json` and `settings.json` of the fixture beside
it:

```
kofl motion build valve-plan.json valve-plan
kofl motion check valve-plan
```

The planner moves the STL to an angle (the valve head rigid, the stem
stretched along its axis), meshes it with `kofl mesh`, moves the mesh by
its weights in steps of 2 degrees until a limit breaks, and makes the next
mesh there. Each mesh is stored ahead of the start of its epoch, by what
the last mesh lived backwards, so it serves both ways: 7 epochs from 12
meshes built (5 did not reach back far enough and were built again
nearer), 7 hand-overs, every one closed to 6e-14. Every epoch ended on
the non-orthogonality of a face on top of the wall layers at the valve
rim, raised to the stored mesh (its worst face plus 2 degrees).

Every mesh the planner made, kept or not, is in `valve-plan-plan/` with
its moved STL and `plan.json` (angle, cells, seconds, the epoch it serves
and the limit that ended it, or why it was not kept). The build took 15.7
minutes on four threads in the cloud; the hand-overs (about 75 s each)
take most of it. Stored at the start of every epoch instead
(`"placement": "start"`, the classic sequence), the same cycle needs 9
epochs from 10 meshes in 15.5 minutes: [research/motion-epoch-planner.md](../research/motion-epoch-planner.md).

<a id="motion-valve-closing"></a>
### 307. A valve that closes

<img src="figures/gallery/motion-valve-closing.png" alt="Top: three cuts beside the axis near the valve seat at 0, 345 and 450 degrees. At 0 degrees the valve is closed at a lift of 0.5 mm: the cells of the port and of the gap inside the port edge are blue, the cells of the rest of the gap and of the pipe are green, and a short orange line at the port edge marks the seal between them. At 345 degrees (lift 1 mm) and 450 degrees (lift 9 mm) the valve is open and all cells are blue: one connected part. Bottom: the lift over 720 degrees, flat at 0.5 mm in the two shaded parts marked closed, 0 to 330 and 570 to 720 degrees, with a rise to 9 mm between them and grey lines where the mesh changes." width="100%">

The valve of entry 134b with the lift table over 720°, and one key more:
`"closed": {"from": 570.0, "to": 330.0}`, over the end of the cycle. In
that part the valve rests at its smallest lift, 0.5 mm, and the mesh is
cut along the edge of the port.

```
kofl motion build valve-closing.json valve-closing
kofl motion check valve-closing
```

A gap of 0.5 mm would leak. Here the 32 faces between the two sides of the
gap are cut into the walls `seat_port` and `seat_pipe`, and no face joins
the port to the pipe any more. The picture takes nothing from the index
for this: its colours are the connected parts of the mesh, found from the
faces the cells share. The gap keeps its cells, so the events at 330° and
570° hand over all 3,456 cells as they are, and no gas moves when the
valve closes or opens.

Check: 9 meshes, 9 hand-overs that close to 8.3e-15 or better; smallest
cell volume against the stored mesh 0.26, largest non-orthogonality 13.8°,
clearance 0.5 mm. The rules for the seals and regions of such a bundle are
in [motion-bundle.md, section 6a](motion-bundle.md#6a-seals-and-regions-valves-that-close-04).

---

<a id="all-porous"></a>
## Porous structures

[Only these examples, and how to run them →](gallery/porous.md) · [to the top](#example-gallery)

<a id="porous-porous-cells"></a>
### 237. A gyroid and a catalyst honeycomb

<img src="figures/gallery/porous_cells.jpg" alt="Left, a block of gyroid, a smoothly curved sheet that splits the space in two. Right, a honeycomb with four by four square channels." width="800" height="250">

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
[237](recipes/porous.md#porous-cell).

<a id="porous-porous-graded"></a>
### 271. A wall that changes across the part

<img src="figures/gallery/porous_graded.jpg" alt="A long block of gyroid whose walls are thick at one end and thin at the other, seen at an angle and from the front." width="800" height="250">

The wall goes from 2 times to 0.7 times its thickness over 30 mm. Cell
size and type can change the same way.

```
mkdir -p out/porous-graded && cd out/porous-graded
kofl porous new tpms core.toml
kofl porous grade core.toml graded.toml --wall x=0..30:2..0.7
kofl porous cell graded.toml graded.stl --cells 6,2,2
```

Recipe [271](recipes/porous.md#porous-grading). To join a structure
into a housing with fillets: [243](recipes/porous.md#porous-housing).
