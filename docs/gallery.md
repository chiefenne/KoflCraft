# Example gallery

What KoflCraft can do, one picture per feature. Click a picture for the
example and the exact commands that make it.

<table>
  <tr>
    <td align="center"><a href="gallery/polyhedral.md#furnace"><img src="figures/gallery/overview/layers.jpg" alt="A furnace tube wrapped in prism layers, polyhedra round it" width="280" height="175"><br>Polyhedra with wall layers</a></td>
    <td align="center"><a href="gallery/polyhedral.md#box-sizes"><img src="figures/gallery/overview/sizes.jpg" alt="A box cut open: small cells along a diagonal line, large ones elsewhere" width="280" height="175"><br>Finer cells where you say</a></td>
    <td align="center"><a href="gallery/polyhedral.md#hex-cut"><img src="figures/gallery/overview/hex-cut.jpg" alt="Cubes of two sizes round a tube with thin wall layers" width="280" height="175"><br>Cubes in large boxes</a></td>
  </tr>
  <tr>
    <td align="center"><a href="gallery/assemblies.md#heat-exchanger"><img src="figures/gallery/overview/assembly.jpg" alt="A heat exchanger cut along its axis, water, air and metal parts in their own colours" width="280" height="175"><br>STEP assemblies: fluids and solids</a></td>
    <td align="center"><a href="gallery/assemblies.md#flow-space"><img src="figures/gallery/overview/flow-space.jpg" alt="The flow space of a valve body cut open: a channel with a stepped branch" width="280" height="175"><br>The flow inside a metal part</a></td>
    <td align="center"><a href="gallery/polyhedral.md#heal"><img src="figures/gallery/overview/heal.jpg" alt="A bent pipe with a hole in its wall and scattered red triangles that face the wrong way" width="280" height="175"><br>Repair a broken STL</a></td>
  </tr>
  <tr>
    <td align="center"><a href="gallery/2d.md#channel-yplus"><img src="figures/gallery/overview/2d.jpg" alt="Five vanes in triangles, each wrapped in 22 thin layers" width="280" height="175"><br>2D parts with layers for a y+</a></td>
    <td align="center"><a href="gallery/2d.md#channel-layouts"><img src="figures/gallery/overview/2d-quads.jpg" alt="A bent channel divided into 75 blocks of quads" width="280" height="175"><br>2D parts in quad blocks</a></td>
    <td align="center"><a href="gallery/blocking-by-hand.md#tee-by-hand"><img src="figures/gallery/overview/by-hand.jpg" alt="The window of MurmelCraft with a see-through tee and blocks drawn on it" width="280" height="175"><br>Blocking by hand in MurmelCraft</a></td>
  </tr>
  <tr>
    <td align="center"><a href="gallery/proposed-blocks.md#swept-vane-passage"><img src="figures/gallery/overview/proposed.jpg" alt="A wheel with swept-back vanes meshed with hexahedra" width="280" height="175"><br>Blocks proposed for you</a></td>
    <td align="center"><a href="gallery/block.md#naca-cgrid"><img src="figures/gallery/overview/template.jpg" alt="A C-grid round an airfoil, each block in its own colour" width="280" height="175"><br>Blocks from a template</a></td>
    <td align="center"><a href="gallery/polyhedral.md#pipe-shells"><img src="figures/gallery/overview/shells.jpg" alt="Inlet, half-moon baffle, small plate and outlet of a pipe" width="280" height="175"><br>Baffles and thin plates</a></td>
  </tr>
  <tr>
    <td align="center"><a href="gallery/motion.md#valve-in-pipe"><img src="figures/gallery/overview/moving.jpg" alt="A valve in a pipe at two positions, the cells below it following" width="280" height="175"><br>Meshes that move</a></td>
    <td align="center"><a href="gallery/porous.md#porous-cells"><img src="figures/gallery/overview/porous.jpg" alt="A block of gyroid" width="280" height="175"><br>Lattices and honeycombs</a></td>
    <td align="center"><a href="gallery/block.md#finned-pipe"><img src="figures/gallery/overview/heat.jpg" alt="The air temperature round a finned pipe" width="280" height="175"><br>Solved in FoehnCraft</a></td>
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

## The pages

Each page says from which folder its commands run; `kofl` is built by
`cargo build --release -p mesh-cli` (`target/release/kofl`). The pictures
are the meshes opened in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft) and written by its
headless `export.image`, or drawn by `kofl` itself; the scripts that make
them are in [tools/gallery](../tools/gallery/README.md).

The gallery is split by topic; each page has its own table of contents.
An example's number is the pull request that added the feature it shows
("gallery 71" always means the same entry); its recipe carries the same
number.

| Page | What it covers | Examples |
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

## All examples by number

| # | Example | Page |
|---|---|---|
| M1 | [Four Voronoi cells in a box](gallery/polyhedral.md#box) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| M2 | [A box STL with local sizes](gallery/polyhedral.md#box-sizes) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| M3 | [The elbow, polyhedral and auto](gallery/polyhedral.md#elbow) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 26 | [The Manifold duct](gallery/polyhedral.md#manifold) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 30 | [From a bare STL](gallery/polyhedral.md#bare-stl) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 37 | [A channel with two-sided wall clustering](gallery/block.md#channel) | [Block-structured meshes](gallery/block.md) |
| 37b | [A pipe as an O-grid](gallery/block.md#pipe-ogrid) | [Block-structured meshes](gallery/block.md) |
| 44 | [A 90° elbow](gallery/block.md#elbow) | [Block-structured meshes](gallery/block.md) |
| 44b | [A C-grid around a NACA 2412](gallery/block.md#naca-cgrid) | [Block-structured meshes](gallery/block.md) |
| 48 | [Splitting the core of a pipe](gallery/block.md#pipe-split) | [Block-structured meshes](gallery/block.md) |
| 57 | [A furnace with flush openings](gallery/polyhedral.md#furnace) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 57b | [The seven-tube furnace](gallery/polyhedral.md#furnace-7) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 60 | [Yielding layers and a hex core](gallery/polyhedral.md#furnace-variants) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 67 | [A three-element airfoil with an optimised layout](gallery/block.md#multi-element) | [Block-structured meshes](gallery/block.md) |
| 70 | [Baffle, plate and probe in a pipe](gallery/polyhedral.md#pipe-shells) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 71 | [A flat corner split into three blocks](gallery/block.md#triangle-split) | [Block-structured meshes](gallery/block.md) |
| 71b | [A triangle and a tetrahedron as hexahedra](gallery/block.md#tri-center) | [Block-structured meshes](gallery/block.md) |
| 134 | [A cylinder with a piston](gallery/motion.md#cylinder-piston) | [Meshes that move](gallery/motion.md) |
| 134b | [A valve in a pipe](gallery/motion.md#valve-in-pipe) | [Meshes that move](gallery/motion.md) |
| 136 | [A hand-over between two different meshes](gallery/motion.md#cylinder-alternate) | [Meshes that move](gallery/motion.md) |
| 136b | [A hand-over between two meshes of an elbow](gallery/motion.md#elbow-handover) | [Meshes that move](gallery/motion.md) |
| 140 | [A valve that moves in a mesh of kofl mesh](gallery/motion.md#engine-chamber-valve) | [Meshes that move](gallery/motion.md) |
| 143 | [A round T-junction: TFI against the variational grid](gallery/block.md#tee-variational) | [Block-structured meshes](gallery/block.md) |
| 144 | [KoflCraft chooses the meshes of a valve cycle](gallery/motion.md#engine-planner) | [Meshes that move](gallery/motion.md) |
| 154 | [A chamber under a barrel roof, on the faces of a STEP file](gallery/block.md#barrel-step) | [Block-structured meshes](gallery/block.md) |
| 176 | [A bent pipe](gallery/proposed-blocks.md#bent-pipe) | [Proposed blocks](gallery/proposed-blocks.md) |
| 211 | [A pipe with a stepped chamber](gallery/proposed-blocks.md#stepped-chamber) | [Proposed blocks](gallery/proposed-blocks.md) |
| 227 | [A wheel with straight vanes](gallery/proposed-blocks.md#vaned-passage) | [Proposed blocks](gallery/proposed-blocks.md) |
| 237 | [A gyroid and a catalyst honeycomb](gallery/porous.md#porous-cells) | [Porous structures](gallery/porous.md) |
| 242 | [A finned pipe: water, metal and air in one mesh, solved by FoehnCraft](gallery/block.md#finned-pipe) | [Block-structured meshes](gallery/block.md) |
| 245 | [A tee blocked with the mouse](gallery/blocking-by-hand.md#tee-by-hand) | [Blocking by hand](gallery/blocking-by-hand.md) |
| 252 | [A finned tube across a duct](gallery/assemblies.md#finned-tube) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 252b | [A ball valve](gallery/assemblies.md#ball-valve) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 253 | [The flow space of a valve body](gallery/assemblies.md#flow-space) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 254 | [A shell and tube heat exchanger with its materials](gallery/assemblies.md#heat-exchanger) | [STEP assemblies and flow spaces](gallery/assemblies.md) |
| 257 | [A STEP part on its exact faces](gallery/polyhedral.md#step-elbow) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 271 | [A wall that changes across the part](gallery/porous.md#porous-graded) | [Porous structures](gallery/porous.md) |
| 290 | [The T-junction of the quick start, coarse and finer](gallery/polyhedral.md#quickstart-t-junction) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 293 | [A round T-junction blocked from its STL](gallery/block.md#tee-proposed) | [Block-structured meshes](gallery/block.md) |
| 296 | [A wheel with swept-back vanes](gallery/proposed-blocks.md#swept-vane-passage) | [Proposed blocks](gallery/proposed-blocks.md) |
| 302 | [A broken STL repaired](gallery/polyhedral.md#heal) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 307 | [A valve that closes](gallery/motion.md#valve-closing) | [Meshes that move](gallery/motion.md) |
| 319 | [A flue gas channel with five vanes](gallery/2d.md#channel-2d) | [2D parts](gallery/2d.md) |
| 319c | [Wall layers for a y+, and a finer wake](gallery/2d.md#channel-yplus) | [2D parts](gallery/2d.md) |
| 341 | [Quads only: pick between two block layouts](gallery/2d.md#channel-layouts) | [2D parts](gallery/2d.md) |
| 342 | [Rounded ends: free quads, or an O-grid](gallery/2d.md#slots) | [2D parts](gallery/2d.md) |
| 344 | [2D blocks from the command line](gallery/blocking-by-hand.md#blocks-by-command) | [Blocking by hand](gallery/blocking-by-hand.md) |
| 348 | [2D blocks with the mouse](gallery/blocking-by-hand.md#flat-view) | [Blocking by hand](gallery/blocking-by-hand.md) |
| 352 | [Wall layers in the corners of a square tee](gallery/polyhedral.md#layer-corners) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 362 | [Own layers at each inlet and outlet](gallery/polyhedral.md#opening-layers) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 376 | [Cubes cut at the wall layers (experimental)](gallery/polyhedral.md#hex-cut) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
