# Example gallery

What KoflCraft meshes, one picture per example, with the commands that
make it again. Command sequences for everyday tasks are in
[Recipes](recipes.md); real engineering geometries are in the
[Application gallery](applications.md).

All commands run from the folder of the example's inputs in
`examples/gallery/`, with `kofl` built by `cargo build --release -p mesh-cli`
(`target/release/kofl`). The pictures are the meshes opened in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft) and written by its
headless `export.image`; the scripts that make them are in
[tools/gallery](../tools/gallery/README.md).

The gallery is split by topic; each page has its own table of contents.
An example's number is the pull request that added the feature it shows
("gallery 71" always means the same entry); its recipe carries the same
number.

| Page | What it covers | Examples |
|---|---|---|
| [Block-structured meshes](gallery/block.md) | multi-block hexahedral meshes from templates (channel, pipe O-grid, elbow, airfoil C-grid, three-element airfoil, triangle and tetrahedron), the variational grid against TFI, block grids on the exact faces of a STEP file, the edit tools, the tri-center split of flat corners; blocks coloured and exploded | 37, 37b, 44, 44b, 48, 67, 71, 71b, 143, 154, 293 |
| [Polyhedral and layered meshes](gallery/polyhedral.md) | Voronoi and median-dual meshes: a box, a box STL with local sizes, an elbow polyhedral and with `--mesher auto`, the Manifold duct (by hand and from a bare STL), FoehnCraft's furnace with one and seven tubes, yielding layers, a hex core, and a pipe with a baffle, a plate and a probe made tool by tool | M1, M2, M3, 26, 30, 57, 57b, 60, 70, 290 |
| [Meshes that move](gallery/motion.md) | the motion bundle for FoehnCraft: the meshes of one cycle of a cylinder with a piston and of a valve in a pipe, node weights, renewed cell layers and their hand-over files; cuts through the axis coloured by the weight; the hand-over between two meshes that share no cell, with a field carried across | 134, 134b, 136, 136b |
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
| 307 | [A valve that closes](gallery/motion.md#valve-closing) | [Meshes that move](gallery/motion.md) |
| 154 | [A chamber under a barrel roof, on the faces of a STEP file](gallery/block.md#barrel-step) | [Block-structured meshes](gallery/block.md) |
| 242 | [A finned pipe: water, metal and air in one mesh, solved by FoehnCraft](gallery/block.md#finned-pipe) | [Block-structured meshes](gallery/block.md) |
| 290 | [The T-junction of the quick start, coarse and finer](gallery/polyhedral.md#quickstart-t-junction) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
| 293 | [A round T-junction blocked from its STL](gallery/block.md#tee-proposed) | [Block-structured meshes](gallery/block.md) |
| 352 | [Wall layers in the corners of a square tee](gallery/polyhedral.md#layer-corners) | [Polyhedral and layered meshes](gallery/polyhedral.md) |
