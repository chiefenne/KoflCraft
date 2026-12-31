# Recipes

Short command sequences for everyday tasks. Pictures of complete examples
are in the [Example gallery](gallery.md); the tools and their inputs are
listed in [tools.md](tools.md).

Not sure which mesher or tool to use, or whether two of them combine? Start
with the [meshing tools guide](meshing-guide.md): a table per tool family,
a "which mesher for my geometry" table and the combination matrices.

The recipes are split by topic; each page has its own table of contents.
A recipe's number is the pull request that added its feature, the same as
its gallery entry.

| Page | What it covers | Recipes |
|---|---|---|
| [Block-structured meshes](recipes/block.md) | mesh a template, smooth with wall sliding, edit a topology, split flat corners, look at the blocks coloured and exploded in MurmelCraft, let KoflCraft propose the blocks of a pipe and confirm them, take over an ICEM CFD blocking | 37, 44b, 48, 71, 76, 176, 232, 293 |
| [Polyhedral and layered meshes](recipes/polyhedral.md) | mesh a bare STL, name walls, choose how layers end, propose patches and a FoehnCraft skeleton, refine locally, add baffles and plates, give a rotor its own cell zone, mesh a fluid and a solid in one mesh, see how the bodies of a STEP assembly touch and mesh them as regions, mesh a heat exchanger with its materials, mesh a STEP part on its exact faces, set the layers at each inlet and outlet | 30, 57, 60, 62, 64, 70, 146, 247, 249, 252, 254, 290, 352, 362, STEP |
| [2D parts](recipes/2d.md) | mesh a thin part in 2D (triangles with quad layers), look at the proposed names and change them, mark bodies as moving, layers for a y+, zones and a wake, the real thickness with walls, a flat drawing without thickness, quads only, how the quads were made (blocks or free quads), the places where a block mesh has free quads, the blocks looked at before a mesh is made, the pick between two layouts of the blocks, single blocks changed by hand (cells, corners, split, delete) | 319, 319b, 319c, 319d, 320, 321, 323, 324, 325, 341, 342, 344, 345, 346 |
| [Porous structures](recipes/porous.md) | make a TPMS or honeycomb unit cell and read its numbers; join a structure into a housing; let walls and cells change across the part | 237, 243, 271 |
| [Meshes that move](recipes/motion.md) | write and check a motion bundle, keep the cell layers near one thickness, give a motion law, read the check report, hand over between two mesh files, change the whole mesh at an event, move a body in a mesh file of any geometry, let KoflCraft choose the meshes of a cycle | 134, 134b, 134c, 134d, 136, 136b, 140, 144 |

## All recipes by number

| # | Recipe | Page |
|---|---|---|
| 30 | [Mesh a closed STL with two pipe ends](recipes/polyhedral.md#bare-stl) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 37 | [Mesh a template](recipes/block.md#block-template) | [Block-structured meshes](recipes/block.md) |
| 44b | [Smooth the grid and let the wall nodes slide](recipes/block.md#block-smooth) | [Block-structured meshes](recipes/block.md) |
| 48 | [Edit a topology: split, recount, move](recipes/block.md#block-edit) | [Block-structured meshes](recipes/block.md) |
| 57 | [Name walls and keep flush openings](recipes/polyhedral.md#named-walls) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 60 | [Choose how layers meet a flat wall](recipes/polyhedral.md#layer-ends) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 62 | [Propose patches and write a FoehnCraft skeleton](recipes/polyhedral.md#propose) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 64 | [Refine where you say](recipes/polyhedral.md#grading) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 70 | [Add a baffle or a plate](recipes/polyhedral.md#shells) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 71 | [Split a flat corner into three blocks](recipes/block.md#triangle-split) | [Block-structured meshes](recipes/block.md) |
| 76 | [Look at the blocks: colour by block and explode in MurmelCraft](recipes/block.md#explode-blocks) | [Block-structured meshes](recipes/block.md) |
| 134 | [Write and check a motion bundle](recipes/motion.md#motion-build) | [Meshes that move](recipes/motion.md) |
| 134b | [Keep the layers near one thickness](recipes/motion.md#motion-layers) | [Meshes that move](recipes/motion.md) |
| 134c | [Give your own motion law](recipes/motion.md#motion-law) | [Meshes that move](recipes/motion.md) |
| 134d | [Read what the check says](recipes/motion.md#motion-check) | [Meshes that move](recipes/motion.md) |
| 136 | [Hand over between two mesh files](recipes/motion.md#motion-transfer) | [Meshes that move](recipes/motion.md) |
| 136b | [Change the whole mesh at an event](recipes/motion.md#motion-polyhedral) | [Meshes that move](recipes/motion.md) |
| 140 | [Move a body in a mesh file of any geometry](recipes/motion.md#motion-mesh-file) | [Meshes that move](recipes/motion.md) |
| 144 | [Let KoflCraft choose the meshes of a cycle](recipes/motion.md#motion-plan) | [Meshes that move](recipes/motion.md) |
| 307 | [Close a valve](recipes/motion.md#motion-close) | [Meshes that move](recipes/motion.md) |
| 146 | [Give a rotor its own cell zone](recipes/polyhedral.md#zones) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 176 | [Let KoflCraft propose the blocks of a pipe, look, confirm](recipes/block.md#propose-blocks) | [Block-structured meshes](recipes/block.md) |
| 180 | [Block a coil or a ring that has no opening](recipes/block.md#propose-coil) | [Block-structured meshes](recipes/block.md) |
| 187 | [Block a sector of a part of revolution](recipes/block.md#propose-sector) | [Block-structured meshes](recipes/block.md) |
| 190 | [Block a sector whose section has a fillet, with a wall spacing](recipes/block.md#propose-rounded-sector) | [Block-structured meshes](recipes/block.md) |
| 199 | [Block a re-entrant bowl: a rounding beside a sharp rim, a rounded lip, a wide torus](recipes/block.md#propose-reentrant-bowl) | [Block-structured meshes](recipes/block.md) |
| 203 | [Block a half model: a part of revolution cut by one plane through its axis](recipes/block.md#propose-half-model) | [Block-structured meshes](recipes/block.md) |
| 204 | [Block a sector of a ring: a part of revolution that does not reach its axis](recipes/block.md#propose-ring-sector) | [Block-structured meshes](recipes/block.md) |
| 206 | [Name the axis of a half model whose walls do not say it](recipes/block.md#propose-half-model-axis) | [Block-structured meshes](recipes/block.md) |
| 209 | [Block a whole part of revolution: no opening, no cut face](recipes/block.md#propose-whole-part) | [Block-structured meshes](recipes/block.md) |
| 211 | [Block a pipe with a chamber on its axis: the revolved stretch is cut off](recipes/block.md#propose-revolved-stretch) | [Block-structured meshes](recipes/block.md) |
| 212 | [See that the cuts of a revolved stretch are joined, or keep one as an interface](recipes/block.md#propose-joined-cuts) | [Block-structured meshes](recipes/block.md) |
| 213 | [See how the cells of a revolved stretch were graded along its axis](recipes/block.md#propose-graded-stretch) | [Block-structured meshes](recipes/block.md) |
| 214 | [See how the cells of a revolved stretch were graded across its axis](recipes/block.md#propose-graded-across) | [Block-structured meshes](recipes/block.md) |
| 232 | [Take over an ICEM CFD blocking](recipes/block.md#icem-import) | [Block-structured meshes](recipes/block.md) |
| 234 | [Connect ready-made meshes of a machine's parts (a whole turbine)](recipes/block.md#mesh-connect) | [Block-structured meshes](recipes/block.md) |
| 237 | [Make a TPMS or honeycomb unit cell and read its numbers](recipes/porous.md#porous-cell) | [Porous structures](recipes/porous.md) |
| 242 | [Mesh a finned pipe with water, metal and air, and solve it](recipes/block.md#finned-pipe-cht) | [Block-structured meshes](recipes/block.md) |
| 243 | [Join a structure into a housing](recipes/porous.md#porous-housing) | [Porous structures](recipes/porous.md) |
| 247 | [Mesh a fluid and a solid in one mesh](recipes/polyhedral.md#domains) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 249 | [See how the bodies of a STEP assembly touch](recipes/polyhedral.md#bodies) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 252 | [Mesh a STEP assembly of solids and fluids](recipes/polyhedral.md#assembly) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 253 | [Mesh the flow inside a housing drawn as metal](recipes/polyhedral.md#flow-space) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 254 | [Mesh a shell and tube heat exchanger with its materials](recipes/polyhedral.md#heat-exchanger) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 256 | [Mesh the air side and the water side of an assembly](recipes/polyhedral.md#flow-assembly) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 259 | [Set kinds and materials of an assembly with the table of regions](recipes/polyhedral.md#region-table) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 271 | [Let walls and cells change across the part](recipes/porous.md#porous-grading) | [Porous structures](recipes/porous.md) |
| 290 | [Keep the wall layers when you refine the inside](recipes/polyhedral.md#same-layers) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 352 | [Check that the wall layers kept their height](recipes/polyhedral.md#layer-heights) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 362 | [Set the layers at each inlet and outlet](recipes/polyhedral.md#opening-layers) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 293 | [Block a round T-junction from its STL](recipes/block.md#tee-proposed) | [Block-structured meshes](recipes/block.md) |
| 302 | [Repair a broken STL and mesh it](recipes/polyhedral.md#heal) | [Polyhedral and layered meshes](recipes/polyhedral.md) |
| 319 | [Mesh a thin part in 2D](recipes/2d.md#mesh-2d) | [2D parts](recipes/2d.md) |
| 319b | [Look at the names, change them, mark the vanes as moving](recipes/2d.md#section-names) | [2D parts](recipes/2d.md) |
| 319c | [Wall layers for a y+ and a finer wake](recipes/2d.md#y-plus-wake) | [2D parts](recipes/2d.md) |
| 319d | [Mesh the real thickness with walls at the sides](recipes/2d.md#full-thickness) | [2D parts](recipes/2d.md) |
| 320 | [Mesh a flat drawing without thickness](recipes/2d.md#flat-face) | [2D parts](recipes/2d.md) |
| 321 | [Mesh with quads only](recipes/2d.md#quads-only) | [2D parts](recipes/2d.md) |
| 323 | [Read how the quads were made, and compare with free quads](recipes/2d.md#quads-in-blocks) | [2D parts](recipes/2d.md) |
| 324 | [Find the places where a block mesh has free quads](recipes/2d.md#free-quads-in-places) | [2D parts](recipes/2d.md) |
| 325 | [Look at the blocks before a mesh is made](recipes/2d.md#block-proposal) | [2D parts](recipes/2d.md) |
| 341 | [Pick between two layouts of the blocks](recipes/2d.md#block-layouts) | [2D parts](recipes/2d.md) |
| 342 | [Lay blocks in a section without a corner](recipes/2d.md#blocks-in-round-sections) | [2D parts](recipes/2d.md) |
| 344 | [Set the cells of single blocks by hand](recipes/2d.md#set-block-cells) | [2D parts](recipes/2d.md) |
| 345 | [Move a corner of a block by hand](recipes/2d.md#move-block-corner) | [2D parts](recipes/2d.md) |
| 346 | [Split a block, or delete one](recipes/2d.md#split-delete-block) | [2D parts](recipes/2d.md) |
