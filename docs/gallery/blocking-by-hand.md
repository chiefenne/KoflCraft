# Blocking by hand

Part of the [Example gallery](../gallery.md): you draw or change the
blocks, KoflCraft fills them with cells. The blocks live in one file that
[MurmelCraft](https://github.com/chiefenne/MurmelCraft) and `kofl` both read and write, so you can switch between the mouse
and the command line at any time.

| You want to | In MurmelCraft | With `kofl` |
|---|---|---|
| start blocks on a 3D surface | Prepare ▸ New blocking… | a template, or `--mesher block --plan` ([proposed blocks](proposed-blocks.md)) |
| start blocks in a 2D part | – | `--cells quads --plan` ([2D parts](2d.md#channel-layouts)) |
| change them | drag, click, right-click | `kofl section set-blocks` (2D), [`block.*` tools](block.md#pipe-split) (3D) |
| mesh them | – | `kofl mesh blocks.json out` |

Every entry runs from the repository root. `kofl` is `target/release/kofl`
(`cargo build --release -p mesh-cli`), outputs go to `out/` and must not
exist yet. The pictures are made again with
`MURMEL=/path/to/murmel python3 tools/gallery/feature_gallery.py target/release/kofl target/gallery`
([tools/gallery](../../tools/gallery/README.md)); times are from a 4-core
cloud machine.

| # | Example | What it shows | Cells |
|---|---|---|---|
| 245 | [A tee blocked with the mouse](#tee-by-hand) | MurmelCraft's Blocking editor, 3D | 1,080 |
| 348 | [2D blocks with the mouse](#flat-view) | MurmelCraft's flat view | 8,140 |
| 344 | [2D blocks from the command line](#blocks-by-command) | `kofl section set-blocks` | 8,164 |

---

<a id="tee-by-hand"></a>
## 245. A tee blocked with the mouse

<img src="../figures/gallery/hand_tee_editor.jpg" alt="Three screenshots of MurmelCraft with a see-through square tee. First, a yellow outline shows the section of the duct under the pointer. Second, blocks fill the main duct and the branch is being extruded, in pink. Third, all blocks are in place and the panel reads Passed: 2816 cells." width="800" height="189">

In MurmelCraft: **Section (X)** and drag along the duct for the first
block, **Extrude (E)** to grow it through the junction and up the branch,
**Split (S)** where you want a finer part, then **Save**. The panel checks
the blocks as you go. The [step by step guide](https://github.com/chiefenne/MurmelCraft/blob/main/docs/blocking-tutorial.md)
has every click.

<img src="../figures/gallery/hand_tee_mesh.jpg" alt="The mesh of the tee, each block in its own colour; on the right the blocks are pulled apart." width="800" height="250">

Then mesh the saved blocks. The file here is the finished tee that comes
with MurmelCraft's guide (5 blocks, 6 cells along most edges):

```
kofl mesh examples/gallery/by-hand/tee/topo.json out/tee-by-hand --paraview
```

Check: 1,080 hexahedra in a second, worst scaled Jacobian 1.00. The tee
you build in the guide has more cells per block and gives 2,816.

<a id="flat-view"></a>
## 348. 2D blocks with the mouse

<img src="../figures/gallery/hand_flat_view.jpg" alt="Two screenshots of MurmelCraft with the blocks of the flue gas channel seen flat, every block and corner numbered. Left, block 43 is picked and pink. Right, a right-click menu on block 6 offers to split the block or the whole row, or to delete it, and a yellow line shows where the cut would run." width="800" height="250">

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

<a id="blocks-by-command"></a>
## 344. 2D blocks from the command line

<img src="../figures/gallery/hand_blocks_2d.jpg" alt="Close up of the blocks round the five vanes, with block and corner numbers. Left, as proposed. Right, after the changes: corner 28 below the first vane has moved, and the block there is gone, its place filled with orange free quads." width="800" height="250">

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
[344](../recipes/2d.md#set-block-cells), [345](../recipes/2d.md#move-block-corner)
and [346](../recipes/2d.md#split-delete-block).

---

More ways to get blocks: take over an ICEM CFD blocking
([recipe 232](../recipes/block.md#icem-import)), or start from a
template ([block-structured meshes](block.md)).
