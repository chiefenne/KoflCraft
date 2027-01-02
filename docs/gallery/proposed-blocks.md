# Proposed blocks

Part of the [Example gallery](../gallery.md): KoflCraft looks at a closed
surface, proposes the blocks for a hexahedral mesh, and draws them. You
look at the picture, then confirm. It is two commands:

```
kofl mesh part.stl plan --mesher block --plan     # draws plan/blocks.svg, no mesh yet
kofl mesh plan/blocks.json mesh --confirm         # the mesh
```

The lines before them in each entry only say which opening is the inlet
and which the outlet; MurmelCraft does the same with the mouse. Left in
each picture is the proposal, right the mesh in [MurmelCraft](https://github.com/chiefenne/MurmelCraft), coloured by block
(the wheels by patch). The parts are made-up test parts, written by
`cargo run --release -p mesh-engine --example rough_blocking_parts -- out/parts`
(run it once before the first entry). To change a proposal:
[Blocking by hand](blocking-by-hand.md).

Every entry runs from the repository root. `kofl` is `target/release/kofl`
(`cargo build --release -p mesh-cli`), outputs go to `out/` and must not
exist yet. The pictures are made again with
`MURMEL=/path/to/murmel python3 tools/gallery/feature_gallery.py target/release/kofl target/gallery`
([tools/gallery](../../tools/gallery/README.md)); times are from a 4-core
cloud machine.

| # | Example | What it shows | Cells |
|---|---|---|---|
| 176 | [A bent pipe](#bent-pipe) | O-grid along the pipe | 1,536 |
| 211 | [A pipe with a stepped chamber](#stepped-chamber) | two regions, joined | 3,384 |
| 227 | [A wheel with straight vanes](#vaned-passage) | one passage, then the whole wheel | 33,792 |
| 296 | [A wheel with swept-back vanes](#swept-vane-passage) | ring of blocks round a curved vane | 24,376 |

---

<a id="bent-pipe"></a>
## 176. A bent pipe

<img src="../figures/gallery/proposed_bent_pipe.jpg" alt="Left, the proposal: a blue bent pipe from four sides with its block edges. Right, the hexahedral mesh with its blocks pulled apart, a square core and four blocks around it." width="800" height="278">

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
be all squares. Recipe [176](../recipes/block.md#propose-blocks).

<a id="stepped-chamber"></a>
## 211. A pipe with a stepped chamber

<img src="../figures/gallery/proposed_stepped_chamber.jpg" alt="Left, the proposal: a pipe that steps out into two wider chambers in dark blue, and the bend after them in light blue as a region of its own. Right, the hexahedral mesh, each block in its own colour." width="800" height="278">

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
[211](../recipes/block.md#propose-revolved-stretch).

<a id="vaned-passage"></a>
## 227. A wheel with straight vanes

<img src="../figures/gallery/proposed_vaned_passage.jpg" alt="Left, the proposal for one passage between two vanes. Right, the mesh of the whole wheel cut across, with eight vanes in a ring." width="800" height="278">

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

<a id="swept-vane-passage"></a>
## 296. A wheel with swept-back vanes

<img src="../figures/gallery/proposed_swept_vane_passage.jpg" alt="Left, the proposal for one strongly curved passage that turns from axial to radial. Right, the mesh of the whole wheel." width="800" height="278">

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

KoflCraft also proposes blocks for a coil that closes on itself
([180](../recipes/block.md#propose-coil)), a sector
([187](../recipes/block.md#propose-sector)), a half model
([203](../recipes/block.md#propose-half-model)), a whole part of
revolution ([209](../recipes/block.md#propose-whole-part)) and a round
T-junction ([gallery 293](block.md#tee-proposed)).
