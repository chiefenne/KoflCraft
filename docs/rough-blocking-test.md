# Testing the rough blocking

The rough blocking proposes the blocks of a part from its bare STL file
(`kofl mesh PART PLAN --mesher block --plan`), and a second command
confirms them and writes the block-structured mesh
(`kofl mesh PLAN/blocks.json MESH --confirm`). This page shows how to try
it on your own machine. You need Python 3 and cargo.

## 1. The test kit

One command builds `kofl` and blocks eight public test parts the way an
engineer would:

```sh
cd KoflCraft
git pull
python3 tools/checks/rough_blocking.py
```

It prints one line per step, PASS or FAIL, and ends with
`ALL 56 STEPS PASSED`, after about five minutes on four cores. The eight
parts:

| Part | What it shows |
|---|---|
| bent-pipe | a pipe with a bend: one sweep of O-grid blocks |
| stepped-chamber | a pipe, a wider chamber and a pipe: two regions, revolved and swept |
| bowl-sector | a 45° sector of a revolved bowl: blocked round its axis, cut faces as symmetry planes |
| vaned-passage | one passage of a wheel with a straight vane: a ring round the vane and H blocks, stacked from hub to shroud; the cut faces a periodic pair, written as one passage and as the wheel of eight |
| cambered-vane-passage | the same with a cambered, staggered vane (camber 40°) |
| radial-wheel-passage | one passage of a radial wheel: the hub and the shroud curve from along the axis to outward, the flow leaves through the rim; the same ring and H blocks, stacked from the curved hub to the curved shroud |
| swept-vane-passage | the radial wheel with its vane swept back by 45°: the vane wraps further round the axis than one passage is wide, so the passage is cut along two curved faces that follow the vane; they are found as a periodic pair and the blocks lie between them; its sharp tail gets the layout of a swept tail, 21 blocks whose cells stand square on the cut faces (scaled Jacobian 0.47) |
| swept-nose-passage | a second radial wheel, the passage 1 high all the way, whose vane leaves the radius by 65° at its round nose and by 50° at its sharp tail; the cut faces follow the vane and are planes at the inlet. The nose gets the layout of a swept nose, 40 blocks: its line stands square on both cut faces, and the cross line ahead of it lies where the cut faces lean less (scaled Jacobian 0.46; with the layout of a swept tail the grid is still folded beside the nose after a minute) |

Each part's files are in `target/rough-blocking-check/<part>/`:

- `plan/blocks.svg`: the proposed block edges on the part;
- `mesh/foehncraft.vtkhdf`: the mesh, to open in ParaView;
- `wheel/foehncraft.vtkhdf`: for the five passages, the whole wheel;
- `plan-layers/` and `mesh-layers/foehncraft.vtkhdf`: for the five
  passages, the blocks and the mesh a second time, with wall layers.

**Wall layers in the passages.** Each passage is proposed and written
twice: as it comes, and with a wall spacing, the height of the first
cell on the vane, the hub and the shroud (`layers.first_height`: 0.03 on
the two small passages, 0.04 on the radial one, 0.08 on the two swept
ones;
the cells grow from it by 1.25). The line of that step shows what the
trial grid got: the gate's verdict, the median and the tallest wall cell
beside the height asked, the cells from hub to shroud and across the
ring round the vane. Every passage has to come out good with wall
layers, the swept-back vane too (scaled Jacobian 0.51 with the layout of
a swept tail; it was flagged with 0.34 before) and the vane with the
swept nose (0.45). The median wall cell may
be up to 5 % taller than asked and the tallest up to 30 %: on the swept
part the smoother opens the one cell at the tip of the sharp tail on the
hub to 0.102 for the 0.08 asked (28 % over; every other wall cell stays
within 18 %). For your own passage:

```sh
echo '{"layers": {"first_height": 0.04}}' > layers.json
kofl mesh my.stl plan --mesher block --plan --settings layers.json
```

## 2. Your own STL file

Two runs. The first proposes the patches (the openings, the symmetry
planes, the cut faces of a passage) and lists those it cannot name:

```sh
python3 tools/checks/rough_blocking.py --part ~/parts/my.stl
```

```text
      patches: opening_1 unspecified, opening_2 unspecified, walls wall
      name the open ones with --role, e.g. --role opening_1=inlet --role opening_2=outlet
```

The second names them, proposes the blocks and writes the mesh:

```sh
python3 tools/checks/rough_blocking.py --part ~/parts/my.stl --role opening_1=inlet --role opening_2=outlet
```

Roles: `inlet`, `outlet`, `wall`, `symmetry`. An opening need not be a
plane: on one passage of a wheel the faces its vane does not stand on are
offered too, as the rim a radial wheel's flow leaves through. The results
are in `target/rough-blocking-check/my/`. When `--plan` fails, the lines
below it name each region that was not blocked and why;
`plan/proposal.json` has the rest. Send that file, or the log the FAIL
line names, back with what you see.

The STL file must be one closed surface. A part with openings is
best cut so that each opening is a flat face.

## What it blocks today, and what not

| Blocked | Not blocked yet (listed with the reason) |
|---|---|
| pipes and bends with round or rounded sections | junctions (tee, fork, header) |
| revolved parts and stretches round an axis, whole, half or a sector | bodies in the flow other than one vane in a wheel passage |
| one passage of a wheel with one vane from hub to shroud, straight or cambered up to about 40°; the hub and the shroud straight (an axial wheel) or curved from along the axis to outward (a radial wheel); the cut faces planes through the axis or, for a vane swept back by up to about 55°, curved faces that follow the vane (a sharp tail swept back by 15° or more gets its own layout; with such a tail behind it, a nose swept back by 40° to 70° gets one too); with at least as many cells from hub to shroud as from cut face to cut face, and with wall layers on the vane, the hub and the shroud when a first height is asked | a vane cambered 50° or more; a strongly swept vane with a round or cut-off tail as a good grid (it keeps the leaning cells and is flagged from about 50°); a strongly swept nose ahead of a round or cut-off tail; a vane that runs into the hub or the shroud through a fillet; the kit's first swept part swept back by 60° or more (its cut faces are not found); a passage whose inlet reaches the axis |
| | solid parts (structural meshes) |

The gate says `good` when the smallest scaled Jacobian of the trial grid
is 0.4 or more and nothing folds. It does not judge growth or skewness:
look at the mesh as well.

More: [mesh.md](mesh.md) (the settings), [block-mesher.md](block-mesher.md)
(the block mesher), [the design note](../research/automatic-rough-blocking.md)
(how it works and how each step was measured).
