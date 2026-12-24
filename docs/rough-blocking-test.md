# Testing the rough blocking

The rough blocking proposes the blocks of a part from its bare STL file
(`kofl mesh PART PLAN --mesher block --plan`), and a second command
confirms them and writes the block-structured mesh
(`kofl mesh PLAN/blocks.json MESH --confirm`). This page shows how to try
it on your own machine. You need Python 3 and cargo.

## 1. The test kit

One command builds `kofl` and blocks six public test parts the way an
engineer would:

```sh
cd KoflCraft
git pull
python3 tools/checks/rough_blocking.py
```

It prints one line per step, PASS or FAIL, and ends with
`ALL 34 STEPS PASSED`. The six parts:

| Part | What it shows |
|---|---|
| bent-pipe | a pipe with a bend: one sweep of O-grid blocks |
| stepped-chamber | a pipe, a wider chamber and a pipe: two regions, revolved and swept |
| bowl-sector | a 45° sector of a revolved bowl: blocked round its axis, cut faces as symmetry planes |
| vaned-passage | one passage of a wheel with a straight vane: a ring round the vane and H blocks, stacked from hub to shroud; the cut faces a periodic pair, written as one passage and as the wheel of eight |
| cambered-vane-passage | the same with a cambered, staggered vane (camber 40°) |
| radial-wheel-passage | one passage of a radial wheel: the hub and the shroud curve from along the axis to outward, the flow leaves through the rim; the same ring and H blocks, stacked from the curved hub to the curved shroud |

Each part's files are in `target/rough-blocking-check/<part>/`:

- `plan/blocks.svg`: the proposed block edges on the part;
- `mesh/foehncraft.vtkhdf`: the mesh, to open in ParaView;
- `wheel/foehncraft.vtkhdf`: for the three passages, the whole wheel.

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
| one passage of a wheel with one vane from hub to shroud, straight or cambered up to about 40°, plane cut faces; the hub and the shroud straight (an axial wheel) or curved from along the axis to outward (a radial wheel) | a vane cambered 50° or more; curved cut faces, which a wheel with swept-back vanes needs (most radial impellers) |
| | solid parts (structural meshes) |

The gate says `good` when the smallest scaled Jacobian of the trial grid
is 0.4 or more and nothing folds. It does not judge growth or skewness:
look at the mesh as well.

More: [mesh.md](mesh.md) (the settings), [block-mesher.md](block-mesher.md)
(the block mesher), [the design note](../research/automatic-rough-blocking.md)
(how it works and how each step was measured).
