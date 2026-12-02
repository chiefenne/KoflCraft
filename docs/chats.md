# Example chats

KoflCraft is built to be driven by an AI assistant: every operation is a
tool of the MCP server (`kofl mcp`), with JSON in and out and its evidence
in every answer ([tools](tools.md), [MCP set-up](m1-usage.md#mcp)). This page
shows five recorded chats, each from one sentence of an engineer to a mesh
that FoehnCraft can read.

Each chat lists the calls the assistant made and what came back, its slips
included. The assistant (Claude) drove `kofl mcp` (version 0.3.2, with the
one meshing command `mesh.build`, which is `kofl mesh`) through
[`tools/agent/mcp_host.py`](../tools/agent/mcp_host.py), a minimal MCP host
that records every call. The chats were recorded again on 2026-11-30, when
`kofl mesh` replaced the separate build tools; the first recordings
(release 0.3.0) are in the history of this page. The engineer's lines were
written for the recording; the calls, numbers and refusals are as the
server gave them. The server's own journal of each chat is in
[`examples/agent/`](../examples/agent/README.md), with the commands to
replay it. The pictures are the meshes of the chats in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft), made by
[`tools/agent/render_chats.py`](../tools/agent/render_chats.py).

[Pipe with a baffle](#pipe-baffle) ·
[NACA 2412 for y+ about 1](#naca-yplus) ·
[Manifold with hexahedra in the pipes](#manifold-sweep) ·
[Seven-tube furnace, over the limits](#furnace-7) ·
[Heat exchanger shell side, hexahedra where possible](#heat-exchanger) ·
[Record your own](#record-your-own)

<a id="pipe-baffle"></a>
## 1. A pipe with a baffle, ready for FoehnCraft

> *"Here is pipe.stl, a round pipe 40 long with radius 5, flow along z.
> Put a baffle across the lower half at z = 24, mesh it with prism layers
> for FoehnCraft and give me the case file."*

The STL is bare: one shell of 384 triangles, no names
([make_pipe.py](../examples/gallery/polyhedral/pipe-shells/make_pipe.py)).

<img src="figures/chats/chat_pipe_baffle.jpg" alt="Left: the pipe from outside with its walls hidden: the inlet disc, the outlet disc and the half-disc baffle between them, coloured by patch. Right: a flat cut along the pipe axis coloured by cell type: thin layers along the wall, polyhedra in the core, finer cells along the baffle from the wall to the axis." width="800" height="250">

| # | Calls | What came back |
|---|---|---|
| 1 | `patch.propose` | three faces: a cylinder of radius 5.000 and length 40 (`walls`) and two flat discs at z = 0 and z = 40 (`opening_1`, `opening_2`, opening score 0.9996), each 78.48 in area; next step: give the openings a role |
| 2–5 | `patch.rename` ×2, `patch.set_role` ×2 | `opening_1` (z = 0) is the `inlet`, `opening_2` the `outlet` → `patches.json` |
| 6 | `shell.add` | the baffle, a square from x = −9 to 0 across the pipe at z = 24 (it may reach past the wall), sides `baffle` and `baffle_back`, into a new mesh settings file → `settings.json` |
| 7 | `mesh.estimate` of `mesh.build` | 9 s: 17,703 cells (exact before the cells split at reentrant edges), about 73 MB of memory and 36 MB of files |
| 8 | `mesh.build` with `patches.json`, `settings.json`, `vtu` | **19,097 cells** in 23 s at the default level `coarse` (cells 0.26 to 2.4 from the port radius 4.998, 3 layers, first 0.032, growth 1.4), 0 inverted faces, closure 1.2·10⁻¹⁴, volume 0.16 % below the STL; each side of the baffle 295 faces and 39.15 in area (half the disc is 39.27). The wall at chord tolerance 0.02 missed the STL volume by 0.234 % (limit 0.2 %), so it was remeshed at 0.0141 (`size_basis.wall_tolerance`), and `mesh/settings.json` keeps that tolerance |
| 9 | `bc.skeleton` with `mesh` `mesh/foehncraft.vtu` | `case.toml`: `inlet` velocity-inlet (TODO `normal_velocity`), `outlet` static-pressure-outlet (TODO `pressure`), `walls` wall, TODO density and viscosity |

The assistant's answer: *the mesh is in `mesh/foehncraft.vtu`, 19,097
cells with three layers on the pipe wall and polyhedra in the core; the
baffle is a zero-thickness wall with the patches `baffle` and
`baffle_back`. In `case.toml` fill in the inlet velocity, the outlet
pressure and the fluid. Note: `bc.skeleton` does not know the baffle yet,
so I added `[boundary.baffle]` and `[boundary.baffle_back]` as walls by
hand. The mesh is at the level `coarse`, a first look; `"size": {"level":
"medium"}` or `"fine"` in `settings.json` refines it, and the estimate was
7 % low (17,703 for 19,097 cells).*

<a id="naca-yplus"></a>
## 2. A NACA 2412 C-grid for y+ about 1

> *"I need a structured mesh around a NACA 2412 for a 2D run at Re = 3
> million, chord 1 m, with y+ about 1 at the wall."*

The assistant first worked out the wall spacing from a flat-plate
estimate: c_f = 0.0576 Re^−0.2 = 0.0029, u_τ/U = √(c_f/2) = 0.038, so
y = y+ · c / (Re · u_τ/U) ≈ 9·10⁻⁶ m; it chose 1·10⁻⁵ m.

<img src="figures/chats/chat_naca_cgrid.jpg" alt="Left: the C-grid around the NACA 2412 from far away, each block in its own colour. Right: a close-up of the airfoil (the TFI grid) with the grid lines crowded towards its surface." width="800" height="250">

| # | Calls | What came back |
|---|---|---|
| 1 | `block.template` `airfoil_cgrid`, NACA 2412, far field and wake 20 chords, 120 cells along the surface, 60 off it, 40 in the wake, `wall_spacing` 1·10⁻⁵ | six blocks, 19,200 cells, the topology checked (`naca.json`) |
| 2 | `mesh.build` of `naca.json` with `paraview` | 203 s: the default grid (elliptic with wall sliding) did not converge in 10,000 iterations, so the build fell back to **TFI on its own** and said why (`mesher.why`, and a limitation): **19,200 hexahedra**, every corner Jacobian positive, 0 inverted faces, volume 0.019 % from the analytic one, min scaled Jacobian 0.48, wall angle 14.6° mean and 60.2° at most, patches `airfoil_wall`, `inlet`, `outlet` and the two `symmetry` sides; `naca-mesh/settings.json` says `"block": {"kind": "tfi"}` |

The assistant's answer: *the grid in `naca-mesh/` (`foehncraft.vtkhdf`
for FoehnCraft, `volume.vtu` for ParaView) is valid and has the 10 µm
first cell (y+ about 1), but it is the TFI grid: its cells meet the wall
at up to 60° near the block corners. The elliptic smoother, which would
make them orthogonal, did not converge on this grid with a far field 20
chords out; the gallery's C-grid (far field 5 chords, 1 mm) does
([gallery 44b](gallery/block.md#naca-cgrid)). Use the TFI grid for a first
run, or let me try a closer far field, or more iterations
(`"mesher": {"block": {"kind": "elliptic", "wall_sliding": true,
"max_iterations": 30000}}` in a settings file).*

<a id="manifold-sweep"></a>
## 3. The Manifold with hexahedra in the pipes

> *"Mesh the Manifold with hexahedra wherever the pipes allow it and
> polyhedra in the rest, all in one mesh."*

The Manifold's STL and patch map (`inlet`, `outlet`, `walls`) are in
[test-fixtures/manifold](../test-fixtures/manifold/README.md); `kofl mesh`
finds the patch map `patches.json` beside the STL.

<img src="figures/chats/chat_manifold_sweep.jpg" alt="Left: a flat cut through the Manifold coloured by cell type: hexahedra in the two pipes, polyhedra in the box between them. Right: a close-up where both pipes meet the box: hexahedra up to the cut, a short polyhedral piece behind it, then the box." width="800" height="250">

| # | Calls | What came back |
|---|---|---|
| 1 | `mesh.build` with `mesher` `auto` and `plan` | 25 s, the plan only (`plan/plan.svg`, `plan/plan.json`): region 0, the chamber, a `box` (65.7 % of the volume) gets polyhedra; regions 1 and 2, the two pipes, are sweeps (16.9 % and 16.6 %, 6,480 and 9,840 hexahedra, O-grids); region 3, a remainder of 0.9 %, polyhedra. `plan/settings.json` holds the plan (`mesher.regions`). Nothing meshed yet |
| 2 | `mesh.estimate` of `mesh.build` with `plan/settings.json` | 14 s: 58,060 cells, the polyhedral mesh of the whole domain; the estimate says that a swept mesh differs (its basis names the Manifold at coarse: 37,094 swept and polyhedral) |
| 3 | `mesh.build` with `plan/settings.json`, `vtu` | 33 s: **37,094 cells**, 16,320 hexahedra in the two pipes (min scaled Jacobian 0.70) and 20,774 polyhedra in the rest, joined conformally at the cuts; 0 inverted faces, closure 2.7·10⁻¹⁴, volume 0.65 % below the STL (the swept sections are polygons of 16 sides). Non-orthogonality: 17.7° between hexahedra, 46.0° at the cuts, 88.8° between polyhedra (2,886 faces above 70°) |

The assistant's answer: *one conformal mesh, `mesh/foehncraft.vtu`: the
pipes are swept O-grids with three wall layers, the box is polyhedral. The
worst cells are inside the box (88.8°, 2,886 faces above 70°), not at the
joins (46.0°); if your solver struggles there, the box is where to look.
The mesh is at the level `coarse`; `plan/plan.svg` shows which part got
which cells, and `mesher.regions` in the settings changes it.*

<a id="furnace-7"></a>
## 4. The seven-tube furnace: a limit, a policy and an approval

> *"Mesh FoehnCraft's seven-tube furnace (furnace-7.stl and its patch map)
> with five layers, first cell 2 mm, growth 1.2. The tubes pass through the
> two side walls."*

The STL (170,542 triangles, 8.5 MB) and its patch map come from the
fixture's Gmsh script, as in [application A2](applications.md#furnace-7).
This chat shows the server's guard rails: limits on what a tool may read,
and a question to the engineer before a build over the limits.

| # | Calls | What came back |
|---|---|---|
| 1 | `patch.list` | **refused** (`IO003`, file exceeds the size limit): the server reads at most 8 MiB per file (the fix text, "Outputs must be new", is wrong for this case). The assistant asked the engineer to raise the limit in a policy file outside the write root (below) and to restart the server with `--policy` |
| 2 | `patch.list` | six patches, every facet in one: `walls`, `front`, `tubes` (7 regions, 149,948 facets), `sides` (2 regions), `burner` (inlet), `outlet` |
| — | (file edit) | the assistant wrote `settings.json`: `"layers": {"count": 5, "first_height": 0.002, "growth": 1.2, "none_on": ["sides"]}`, so the tube layers run straight into the side walls |
| 3 | `mesh.estimate` | **refused** (`TOOL008`): the server takes at most 100,000 source facets; a read tool cannot ask, so the assistant went on to the build, which asks |
| 4 | `mesh.build` with `settings.json`, `vtu` | **the server asked**: *"This build is over the MCP limits. Start it anyway? mesh.build would build 221422 cells and write about 453 MB (limits: 500000 cells, 1073 MB); mcp accepts at most 100000 source facets, got 170542"*. The engineer said yes (the journal holds the refused try, `TOOL008`, and the approved run); 142 s: **221,422 cells**, 160,750 of them in the layers, 0 inverted faces, volume 0.008 % above the STL, the wall within 0.74 mm of the STL both ways; the wall was remeshed once with a tighter tolerance (0.000706 for 0.000999: it missed the STL by 0.257 %); the result carries the limitation *built over the MCP limits with approval* |

The policy file the engineer wrote (`kofl-mcp.toml`, next to the project
folder, not inside it):

```toml
# Limits for the furnace study: its STL is 8.5 MB, above the server's
# 8 MiB read limit. Builds over the other limits still ask first.
[limits]
max_file_bytes = 16777216
```

The assistant's answer: *221,422 cells with five layers on the walls, the
front, the tubes and the openings, none on the two side walls, at the
default level `coarse` (cells 0.013 to 0.12 m from the burner radius,
0.25 m). The hand-off `foehncraft.vtu` is 340 MB (the estimate said about
453 MB); no ParaView or Gmsh files unless you ask. The approval held for
this one build only.*

<a id="heat-exchanger"></a>
## 5. The heat exchanger's shell side: hexahedra where possible

> *"Mesh the shell side of the heat exchanger with hexahedra wherever
> possible and the rest with polyhedra. Make 4 mesh boundary layers, and
> make an image with a slice through one opening."*

The STL is the air side of the [heat exchanger](../test-fixtures/heat-exchanger/README.md)
(259,086 triangles, 13 MB binary, in mm): the empty space between the tube
sheets, around seven tubes and through three baffles, with a nozzle at each
end along x. KoflCraft does not read STEP yet, so
[shell_side.stl](../test-fixtures/heat-exchanger/shell_side.stl) was cut
from the STEP file with
[make_shell_side.py](../examples/gallery/applications/heat-exchanger/make_shell_side.py)
(as in [application A1](applications.md#heat-exchanger)). Like the furnace,
it is over the server's limits for reading (8 MiB) and for patch tools
(200,000 facets), so the engineer started the server with a policy that
raises both ([kofl-mcp.toml](../examples/agent/heat-exchanger-shell/kofl-mcp.toml)).
The picture was made in [MurmelCraft](https://github.com/chiefenne/MurmelCraft).

<img src="figures/chats/chat_heat_exchanger.jpg" alt="Left: a flat cut through the air side of the heat exchanger at the height of the two nozzles: hexahedra in both nozzles, polyhedra around the tubes and in the baffled core. Right: a slice across the air inlet nozzle: an O-grid of hexahedra with a square block in the middle and four thin layers along the round wall." width="1200" height="659">

| # | Calls | What came back |
|---|---|---|
| 1 | `patch.detect_ports` | the two nozzle ends, round, radius 14.98, area 704.84 each, at x = −100 and x = +100 (score 0.9986; the next candidate 0.24) → `ports.json` |
| 2–3 | `patch.rename` ×2 | `air_inlet` (x = −100) and `air_outlet` (x = +100) → `patches.json`; which is inlet and which outlet is a guess the engineer confirms |
| — | (file edit) | the assistant wrote `settings.json`: `"layers": {"count": 4, "first_height": 0.192, "growth": 1.4}`, `"mesher": {"default": "auto"}`, and the sizes of the [gallery entry](applications.md#heat-exchanger) |
| 4 | `mesh.build` with `plan` | **refused** (`TOOL010`): *"over the MCP limits … mcp accepts at most 100000 source facets, got 259086"*; the server asked, and without an answer the build is refused |
| 5 | `mesh.build` with `plan`, approved | 28 s, the plan only: two sweeps, one in each nozzle (960 and 1,152 hexahedra, 3.6 % and 4.0 % of the volume); the baffled core is an obstacle (90.2 %) and two small remainders, all polyhedral. `plan/settings.json` holds the plan |
| 6 | `mesh.build` with `plan/settings.json`, approved | 96 s: **227,796 cells**, 2,112 hexahedra in the nozzles (min scaled Jacobian 0.71) and 225,684 polyhedra in the rest, joined at the two cuts; 4 layers (0.192 mm first, growth 1.4); 0 inverted faces, closure 3.1·10⁻¹⁴, volume 0.06 % above the STL's. Non-orthogonality: 16.0° between hexahedra, 48.9° at the cuts (none above 70°), 88.3° between polyhedra (1,217 faces above 70°) |

The assistant's answer: *one conformal mesh in `mesh/` (`foehncraft.vtkhdf`
for FoehnCraft): swept O-grids in the two nozzles with four wall layers,
polyhedra in the rest. The slice across the air inlet is the right-hand
picture. The worst cells are in the polyhedral core (88.3°), not at the
joins (48.9°). The sweeps name the openings `inlet` and `outlet` in this
mesh; rename them in `patches.json` if your case file needs `air_inlet` and
`air_outlet`. The mesh is at the level `coarse`, a first look.*

**Found while recording, since fixed.** The same chat with a coarser STL
(`make_shell_side.py ... 2.0`, 147,650 facets) and four layers first fell
back to polyhedra everywhere (`mesher.why`: a hexahedron at the outlet
nozzle's cut was not closed). The wall offset had squeezed the layers at
one node of the cut's rim, so that node sat 0.059 mm off its swept node.
A cut's rim now keeps its full layer stack and its wall neighbours give way;
that STL joins with 1,840 hexahedra, 0 inverted faces and 43.8° at the
cuts.

<a id="record-your-own"></a>
## Record your own

Start the server once through the host, then send calls from a shell (the
assistant does the same through its own MCP connection):

```
cd ~/cfd/pipe
python3 tools/agent/mcp_host.py serve /tmp/kofl.sock transcript.jsonl -- \
    kofl mcp --read-root ~/cfd/pipe --write-root ~/cfd/pipe --journal journal.jsonl
python3 tools/agent/mcp_host.py call /tmp/kofl.sock patch.propose '{"surface": "pipe.stl", "output": "proposed.json"}'
python3 tools/agent/mcp_host.py call /tmp/kofl.sock mesh.build '{"geometry": "pipe.stl", "output": "mesh"}' --approve yes
python3 tools/agent/mcp_host.py stop /tmp/kofl.sock
```

`--approve yes` or `no` answers the server's question for a build over the
limits; without it the host cancels the question and the build is refused
(`TOOL010`). Relative paths resolve from the first write root. To register
`kofl mcp` with an assistant directly, see [MCP](m1-usage.md#mcp); to run a
recorded journal again, `kofl call journal.replay` (outputs must not exist
yet, see [examples/agent](../examples/agent/README.md)).
