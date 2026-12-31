# Meshes that move

Part of the [Recipes](../recipes.md): short command sequences for the
motion bundle, the meshes of one cycle of a moving piston or valve for
FoehnCraft. The format is described in
[motion-bundle.md](../motion-bundle.md); pictures of complete cases are on
the gallery page [Meshes that move](../gallery/motion.md). `kofl` is
`target/release/kofl`, and outputs must not exist yet (IO003: delete or
rename the old one).

| # | Recipe |
|---|---|
| 134 | [Write and check a motion bundle](#motion-build) |
| 134b | [Keep the layers near one thickness](#motion-layers) |
| 134c | [Give your own motion law](#motion-law) |
| 134d | [Read what the check says](#motion-check) |
| 136 | [Hand over between two mesh files](#motion-transfer) |
| 136b | [Change the whole mesh at an event](#motion-polyhedral) |
| 140 | [Move a body in a mesh file of any geometry](#motion-mesh-file) |
| 144 | [Let KoflCraft choose the meshes of a cycle](#motion-plan) |
| 307 | [Close a valve](#motion-close) |

---

<a id="motion-build"></a>
## 134. Write and check a motion bundle

One JSON file is the whole input; every key but `case` has a default:

```json
{"case": "cylinder_piston", "bore": 0.086, "stroke": 0.086, "rod": 0.148,
 "compression_ratio": 10.0, "core_cells": 6, "radial_cells": 5, "axial_cells": 10}
```

```
kofl --check motion build cylinder.json cylinder   # cells of every mesh, nothing is built
kofl motion build cylinder.json cylinder
kofl motion check cylinder
```

`cylinder/` holds `motion.json` (the index: bodies, laws, epochs, events,
certificate), `epoch_000.vtkhdf` (the mesh, with the point array
`weight_piston`) and `mesh-evidence.json`. The mesh file is an ordinary
blocked VTKHDF file: MurmelCraft and ParaView open it as the mesh at
rest. FoehnCraft takes the directory as `[mesh_motion] bundle = "cylinder"`.

The other case is `"case": "valve_in_pipe"` (keys `stem_radius`,
`port_radius`, `valve_radius`, `pipe_radius`, `port_length`,
`head_thickness`, `pipe_length`, `lift_min`, `lift_max`, the cell counts
`port_cells`, `gap_cells`, `side_cells`, `below_cells`, `radial_cells`).
`core_cells` is a quarter of the cells around the axis in both cases.

<a id="motion-layers"></a>
## 134b. Keep the layers near one thickness

With one mesh the layers between head and piston stretch by the
compression ratio. `layers` renews the mesh instead (leave `axial_cells`
or `gap_cells` out then):

```json
{"case": "cylinder_piston", "layers": {"spacing": 0.004, "growth": 1.5, "min": 2}}
```

A layer may be `spacing / growth` to `spacing * growth` thick; when it
leaves that range an event ends the epoch and the next mesh has
`round(height / spacing)` layers, at least `min`. Each event writes a
`transfer_<k>.h5` with the overlap volume and centroid of every pair of
an old and a new cell, which is what a conservative second-order
hand-over needs. A smaller `growth` gives more events and less
stretching; `event_step` (1° by default) is how often the rule looks.

When a build fails with `MOT001` and a sentence like "the largest aspect
ratio … is above max_aspect_ratio", the mesh breaks a limit of the
certificate at the angle named: add `layers`, change the cell counts, or
relax `limits` (`min_volume_ratio`, `max_non_orthogonality_deg`,
`max_aspect_ratio`, `max_boundary_deviation`, `closure`).

<a id="motion-law"></a>
## 134c. Give your own motion law

`motion` replaces the default law of the body. A lift table over a 720°
cycle, flat while the valve rests:

```json
{"case": "valve_in_pipe", "period": 720.0,
 "layers": {"spacing": 0.001},
 "motion": {"kind": "table", "interpolation": "monotone_cubic",
            "theta": [0.0, 330.0, 360.0, 400.0, 450.0, 500.0, 540.0, 570.0],
            "s":     [0.0005, 0.0005, 0.002, 0.006, 0.009, 0.006, 0.002, 0.0005]}}
```

`s` is the displacement along the axis of the body in metres: the lift
for the valve (it must stay above 0, also for a valve that
[closes](#motion-close)), and 0 down to minus the stroke for the piston. Kinds:
`crank_slider` (`stroke`, `rod`, `pin_offset`, `crank_offset`, `tdc` =
the angle of top dead centre), `harmonic`
(`amplitude`, `phase`) and `table` with `linear`, `cubic_periodic`
(smooth, two continuous derivatives, can overshoot next to a flat part)
or `monotone_cubic` (never leaves the range of two neighbours). The
table repeats after `period`; do not repeat the first point.

<a id="motion-check"></a>
## 134d. Read what the check says

`kofl motion check DIR` reads only the files. It prints the report and
ends with exit code 0 when everything holds:

- `passed`: true, and `failures`: empty.
- `laws[]`: how far its own evaluation of each law is from the 13 values
  in the index (`largest_difference`, against `tolerance`).
- `epochs[].certificate`: the worst numbers of each mesh over its valid
  range, and `largest_difference` to the numbers in the index.
- `expected_volumes`: the domain volume computed again at the angles of
  the index; a solver's replay must reproduce the same numbers to 1e-12.
- `events[].closure`: `rows` (each new cell is filled), `columns` (each
  old cell is handed over completely), `moments` (the overlap centroids
  reproduce the old centroid) and `identity`, all near 1e-15.

A bundle that cannot be read ends with `MOT002` (a missing file, a file
that differs from its digest, an unknown version). A bundle that reads
but does not hold ends with `MOT003` and the first failure as a
sentence; `kofl call motion.check --input check.json` with
`{"bundle": "DIR"}` prints the full report in the result envelope.

<a id="motion-transfer"></a>
## 136. Hand over between two mesh files

Two meshes of the same domain, any cells: `kofl motion transfer` writes
the overlap volume and centroid of every pair of an old and a new cell,
which is what a conservative second-order hand-over of a solution needs.
The meshes are `foehncraft.vtkhdf` files of `kofl mesh` or epoch files of
a bundle.

```
kofl --check motion transfer OLD/foehncraft.vtkhdf NEW/foehncraft.vtkhdf handover
kofl motion transfer OLD/foehncraft.vtkhdf NEW/foehncraft.vtkhdf handover --back
```

The first line prints the rows to compute and writes nothing. The folder
above the output must exist (`mkdir -p` it; `kofl` answers `IO003` "there
is no such file or folder" otherwise). `handover/` holds `transfer.h5` (old to new), with `--back` also
`transfer_back.h5` (new to old), and the report `transfer.json`. What to
look at in the report:

- `closure`: `rows` (each new cell is filled), `columns` (each old cell
  is handed over completely), `moments` (the overlap centroids reproduce
  the old centroids) and `domain_volume` (the two meshes have the same
  volume). All are near 1e-15 to 1e-12; the limit is `limit`, 1e-10.
- `cells`: `identity` (cells that are the same in both meshes and are
  copied), `rows` (new cells with overlaps) and `pairs` (overlaps).

Reading the file takes a few lines (Python with h5py and numpy; cells are
numbered by `OriginalCellIds` of the mesh files):

```python
import h5py, numpy as np
with h5py.File("handover/transfer.h5") as f:
    rows, offsets = f["cells/rows"][:], f["cells/offsets"][:]
    old, volume = f["cells/columns"][:], f["cells/volumes"][:]
new = np.repeat(rows, np.diff(offsets))           # the new cell of every pair
q_new = np.bincount(new, volume * q_old[old]) / np.bincount(new, volume)   # first order, conservative
```

(`q_old` is one value per old cell. A cell with `cells/identity` ≥ 0 has
no pairs and copies the value of that old cell; the second-order formula
with gradients and `cells/centroids` is in
[motion-bundle.md, section 6](../motion-bundle.md#6-events-and-transfer-files).)

`MOT004` means the two meshes do not fill the same domain to the limit,
and nothing is written. The usual reason: the walls of the two meshes are
not the same faces, for example two different triangulations of a curved
wall, or a swept mesh without nodes on a sharp corner edge of the wall
against a mesh that has them. Mesh both from the same wall triangulation.
The limit is the input `closure` of the tool (below), but an operator
written above 1e-10 no longer conserves what a solver hands over.

As a tool call (`kofl call motion.transfer --input transfer-input.json`,
or over MCP); `closure` and `back` are optional:

```json
{"old": "OLD/foehncraft.vtkhdf", "new": "NEW/foehncraft.vtkhdf", "output": "handover",
 "back": true, "closure": 1e-10}
```

To check the whole feature on a machine, `python3
tools/checks/motion_overlap.py` builds `kofl`, runs its tests, the
benchmark and the gallery commands and prints one PASS or FAIL line per
step (logs under `target/motion-overlap-check/`).

Speed: about 1,400 to 5,000 new cells per second on four threads; both
meshes and the result are held in memory. Boundary faces have no
hand-over yet: after it, a solver takes boundary values from its boundary
conditions.

<a id="motion-polyhedral"></a>
## 136b. Change the whole mesh at an event

By default the events of a bundle change only cell layers, and their
overlaps are slabs (`"kind": "layers"`). Two keys of the configuration ask
for the general hand-over (`"kind": "polyhedral"`):

```json
{"case": "cylinder_piston", "core_cells": 6, "radial_cells": 5,
 "layers": {"spacing": 0.004, "growth": 1.5, "min": 2},
 "alternate": {"radial_cells": 4, "core_fraction": 0.45}}
```

`alternate` gives every second mesh of the cycle another cross-section
(other `radial_cells`, other `core_fraction`, or both) between the same
walls, so each event changes all cells. It needs `layers`.
`"transfer": "polyhedral"` without `alternate` keeps the meshes as they
are and only computes their overlaps the general way; use it to compare
the two kinds on the same bundle.

```
kofl motion build cylinder-alternate.json cylinder-alternate
kofl motion check cylinder-alternate
```

`events[]` of the result and of `motion.json` name the kind, the cells
(`identity`, `rows`, `pairs`) and the four closure measures; a polyhedral
event is slower to build (seconds instead of milliseconds) and closes to
about 1e-14 instead of 1e-15. These keys are for testing a solver's
hand-over on meshes that share nothing but their walls; a piston or valve
case that only needs fresh layers is better off without them.

<a id="motion-mesh-file"></a>
## 140. Move a body in a mesh file of any geometry

Mesh the domain with the body in one position, then tell `motion.build`
which patches move and how:

```
kofl mesh chamber.stl chamber --settings settings.json
kofl motion build valve-chamber.json valve-chamber
kofl motion check valve-chamber
```

```json
{"case": "mesh",
 "meshes": [{"mesh": "chamber/foehncraft.vtkhdf", "rest": 0}],
 "bodies": [{"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
             "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": 0.0015}}],
 "sliding_patches": ["liner"]}
```

- `rest` is the angle at which the body stands as the mesh file has it.
- `patches` move with the body; `sliding_patches` of a body slide along
  it (a stem in its guide); the top-level `sliding_patches` are walls the
  body slides along (a liner). Every other patch is fixed.
- `"weights": {"method": "idw"}` (or `harmonic`, `graded`, `biharmonic`)
  replaces the default `rbf`.
- If the build answers `MOT001` "epoch 0 … breaks a limit at theta = …",
  the body moves too far for one mesh: mesh the domain again with the body
  near that angle and list both meshes, each with its own `rest`.


---

<a id="motion-plan"></a>
## 144. Let KoflCraft choose the meshes of a cycle

Give the STL instead of meshes. KoflCraft moves it, meshes it with
`kofl mesh` where a mesh runs out, and writes the bundle:

```
kofl motion build valve-plan.json valve-plan
kofl motion check valve-plan
```

```json
{"case": "stl",
 "geometry": "flat.stl",
 "settings": "settings.json",
 "rest": 0,
 "bodies": [{"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
             "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": 0.006}}],
 "plan": {"step": 2}}
```

- The STL is in metres, as the laws of motion are.
- The STL shows every body where its law puts it at `rest`. Its patch map
  lies beside it (`flat.patches.json`), or give it as `patches`.
- `settings` are the `kofl mesh` settings used for every mesh.
- `plan.step` is the step of the march in degrees; smaller steps find the
  end of an epoch more exactly and take longer.
- `"placement": "start"` stores each mesh at the start of its epoch (the
  classic sequence) instead of ahead of it.
- Every mesh made is kept in `valve-plan-plan/` with its moved STL; look at
  `plan.json` there to see why each epoch ended. Remove that folder before
  you build the same bundle again, or give `--work OTHER`.
- If the build answers `MOT001` "kofl mesh could not mesh the STL there",
  mesh the STL named in the message on its own with other settings (a
  smaller `size.max`), then give those settings.
- To build the same epochs again without searching, copy
  `generator.config` from `valve-plan/motion.json`: it holds the plan as
  `plan.epochs`.

<a id="motion-close"></a>
## 307. Close a valve

A valve that only comes near its seat leaks. `closed` shuts it from one
angle to another, here over the end of a 720° cycle:

```json
{"case": "valve_in_pipe", "period": 720.0,
 "closed": {"from": 570.0, "to": 330.0},
 "layers": {"spacing": 0.001},
 "motion": {"kind": "table", "interpolation": "monotone_cubic",
            "theta": [0.0, 330.0, 360.0, 400.0, 450.0, 500.0, 540.0, 570.0],
            "s":     [0.0005, 0.0005, 0.002, 0.006, 0.009, 0.006, 0.002, 0.0005]}}
```

```
kofl motion build valve-closing.json valve-closing
kofl motion check valve-closing
```

While it is closed the valve rests at its smallest lift and the mesh is
cut along the edge of the port: the two sides of the cut are the walls
`seat_port` and `seat_pipe`, and no face joins the port to the pipe. The
law must rest between the two angles, which takes a flat part and
`monotone_cubic` (or `linear`); a law that still moves there is refused
(`MOT001`). Without `motion` the default law does this by itself: `{"case":
"valve_in_pipe", "closed": {"from": 330, "to": 30}}` is a whole
configuration.

`motion.json` names the seal (`seals`), the two sides (`regions`), the
epochs in which it is closed (`epochs[].closed_seals`) and the events that
close and open it (`events[].seals_closed`, `seals_opened`); the rules are
in [motion-bundle.md, section 6a](../motion-bundle.md#6a-seals-and-regions-valves-that-close-04).
In FoehnCraft the two seal patches need a wall condition in the case file,
like every other wall. FoehnCraft reads such a bundle from the version that
has its engine stage EN2 on.
