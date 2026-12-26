# The motion bundle: meshes that move through one cycle

For a flow with bodies that move on a prescribed, periodic path (the piston
and the valves of an engine), KoflCraft computes the whole cycle before the
run and hands it to [FoehnCraft](https://github.com/chiefenne/Foehncraft) as
a **motion bundle**: a directory of files (requirements section 16a,
MOT-01 to MOT-25; rule FC-10: files and tool calls only). The solver calls
no mesher during the run.

This page is the contract between the two programs. **KoflCraft owns the
format.** A change here gets a new `format_version` and is told to the
solver side.

- Format name: `koflcraft.motion-bundle`
- Format version: **0.4** (stage KE3, 2026-12-26): valves that close, as
  seals and regions (section 6a, [what changed](#changes-from-03)).
  KoflCraft still reads 0.3 and 0.2. Version 0.3 (stage KE2b) brought
  negative pair volumes ([what changed](#changes-from-02)). Version 0.2 (stage KE0) was the first that
  KoflCraft wrote, 0.1 the starting draft of 2026-12-04
  ([what changed](#changes-from-01)).
- Written by `motion.build`, checked by `motion.check`; `motion.transfer`
  writes a transfer file between any two mesh files of one domain
  ([tools.md](tools.md)); pictures in the
  [gallery](gallery/motion.md), short command sequences in the
  [recipes](recipes/motion.md).

## The method in short

The cycle is cut into **epochs**. Inside an epoch the mesh keeps its
topology and every node follows the bodies by fixed **weights**. When the
cells get too thin or too thick, an **event** ends the epoch: the next
epoch has another mesh, and a **transfer file** holds the overlap volumes
between the cells of the two meshes, so the solver can hand the solution
over without losing mass. Rows of cells that did not change are not stored.
An event may change only the cell layers of a zone, or the whole mesh
(stage KE1): the transfer file is the same in both cases.

## 1. Directory

```
<bundle>/
  motion.json            the index (this format)
  epoch_000.vtkhdf       one mesh per epoch
  epoch_001.vtkhdf
  transfer_000.h5        one hand-over per event
  mesh-evidence.json     hashes of every file, summary of every mesh
```

`mesh-evidence.json` is the evidence file of every KoflCraft hand-off
([foehncraft.md](foehncraft.md)): its `summary` and `patches` are those of
the first epoch, `files` holds the BLAKE3 digest of every file of the
directory, `meshes` the validation summary and the patch areas of every
epoch, and `motion` the name and version of this format. FoehnCraft does
not need it; it is the record of what the mesher checked.

Lengths are in metres. The cycle parameter `theta` is the crank angle in
degrees unless `parameter` says otherwise. Epoch and event numbers have at
least three digits.

## 2. The motion rule

A node with the rest position `x0` (its coordinates in the epoch file) is
at

```
x(theta) = x0 + sum over bodies b of  w_b * ( s_b(theta) - s_b(rest) ) * a_b
```

- `w_b` is the weight of the node for body b, from 0 to 1, stored per point
  in the epoch file (section 4).
- `s_b(theta)` is the scalar displacement of body b along its unit axis
  `a_b` from its motion law (section 5).
- `rest` is the value of theta at which the epoch mesh is stored
  (`epochs[].rest`). The stored mesh is a valid mesh on its own.
- Order of evaluation (the solver's, mirrored by the mesher): `d_b =
  s_b(theta) - s_b(rest)`; the vector `d_b * a_b` is formed first; then,
  for the bodies in the order of `bodies`, `x += w_b * (d_b * a_b)`: one
  multiplication and one addition per body and coordinate.

The rule holds for every theta in `valid_from` to `valid_to` of the epoch,
and every motion law is periodic, so theta may be reduced by whole periods.

**Walls.** A wall that is a surface of a body moves with that body: its
velocity for the no-slip condition is the velocity of the body,
`ds_b/dt * a_b`, whatever its nodes do. The nodes of a wall either move
with the body (weight 1), stay (weight 0) or slide inside the wall surface
(a liner, a valve stem). The normal velocity of every wall follows from
the swept volumes of its faces, which keeps the geometric conservation law
exact. Four lists in `motion.json` say which is which:

| A patch is listed in | Its nodes | Its wall velocity |
|---|---|---|
| `bodies[b].patches` | move with body b: `w_b` = 1 exactly, every other weight 0 | velocity of body b |
| `bodies[b].sliding_patches` | slide inside the surface, which the motion of body b maps onto itself (a valve stem); weights from 0 to 1 | velocity of body b |
| `sliding_patches` | slide inside a surface at rest (a liner); weights from 0 to 1 | zero |
| `fixed_patches` | do not move: every weight 0 exactly | zero (or the boundary condition of an inlet or outlet) |

| `seals[s].patches` (0.4, section 6a) | move with the gap they close; weights from 0 to 1 | zero |

Every patch of the mesh is in exactly one of the lists. A node may lie
on patches of different lists where they meet (the rim of a piston is on
the piston and on the liner); its weights satisfy each of them. A node on a
patch of `bodies[b].patches` and on a fixed patch is an error.

**The wall and its mesh are two things.** The table gives every wall two
velocities: that of the wall itself, which the flow sees, and that of its
mesh nodes, `w_b * ds_b/dt * a_b`. On `bodies[b].patches` the two are
equal. On the two sliding lists they differ:

- A **liner** (`sliding_patches`) is a wall at rest: the flow sees a wall
  velocity of zero. Its mesh lines slide along it with the piston. The
  faces stretch, shrink and move; the surface they lie on does not.
- A **valve stem** (`bodies[b].sliding_patches`) moves with the valve: the
  flow sees the velocity of the valve. Its nodes move by less (weights
  from 0 to 1), so they slide along the stem.

Whatever lives on a wall belongs to the wall, not to the faces that cover
it at the moment: the no-slip velocity, a wall temperature, a wall film. A
solver that stores such a quantity on the boundary faces of a sliding
patch carries it with the wall velocity and lets the faces move over it
(the relative velocity is the wall velocity less the node velocity, along
the wall), as it does for the gas in moving cells. A film on the liner
thus rests on a wall at rest and is moved by the film model alone (on the
liner: gravity), never by the sliding of the mesh. Where a sliding patch
meets a rigid patch of a body (the rim of the piston on the liner), wall
surface enters or leaves the flow domain; that edge is the line of nodes
with weight 1.

The bundle holds what this needs: the list a patch is in gives the wall
velocity, the weights give the node velocity, and `motion.check` holds
every sliding node on its surface (`max_boundary_deviation`, section 7).
What the format does not hold is the hand-over of face quantities at an event:
`/faces` in the transfer file is reserved (section 6) and must be written
before a wall film can pass an event.

## 3. motion.json

A cylinder with a piston, two epochs and their events (numbers shortened):

```json
{
  "format": "koflcraft.motion-bundle",
  "format_version": "0.4",
  "generator": {"program": "koflcraft", "version": "0.4.0", "tool": "motion.build",
                "case": "cylinder_piston", "config": {"…": "the input, every default written out"}},
  "parameter": {"name": "crank_angle", "unit": "deg", "period": 360.0},
  "bodies": [
    {"name": "piston",
     "patches": ["piston"],
     "sliding_patches": [],
     "axis": [-1.0, 0.0, 0.0],
     "motion": {"kind": "crank_slider", "stroke": 0.086, "rod": 0.148,
                "pin_offset": 0.0, "tdc": 0.0},
     "check": {"theta": [0.0, 27.7, 55.4], "s": [0.0, -0.0064, -0.0239]}}
  ],
  "sliding_patches": ["liner"],
  "fixed_patches": ["head"],
  "epochs": [
    {"index": 0, "mesh": "epoch_000.vtkhdf", "rest": 0.0,
     "start": 0.0, "end": 31.0, "valid_from": -2.0, "valid_to": 31.0,
     "cells": 1280, "points": 1605,
     "weights": {"piston": "weight_piston"}},
    {"index": 1, "mesh": "epoch_001.vtkhdf", "rest": 31.0,
     "start": 31.0, "end": 360.0, "valid_from": 29.0, "valid_to": 360.0,
     "cells": 1600, "points": 1926,
     "weights": {"piston": "weight_piston"}}
  ],
  "events": [
    {"index": 0, "theta": 31.0, "from": 0, "to": 1, "kind": "layers",
     "transfer": "transfer_000.h5",
     "cells": {"identity": 0, "rows": 1600, "pairs": 2880},
     "closure": {"rows": 2.2e-16, "columns": 3.3e-16, "moments": 1.1e-16,
                 "identity": 0.0},
     "seals_opened": [], "seals_closed": [], "regions_joined": [], "regions_split": []},
    {"index": 1, "theta": 360.0, "from": 1, "to": 0, "kind": "layers",
     "transfer": "transfer_001.h5", "…": "…"}
  ],
  "certificate": {
    "limits": {"min_volume_ratio": 0.2, "max_non_orthogonality_deg": 75.0,
               "max_aspect_ratio": 200.0, "max_boundary_deviation": 1e-12,
               "closure": 1e-10},
    "definitions": "docs/motion-bundle.md, section 7",
    "epochs": [
      {"index": 0, "theta": [-2.0, 0.0, 5.0, 31.0],
       "domain_volume": [5.56e-5, 5.55e-5, 5.68e-5, 1.02e-4],
       "min_volume_ratio": [1.0, 1.0, 1.02, 1.84],
       "max_non_orthogonality_deg": [18.4, 18.4, 18.4, 18.4],
       "max_aspect_ratio": [4.1, 4.1, 4.0, 3.2],
       "min_clearance": [0.0096, 0.0096, 0.0098, 0.0176],
       "max_boundary_deviation": [0.0, 0.0, 0.0, 0.0]}
    ]
  },
  "expected": {
    "domain_volume": {"theta": [0.0, 5.0], "epoch": [0, 0], "value": [5.55e-5, 5.68e-5]}
  },
  "files": [{"path": "epoch_000.vtkhdf", "blake3": "…"},
            {"path": "epoch_001.vtkhdf", "blake3": "…"},
            {"path": "transfer_000.h5", "blake3": "…"},
            {"path": "transfer_001.h5", "blake3": "…"}],
  "limitations": ["…"]
}
```

| Field | Meaning |
|---|---|
| `generator` | the program, its version, the tool, the case, and under `config` the input with every default written out: `motion.build` with this `config` writes the same bundle again |
| `parameter` | name and unit of theta, and the `period` after which every law and the epoch list repeat |
| `bodies[].name` | a name that is a FoehnCraft boundary name (letters, digits, `_`, `-`) |
| `bodies[].patches`, `bodies[].sliding_patches` | the wall patches that are surfaces of the body: the ones whose nodes move with it, and the ones whose nodes slide (section 2) |
| `bodies[].axis` | the unit vector `a_b` |
| `bodies[].motion` | the motion law (section 5) |
| `bodies[].check` | values of `s_b` written by the mesher at 13 angles over the period. A reader evaluates its own law there and refuses the bundle when a value differs by more than 1e-12 of the largest \|s\|. Two programs need not agree bitwise in their sine and cosine, so this is a tolerance check |
| `epochs[].start`, `end` | the solver uses this mesh for `start` ≤ theta < `end`. The epochs follow each other without a gap; the first starts where the cycle starts and the last ends one period later |
| `epochs[].valid_from`, `valid_to` | the range the mesh is certified for. `valid_from` lies before `start` by the overlap, so the new mesh also exists at the old time levels of a multi-step time scheme. `valid_from` of the first epoch can be negative. `valid_from` ≤ `rest` ≤ `valid_to`, and the range reaches at most one period before `start` and at most one period after `end` |
| `epochs[].rest` | the angle at which the mesh is stored |
| `epochs[].weights` | for every body the name of its point array in the mesh file |
| `events[]` | one per change of mesh, in the order of the cycle (section 6). With more than one epoch the last event leads from the last epoch back to epoch 0 at the end of the period; its `theta` is the end of the last epoch. With one epoch the list is empty |
| `events[].closure` | how well the transfer closes, as `motion.build` measured it (section 6) |
| `events[].kind` | `layers` or `polyhedral`: how the writer found the overlaps (section 6). The transfer file has the same layout for both and a reader applies it the same way; `motion.check` refuses another value |
| `seals`, `regions`, `epochs[].closed_seals` | valves that close (0.4, section 6a); left out when no valve closes |
| `events[].seals_opened`, `seals_closed`, `regions_joined`, `regions_split` | what the event does to the seals and regions (0.4, section 6a); empty lists when it does nothing to them, and always empty before 0.4 |
| `certificate` | quality numbers per epoch and checked angle (section 7): exactly one entry per epoch, in the order of the epochs, its angles rising and inside `valid_from` to `valid_to` of its epoch. A reader refuses a bundle without it |
| `expected.domain_volume` | the volume of the whole mesh at some angles, from the moved nodes, with the epoch it was taken on; every angle lies inside `valid_from` to `valid_to` of that epoch. The solver's replay must match it to 1e-12 relative |
| `files` | BLAKE3 digest (lower-case hex) of every epoch and transfer file |
| `limitations` | what this bundle does not hold, in plain sentences |

A reader refuses a `format_version` with another number before the dot
while that number is not 0, any other 0.x version than the ones it knows,
and any field it must not ignore: `knots`, and seals or regions under a
version before 0.4.

## 4. Epoch files

`epoch_<k>.vtkhdf` is the blocked VTKHDF hand-off of
[foehncraft.md](foehncraft.md#blocked-vtkhdf) (layout 1), unchanged, plus:

- `PointData/weight_<body>` in the block `internal`: one 64-bit float per
  point of each partition, in the order of `Points`. Points that several
  partitions hold carry the same value in each, so a reader may take the
  value from any of them (join by `GlobalPointIds`).
- Three text attributes of the group `/VTKHDF`, beside `koflcraft_version`:
  `koflcraft_motion_format` (`koflcraft.motion-bundle`),
  `koflcraft_motion_format_version` and `koflcraft_motion_epoch` (the index
  as text).

The coordinates in the file are the mesh at `rest`. Cell numbers used
anywhere in the bundle are `CellData/OriginalCellIds`, point numbers are
`PointData/GlobalPointIds`, and a boundary face is named by its patch and
its position in the patch's block.

Not in the format: extra knots in theta per node (for motion a weighted sum
cannot give). The field name `knots` is reserved.

## 5. Motion laws

Every law gives `s(theta)` in metres along the axis of its body; a positive
value moves the body in the direction of `axis`. Angles are in the unit of
`parameter`. With degrees, `phi = (theta - tdc) * pi / 180`.

| `kind` | Inputs | Law |
|---|---|---|
| `crank_slider` | `stroke`, `rod`, `pin_offset` e, `tdc` | with r = stroke/2: `s = r (cos(phi) - 1) + ( sqrt(rod² - (r sin(phi) - e)²) - sqrt(rod² - e²) )`, the pin height less its value at `tdc`, where the crank is parallel to the cylinder axis. For e = 0 that is top dead centre, s is 0 there and −stroke at bottom dead centre, so the axis points from the piston to the head. For e ≠ 0 top dead centre (crank and rod in one line) is asin(e / (rod + r)) after `tdc`, s is a little above 0 there, bottom dead centre is 180° + asin(e / (rod − r)) after `tdc`, and the travel sqrt((rod + r)² − e²) − sqrt((rod − r)² − e²) is a little more than the stroke. Needs rod > r + \|e\| |
| `harmonic` | `amplitude`, `phase` | `s = -amplitude/2 * (1 - cos(2 pi (theta - phase) / period))` |
| `table` | `theta` (strictly rising, inside one period), `s` (same length), `interpolation` | interpolation in the table, continued periodically: the value at `theta[0] + period` is `s[0]`. A table may repeat its first point at the end (`theta[n-1] - theta[0]` = period, with the same `s`); a reader drops that point. KoflCraft writes tables without it |

**A crank-slider in a configuration of `motion.build`** takes the
offsets as an engine drawing gives them and counts the crank angle from
top dead centre: `pin_offset` (the piston pin's distance from the cylinder
axis) and `crank_offset` (the crankshaft's), both positive on the side
where the crank pin is a quarter turn after top dead centre, and `tdc`,
the angle of top dead centre itself. For the motion along the axis the
two act as one, e = `pin_offset` − `crank_offset`. KoflCraft writes the law
above into `motion.json`: `pin_offset` = e and `tdc` moved back by
asin(e / (rod + r)), so a reader sees one law whatever the input. Example:
stroke 90 mm, rod 150 mm, pin offset 4 mm, crankshaft offset −9 mm: e =
13 mm, `tdc` in the file −3.82°, bottom dead centre 183.29° after top dead
centre, travel 90.37 mm. Without offsets the file holds the input as it is.

`interpolation` of a table:

- `linear`: straight lines between neighbours (at least 2 knots).
- `cubic_periodic`: the periodic cubic spline with two continuous
  derivatives through the knots (at least 3 knots). It is unique: with the
  intervals `h_i = theta_{i+1} - theta_i` (indices wrap around the period)
  the second derivatives `M_i` solve the cyclic system `h_{i-1} M_{i-1} +
  2 (h_{i-1} + h_i) M_i + h_i M_{i+1} = 6 ( (s_{i+1} - s_i) / h_i - (s_i -
  s_{i-1}) / h_{i-1} )`, and on interval i with `u = theta - theta_i`:
  `s = s_i + u ( (s_{i+1} - s_i) / h_i - h_i (2 M_i + M_{i+1}) / 6 ) + u² M_i / 2 + u³ (M_{i+1} - M_i) / (6 h_i)`.
  It can overshoot next to a flat part, so it is for smooth tables.
- `monotone_cubic`: a cubic Hermite curve on every interval with the slopes
  of Fritsch and Butland (1984), which has one continuous derivative and
  never leaves the range of two neighbouring values, so a lift table with a
  flat part stays flat (at least 3 knots). With the secants `d_i =
  (s_{i+1} - s_i) / h_i`: the slope at knot i is `m_i = 0` when `d_{i-1} *
  d_i <= 0`, else `m_i = (w1 + w2) / (w1 / d_{i-1} + w2 / d_i)` with `w1 =
  2 h_i + h_{i-1}` and `w2 = h_i + 2 h_{i-1}`. On interval i with `t =
  (theta - theta_i) / h_i`:
  `s = (2t³ - 3t² + 1) s_i + (t³ - 2t² + t) h_i m_i + (-2t³ + 3t²) s_{i+1} + (t³ - t²) h_i m_{i+1}`.

For a valve the axis points along the opening direction and `s` is the
lift. The lift of a valve is never zero, also when the valve is closed: it
then rests at its smallest lift (section 6a).

**Rounding.** Two programs agree on a law to the tolerance of `check`,
not to the last bit. KoflCraft evaluates two of the laws in an order that
keeps what matters exact, and a reader that relies on these properties
does the same:

- `crank_slider` as it stands above, the crank's part and the rod's part
  each as a difference of like terms: exactly 0 at `tdc`. (Summing the pin
  height first, `r + sqrt(rod² - e²)`, and subtracting it leaves about
  1e-17 m.)
- `monotone_cubic` from the nearer knot. With `b(x) = x² (3 - 2x)`: the
  value part is `s_i + (s_{i+1} - s_i) b(t)` for t ≤ 1/2 and `s_{i+1} -
  (s_{i+1} - s_i) b(1 - t)` above, and the slope part `h_i t (1 - t) (m_i
  (1 - t) - m_{i+1} t)` is added to it. This is the curve of the formula
  above; a flat part is then flat to the last bit (a lift of exactly 0
  stays exactly 0) and each end of an interval is its knot value. The sum
  of the four basis functions times the values is not: it misses a flat
  value by one rounding step here and there.

## 6. Events and transfer files

At an event the solver leaves epoch `from` and enters epoch `to` at
`theta`. Both meshes are moved to `theta` by the rule of section 2 (for the
event at the end of the period, epoch 0 is taken at `theta` minus the
period). They fill the same domain.

`transfer_<k>.h5` is an HDF5 file (superblock 2, contiguous little-endian
data sets, written by KoflCraft's own writer, as the mesh files are):

| Path | Type | Content |
|---|---|---|
| attributes of `/` | text, integers | `format` = `koflcraft.motion-transfer`, `format_version` = `0.3`, `from_epoch`, `to_epoch`, `from_cells`, `to_cells` |
| `/theta` | float64 [1] | the angle of the event |
| `/cells/identity` | int64 [to_cells] | for every cell j of the new mesh: the cell of the old mesh that is the same cell, or −1 when cell j has a row below |
| `/cells/rows` | int64 [R] | the new cells that have a row, rising |
| `/cells/offsets` | int64 [R + 1] | row r owns the pairs `offsets[r]` to `offsets[r+1]` − 1 |
| `/cells/columns` | int64 [P] | the old cell i of every pair |
| `/cells/volumes` | float64 [P] | the overlap volume V_ij of every pair, m³; never 0, and negative where a moved cell is tangled (see below) |
| `/cells/centroids` | float64 [P, 3] | the centroid c_ij of every overlap |
| `/faces/<patch>/…` | | reserved: the same seven data sets for the boundary faces of a patch, with areas in place of volumes. Not written |

What holds, and what `motion.check` measures on every transfer (the
largest value of each goes to `events[].closure`):

| Name | Statement | Measure |
|---|---|---|
| `rows` | the overlaps of a new cell fill it: Σ_i V_ij = V_j | largest \|Σ_i V_ij − V_j\| / V_j |
| `columns` | an old cell is handed over completely: Σ_j V_ij = V_i, where an identity cell j counts with V_j | largest \|Σ_j V_ij − V_i\| / V_i |
| `moments` | the overlap centroids are consistent with the old cell: Σ_j V_ij c_ij = V_i x_i | largest \|Σ_j V_ij (c_ij − x_i)\| / (V_i · V_i^(1/3)) over the old cells with rows: the same number where the column closes, and one that does not depend on the origin where it does not (a cell that the other mesh covers in part, `motion.transfer` with a larger `closure`) |
| `identity` | an identity cell has the same volume in both meshes | largest \|V_j − V_i\| / V_i |

All four are zero up to round-off. With them the second-order hand-over

```
q_j = (1 / V_j) * Σ_i V_ij * ( q_i + grad q_i · (c_ij − x_i) )
```

conserves every quantity to round-off (the first two) and reproduces a
linear field exactly (the third). An identity cell copies its value.
`kind` says how the pairs were found. The file has the same layout for
both kinds, and a reader applies it the same way.

- `layers` (KE0): exact overlaps of cell layers along straight columns.
  The cells outside the layered zone are identity cells.
- `polyhedral` (KE1): overlaps of general polyhedral cells, for two meshes
  that share nothing but the boundary of the domain.

### Polyhedral overlaps

How `motion.build` (with `transfer` = `polyhedral` or `alternate`) and
`motion.transfer` find them; the benchmark and the literature are in
[research/motion-polyhedral-overlap.md](../research/motion-polyhedral-overlap.md).

- **The cell is the certificate's cell.** A cell is the sum of the
  tetrahedra over its faces (cell centre, face node average, two
  neighbouring face nodes), each with the sign of its orientation, as in
  section 7. So a cell that is not convex, or has a warped face, is handed
  over exactly for the geometry the solver computes with: its tetrahedra
  that count negative are taken off. V_ij is the sum of signed
  tetrahedron overlaps, c_ij comes from their first moments.
- **Exact decisions.** Two tetrahedra are clipped against each other
  plane by plane, and every decision "on which side of this plane" is an
  exact predicate on points of the two meshes. Faces of the two meshes
  that lie in one plane (shared walls, layers at the same height) need no
  tolerance and no perturbation, and a corner is placed from exact values
  where rounded ones would be noise.
- **Identity cells.** A new cell with the same nodes (to 1e-12 of its
  size) and the same faces as an old cell is an identity cell, as for
  `layers`.
- **Rounding.** A pair whose volume lies within 1e-15 of the smaller of
  its two cells of zero is left out. Faces that coincide on the drawing but differ in
  the last bits of their nodes can leave pairs of 1e-15 to 1e-12 of a
  cell: they are true overlaps of the stored nodes, and a reader treats
  them as any pair. A pair centroid lies inside the bounding boxes of both
  cells.
- **Closure.** The measures are round-off, not bitwise zero: 1e-15 to
  1e-14 for rows and columns, up to about 1e-12 for moments on the cases
  measured so far. A writer refuses a transfer above the limit `closure`
  (1e-10).
- **Negative pairs (0.3).** A moved mesh can have tangled cells: the
  fan of one face of a cell passes through another face of the same cell
  (the defect `kofl mesh` refuses at rest, CORE-09). Nodes that move by
  their weights make some from the first steps on, near walls where the
  stored faces are already steep. Such a cell counts a sliver of space
  negatively, and a neighbour counts the same sliver twice, so the cells
  still fill the domain once. A new cell that meets only the sliver gets
  a negative V_ij from it. Kept, the pairs close to round-off. Dropped as
  rounding, as 0.2 did, they open the rows and columns by their size: a
  flat valve hand-over on a Mac failed at 8.3e-7 so, by one negative
  pair of 8.3e-7 of a cell; kept, it closes to 1.1e-14. A reader
  applies a negative pair like any other. The hand-over formula above
  stays conservative and exact for linear fields; a negative weight of
  this size moves a bounded field outside its bounds by at most that
  fraction of its range.
- **The same domain.** Both meshes must bound the same polyhedron. The
  generated cases do: the walls of all their meshes are the same polygons.
  Two triangulations of a curved wall do not, and neither does a mesh
  without nodes on a sharp corner edge of the wall against one that has
  them. Such a pair
  does not close and is refused (`MOT001` in a build, `MOT004` in
  `motion.transfer`), never written with a silent loss.
- **Cost.** Seconds where layer overlaps take milliseconds: about 1,400 to
  5,000 new cells per second on four threads, both meshes in memory.

## 6a. Seals and regions: valves that close (0.4)

A closed valve lets no gas through. A mesh with a thin gap does not do
that: whatever the gap, some gas leaks. So the closed valve has a mesh of
its own, in epochs of its own:

- The valve rests at its smallest lift while it is closed. The cells of
  the gap stay in the mesh; the domain has the same volume as with the
  valve open at that lift.
- The interior faces of the gap on one closed line around the port, the
  **seat line**, are cut: each becomes two wall faces, one per side, and
  the nodes between the two sides are doubled (the copies lie at the same
  place and have the same weights). No face joins the two sides, so
  nothing can flow from one to the other.
- The cells keep their numbers. The event that closes the valve and the
  one that opens it hand every cell over as an identity cell when the
  cells of the two meshes are the same: no gas moves.

The two wall patches of the cut are a **seal**. The connected parts of
the mesh it separates are **regions**: the port and the pipe, the intake
port and the cylinder.

```json
  "seals": [{"name": "seat", "body": "valve", "patches": ["seat_port", "seat_pipe"]}],
  "regions": [{"name": "port", "patch": "inlet"}, {"name": "pipe", "patch": "outlet"}],
  "epochs": [{"index": 0, "…": "…", "closed_seals": ["seat"]}, {"index": 1, "…": "…"}],
  "events": [{"index": 0, "…": "…", "seals_opened": ["seat"], "seals_closed": [],
              "regions_joined": [["port", "pipe"]], "regions_split": []}]
```

| Field | Meaning |
|---|---|
| `seals[].name` | a name no other seal has |
| `seals[].body` | the body whose motion opens and closes the gap; may be left out |
| `seals[].patches` | the wall patches of the cut. They are on the mesh of an epoch exactly when the seal is closed there, and in no other patch list. Wall velocity zero: the valve rests while it is closed |
| `regions[].name`, `patch` | a region is named by a patch that is on every mesh (one of the four lists of section 2) and lies in this region alone |
| `epochs[].closed_seals` | the seals that are closed in the epoch; left out when there is none |
| `events[].seals_closed` | the seals that are closed in epoch `to` and not in epoch `from` |
| `events[].seals_opened` | the seals that are closed in epoch `from` and not in epoch `to` |
| `events[].regions_split` | pairs of regions that are one connected part of the mesh of `from` and two parts of the mesh of `to`. Only with a seal that closes |
| `events[].regions_joined` | the same the other way round. Only with a seal that opens |

What the solver makes of it is its own matter: a closed region has a
pressure level of its own, and two regions of different pressure meet when
a valve opens. The bundle says only where the walls are.

`motion.check` holds the index against these rules (`MOT002`) and the
meshes against the index (`MOT003`): the seal patches on the meshes, and
the regions an event names against the parts the two meshes really have.

## 7. The certificate

`motion.build` moves every epoch through its valid range without flow and
writes one row of numbers per checked angle: `valid_from`, `start`,
`valid_to` and every multiple of the certificate step between them
(`certificate_step` of the configuration, 5 degrees unless given), in
rising order. `motion.check`
computes them again from the files alone and fails when one differs or
breaks a limit. The geometry is the one FoehnCraft uses: a cell is the sum
of the tetrahedra from one of its points over the triangles (face node
average, edge) of its faces.

| Number | Definition | Limit |
|---|---|---|
| `domain_volume` | the sum of the cell volumes | – |
| `min_volume_ratio` | the smallest V(theta) / V(rest) of a cell | not below `min_volume_ratio`; a volume ≤ 0 always fails |
| `max_non_orthogonality_deg` | the largest angle between the area vector of an interior face and the line from the owner's centroid to the neighbour's | not above `max_non_orthogonality_deg` |
| `max_aspect_ratio` | the largest ratio, over the cells, of the longest to the shortest distance from the cell centroid to the centroids of its faces | not above `max_aspect_ratio` |
| `min_clearance` | the smallest distance between a node that moves with a body (a node of a patch in `bodies[b].patches`) and a node of a patch in `fixed_patches` or a node that moves with another body; node to node. `null` when the mesh has no such pair of nodes | reported; a clearance ≤ 0 fails |
| `max_boundary_deviation` | the largest distance a node of a sliding or fixed patch has moved out of its patch, measured along the normal of the patch at the node (area-weighted over the faces of the patch around it, at rest), and the largest error of a rigid node against its body | not above `max_boundary_deviation` (metres) |

`closure` in the limits is the bound for the four transfer measures of
section 6, and for the change of the domain volume across an event.

A build from mesh files or from an STL (section 8) also refuses a moved
mesh where a face of a sliding wall folds over: a triangle of its fan
(from the node average) that faced the way of the face at rest and no
longer does. A node that slides in the plane of its wall past its
neighbours, or over the edge of the wall, keeps the volumes positive and
the boundary deviation at zero, but the solver sees a folded face and
the overlaps of the next event do not add up. This is not a number of
the certificate, so `motion.check` does not compute it again.

`motion.check` computes every number again with the same code, so on the
machine that wrote the bundle the numbers are equal. Between machines and
compilers they may differ in the last digits, so a number counts as
different only outside these tolerances:

| Number | Tolerance |
|---|---|
| a motion law against its check values | 1e-12 of the largest \|s\| |
| `domain_volume`, `expected.domain_volume` | 1e-12 relative |
| `min_volume_ratio` | 1e-10 |
| `max_non_orthogonality_deg` | 1e-6 relative plus 1e-4 degrees |
| `max_aspect_ratio` | 1e-9 relative |
| `min_clearance` | 1e-9 relative plus 1e-15 m; `null` must meet `null` |
| `max_boundary_deviation` | the limit `max_boundary_deviation`, at least 1e-15 m |
| angles (`start`, `end`, `theta` of an event) | 1e-9 degrees |

A limit that is broken fails whatever the stored number says.

## 8. Tools

The tools read one JSON input and answer with the usual result envelope
([tools.md](tools.md)); nothing is interactive. On the command line:

```sh
kofl motion build CONFIG.json NEW_OUTPUT_DIR   # the tool motion.build
kofl motion check BUNDLE_DIR                   # the tool motion.check
kofl --check motion build CONFIG.json NEW_OUTPUT_DIR   # the cell count only, nothing written
kofl motion transfer OLD_MESH NEW_MESH NEW_OUTPUT_DIR [--back] [--thickness M] [--closure LIMIT]   # the tool motion.transfer
```

`CONFIG.json` holds the object that is `config` in the tool input. Each
command prints the result of its tool as JSON and ends with status 0; a
failure prints `{"error": {"code": …, "diagnostic": "MOT00x", "message":
…}}` and ends with status 1.

| Tool | Kind | Does |
|---|---|---|
| `motion.build` | start-build | writes a new bundle directory from a configuration: `{"config": {"case": …}, "output": "DIR"}` |
| `motion.check` | read | `{"bundle": "DIR"}`: reads the bundle from its files only and replays it without flow: every digest, every motion law against its check values, the weights of every patch against the table of section 2, the certificate numbers, the expected volumes, and the four closure measures of every transfer. Fails with `MOT003` and the full report when one check fails |
| `motion.transfer` | start-build | `{"old": "A.vtkhdf", "new": "B.vtkhdf", "output": "DIR"}`: writes the transfer file between two mesh files of the same domain into a new directory, outside a bundle (below). Fails with `MOT004` when the operator does not close |

Cases of `motion.build` in this stage (generated, no input files; both are
block topologies of rings around the x axis, built by the block mesher
with transfinite interpolation):

| `case` | Geometry | Body | Patches |
|---|---|---|---|
| `cylinder_piston` | a closed cylinder from the head at x = 0 to the piston: O-grid with an H-core | `piston`, crank-slider (or any law given as `motion`), axis −x | `head` (fixed), `liner` (sliding), `piston` |
| `valve_in_pipe` | a pipe with a narrower port, a valve stem on the axis and a flat valve head below the port exit that opens into the wider pipe | `valve`, lift table with `cubic_periodic` (or any law given as `motion`), axis +x | `inlet`, `port_wall`, `seat`, `outlet` (fixed), `pipe_wall` (sliding), `valve_stem` (sliding patch of the body), `valve_head` |

Without `layers` in the configuration a bundle has one epoch and no
events (a valve with `closed` has an event where it closes and one where it
opens). With `layers` (`spacing`, `growth`, `min`) the layered zone (the
cylinder; the gap between seat and valve head) keeps its cell layers
between `spacing / growth` and `spacing * growth` thick: when a layer
leaves that range, an event ends the epoch and the next mesh has
`round(height / spacing)` layers, at least `min`. The cycle is scanned in
steps of `event_step`, so an event lies on a multiple of it. The last
event of the cycle leads back to the first mesh.

The keys of a configuration; every one but `case` has a default, and an
unknown key is refused. Lengths in metres, angles in degrees.

| Key | Case | Default | Meaning |
|---|---|---|---|
| `case` | both | – | `cylinder_piston` or `valve_in_pipe` |
| `bore`, `stroke`, `rod`, `pin_offset`, `crank_offset` | cylinder | 0.086, 0.086, 0.148, 0, 0 | the cylinder and its crank-slider (offsets as in section 5) |
| `compression_ratio` | cylinder | 10 | (clearance + travel) / clearance; the head is flat, so the clearance height at top dead centre is travel / (ratio − 1). The travel is the stroke without offsets |
| `axial_cells` | cylinder | 8 | cell layers between head and piston; not together with `layers` |
| `radial_cells` | cylinder | 4 | cells from the core to the liner |
| `stem_radius`, `port_radius`, `valve_radius`, `pipe_radius` | valve | 0.003, 0.012, 0.016, 0.025 | the four radii, rising |
| `port_length`, `head_thickness`, `pipe_length` | valve | 0.03, 0.004, 0.09 | inlet to seat plane, thickness of the valve head, inlet to outlet |
| `lift_min`, `lift_max` | valve | 0.001, 0.008 | smallest and largest lift of the default law |
| `radial_cells` | valve | [2, 4, 2, 4] | cells of the four bands: inside the stem radius (below the valve), stem to port, port to valve rim, rim to pipe |
| `port_cells`, `gap_cells`, `side_cells`, `below_cells` | valve | 8, 4, 2, 12 | cell layers of the four zones along the axis; `gap_cells` not together with `layers` |
| `core_cells` | both | 4 | cells along a side of the square core: a quarter of the cells around |
| `core_fraction` | both | 0.6 | half the side of the core against the innermost radius (0.1 to 0.9) |
| `layers` | both | none | `{"spacing": …, "growth": 1.5, "min": 2}` |
| `transfer` | both | `layers` | how the overlaps of an event are found: `layers` (exact slabs of the layered zone) or `polyhedral` (general overlaps of all cells, section 6). The index names it only when it is `polyhedral` |
| `alternate` | both | none | `{"radial_cells": …, "core_fraction": …}`, one or both: every second mesh of the cycle gets this cross-section between the same walls (for the valve `radial_cells` is the list of four). Needs `layers`; its events are `polyhedral`. A method test: meshes that share no cell |
| `closed` | valve | none | `{"from": …, "to": …}`: the valve is closed from the angle `from` to the angle `to`, over the end of the period when `to` is the smaller one. Its law must rest there. The seal is `seat` with the patches `seat_port` and `seat_pipe` along the edge of the port, the regions are `port` (patch `inlet`) and `pipe` (patch `outlet`) (section 6a) |
| `motion` | both | see below | a motion law of section 5 in place of the default |
| `period` | both | 360 | the period of theta; a multiple of 360 for a crank-slider |
| `overlap` | both | 2 | how far before its `start` an epoch is certified (`valid_from`) |
| `certificate_step` | both | 5 | the step of the certificate rows |
| `event_step` | both | 1 | the step of the search for events |
| `limits` | both | section 7 | the five limits of the certificate |

The default law of the cylinder is the crank-slider of `stroke`, `rod`,
`pin_offset` and `crank_offset` with top dead centre at 0. The default law of the valve is a
table of twelve points of a raised cosine, `lift_min + (lift_max −
lift_min) (1 − cos(2 pi theta / period)) / 2` at twelve equal steps of the
period, with `cubic_periodic`: the smallest lift at 0, the largest at half
the period. With `closed` it is a table with `monotone_cubic`: the raised
cosine at thirteen equal steps over the open part, and `lift_min` over
the closed one. A valve that closes adds two events, at `from` and at
`to`, also without `layers`. The examples in
`examples/gallery/motion/` hold a 720 degree lift table with a flat part
and `monotone_cubic`.

Diagnostics: `MOT001` (the configuration cannot be built), `MOT002` (the
bundle cannot be read: a missing file, a wrong digest, an unknown
version), `MOT003` (a check of the replay failed), `MOT004` (two meshes
whose overlap operator does not close, `motion.transfer`).

### Bundles from mesh files (`case`: `mesh`, stage KE2a)

With `"case": "mesh"` the meshes of the bundle are not generated: they are
mesh files of any geometry, as `kofl mesh` or an epoch file writes them,
each stored at the angle `rest` where its bodies stand as the file shows
them. `motion.build` gives every node a weight per body, moves each mesh
through its range, certifies it, and finds the overlaps of every event by
section 6 (`polyhedral`).

```json
{
  "case": "mesh",
  "meshes": [{"mesh": "chamber.vtkhdf", "rest": 0}],
  "bodies": [{
    "name": "valve", "patches": ["valve_head", "valve_seat"],
    "sliding_patches": ["valve_stem"], "axis": [1, 0, 0],
    "motion": {"kind": "harmonic", "amplitude": 0.001, "phase": 0}
  }],
  "sliding_patches": ["liner"]
}
```

| Key | Default | Meaning |
|---|---|---|
| `meshes` | – | 1 to 400 entries `{"mesh": FILE, "rest": ANGLE}`, in rising `rest` within one `period`. A relative path is read from the working directory of the command. Mesh k serves from its `rest` to the `rest` of the next one (the last up to the first plus `period`); an event at that angle hands over to the next mesh |
| `bodies` | – | `name`, `patches` (they move with the body), `sliding_patches` (they slide along the body, as a valve stem in its guide), `axis` (a unit vector), `motion` (a law of section 5). The body moves by `s(theta) − s(rest)` from the stored mesh |
| `sliding_patches` | none | walls the bodies slide along (a liner): their nodes keep the weight their solve gives along the axis, for each body that reaches the wall (the wall touches a patch of the body, or a sliding wall that does). For any other body they stay (weight 0): a valve does not slide the liner, a piston not the valve stem, so no node slides out over the edge of a wall at rest |
| `fixed_patches` | every patch no list names | walls that never move |
| `weights` | `{"method": "rbf"}` | how the weights reach the inside, below |
| `period`, `overlap`, `certificate_step`, `limits` | 360, 2, 5, section 7 | as for the generated cases |

The weight methods (`weights.method`), measured in
[research/motion-node-weights.md](../research/motion-node-weights.md):

| `method` | Keys | What it solves |
|---|---|---|
| `rbf` (default) | `centres` 2000, `support` 1 | Wendland C2 radial basis functions on farthest-point centres of the walls, `support` against the size of the domain. The longest life of the meshes in the benchmark; a few seconds on 150k points |
| `harmonic` | – | Laplace's equation on the cells (polygon Laplacian): smooth, but the cells near a moving wall take most of the motion |
| `graded` | `exponent` 2 | Laplace's equation with the diffusivity `1 / d^exponent`, `d` the distance to the moving wall: the near cells move more rigidly |
| `biharmonic` | – | bilaplacian; slow, it may not converge on large meshes |
| `idw` | `near` 0.25 | inverse distance weights from the wall nodes, each by its share of wall area |

The limits of the certificate are raised to the stored mesh: a mesh of
any geometry often has faces near 90 degrees at rest (at convex edges on
top of wall layers). Each mesh is held to the larger of `limits` and its
own worst value at rest plus 2 degrees for non-orthogonality (never 90)
and times 1.25 for the aspect ratio; the index holds the raised limits,
the asked ones and, per epoch, the worst face with its position. A mesh
that breaks its limits inside its range is refused (`MOT001`) with the
epoch, the angle and the place: store a mesh nearer to that angle. An
event whose overlap does not close is refused too: the two meshes must
bound the same domain at that angle.

### Bundles from an STL (`case`: `stl`, stage KE2b)

With `"case": "stl"` the engineer gives one closed STL of the domain with
its patch map, the settings of `kofl mesh`, and the bodies. KoflCraft plans
the epochs itself: it moves the STL to an angle, meshes it with
`kofl mesh`, gives every node its weights, and moves the mesh through the
cycle without flow until a limit of the certificate breaks (the limits
raised to that mesh, MOT-20). There the epoch ends and the next mesh is
made from the STL moved to that angle. The bundle is then written as for
mesh files (above): certificate, polyhedral hand-overs, index.

```json
{
  "case": "stl",
  "geometry": "chamber.stl",
  "settings": "settings.json",
  "rest": 0,
  "bodies": [{
    "name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
    "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": 0.006, "phase": 0}
  }],
  "plan": {"step": 2}
}
```

| Key | Default | Meaning |
|---|---|---|
| `geometry` | – | the closed STL of the domain in metres, as the laws of motion are (its numbers are not scaled), every body where its law puts it at `rest`. A relative path is read from the working directory of the command |
| `patches` | the map beside the STL | its patch map (`koflcraft.patch-map`), as `kofl mesh` finds it |
| `settings` | all automatic | the settings of `kofl mesh` for every mesh of the cycle |
| `rest` | 0 | the angle the STL shows; the cycle starts here |
| `bodies`, `sliding_patches`, `fixed_patches`, `weights`, `period`, `overlap`, `certificate_step`, `limits` | as for mesh files | |
| `plan.step` | 1 | the step of the march, degrees: an epoch ends on `rest` plus a multiple of it |
| `plan.placement` | `both_ways` | where a mesh sits in its epoch: `both_ways` (ahead of the start by what the last mesh lived backwards, so it serves the angles before it too; when it does not reach back to the start, it is built again nearer, then at the start) or `start` (at the start, it serves forward: the classic sequence). On the flat valve chamber `both_ways` gave 7 epochs from 12 meshes, `start` 9 epochs from 10 meshes, in the same time |
| `plan.max_epoch` | none | the longest epoch, degrees |
| `plan.max_meshes` | 100 | the most meshes the plan may build, also those it does not keep |
| `plan.epochs` | none | a plan made before: `rest` and `start` of every epoch. The planner then meshes the STL at these angles and does not search. The index holds the plan of every build here, so its `generator.config` builds the same epochs again |

**How the STL moves.** A facet of a patch of body b moves with b; a
facet of a fixed patch stays. The facets of a sliding wall are stretched
along the axis of the body: a corner where the wall meets the body moves
with it, a corner where it meets a wall that stays does not, and a corner
in between moves by the share of its height between the two along the
axis. This keeps every facet in its plane where the axis lies in the wall
(a liner, a valve stem, any prism wall), so the moved STL bounds the same
polyhedron as the mesh of the earlier epoch moved to that angle, and the
event closes. A sliding wall whose facets lean against the axis, or that
meets a body and a fixed wall at the same height along the axis, is
refused.

**Where `kofl mesh` cannot mesh.** When the STL at the start of an epoch
does not mesh, or its mesh breaks a limit within the overlap before it,
the earlier epoch ends one step sooner and the next mesh is made there,
step by step back to the start of the earlier epoch. `kofl mesh` fails at
single angles a few steps apart, so one or two steps are usually enough;
where it fails over a whole range of angles the build stops (`MOT001`)
and names the first angle and the folder of its STL. Then mesh that STL
with other settings (a smaller `size.max` helped on the engine chamber)
and give those settings.

**The work directory.** Beside the bundle, `<bundle>-plan/` (or the
directory of `work`, `kofl motion build CONFIG BUNDLE --work DIR`) holds every
mesh the planner made: `mesh_<n>/geometry.stl` and its patch map (the STL
moved to that angle) and `mesh_<n>/mesh/` (the output of `kofl mesh`, to
look at in ParaView or MurmelCraft), and `plan.json`: per mesh its angle,
its cells, the seconds of meshing and weights, the epoch it serves and the
limit that ended it, or why it was not kept. The result of the tool holds
the same under `plan`. The work directory must be new: when a build
fails, its meshes stay there to look at; remove the directory before the
next build or name another.

### The hand-over between two mesh files

`motion.transfer` takes two mesh files that KoflCraft wrote
(`foehncraft.vtkhdf` of `kofl mesh`, or epoch files), or two SU2 mesh
files (native ASCII format, one zone; a 2D file is extruded to one cell
layer of `thickness` in z, as FoehnCraft extrudes it, so that the cell
numbers are the element order of the file in both programs), and writes
into a new directory:

| File | Content |
|---|---|
| `transfer.h5` | the transfer from `old` to `new` in the format of section 6 (`from_epoch` 0, `to_epoch` 1, `theta` 0). Cells are numbered by `CellData/OriginalCellIds` of the mesh files |
| `transfer_back.h5` | with `"back": true` (`--back`): the transfer from `new` to `old`, made of the same overlaps bit for bit |
| `transfer.json` | the report, format `koflcraft.motion-transfer-report` 0.1: `old` and `new` (cells, points, BLAKE3 digest of the mesh file), `cells` (`identity`, `rows`, `pairs`), `limit`, `closure` (the four measures and `domain_volume`, the difference of the two mesh volumes against the old one), `method` (counts of the computation: tetrahedra, clipped pairs, exact evaluations, pairs left out as rounding), `back` (cells and closure of the way back), `files` with their digests, `limitations` |

Input keys: `old`, `new`, `output`; optional `closure` (the limit, 1e-10),
`back` (false) and `thickness` (the extrusion of a 2D SU2 file, m; needed
for one).

Two meshes of one domain whose curved walls are cut with other chords (the
cosine contour of a nozzle with 34 and 68 chords) do not bound the same
polyhedral domain: a cell along such a wall is covered only in part, and
the operator is refused at the default limit. With a larger `closure` the
transfer is written and `transfer.json` reports how far it opens; the
solver that uses it bounds the uncovered share itself (FoehnCraft's
`[initial.from] closure`, default 0.05). Measured on 2026-12-09 (Linux
x86_64, 4 threads) for two meshes of the plane Mach 2 jet of FoehnCraft
(31,284 and 171,400 cells from SU2, 316,233 overlaps, 27 s): rows 2.2e-2,
columns 3.4e-2, the two domain volumes apart by 2.1e-8 m³. The estimate (`kofl --check motion transfer …`) is
exact: one row per cell of the new mesh. Nothing is written when the
operator does not close. The meshes are read whole, without a motion rule:
what is stored is handed over.

### Bundles from another writer

`motion.check` certifies what `motion.build` wrote, so it is strict. It
wants every entry of sections 3, 4 and 7, every cell as a polyhedron (VTK
type 42 with its face streams, as KoflCraft writes all cells), and mesh
files in the part of HDF5 that KoflCraft and MurmelCraft write (links and
attributes in compact storage, contiguous data sets). A bundle without one
of these fails with `MOT002`, also when a solver would read it.

A reader, in turn, does not depend on what only the mesher knows. The
following entries are the mesher's own record, and a reader accepts a
bundle without them, for example a test fixture that a solver writes for
itself: `mesh-evidence.json`, `certificate.definitions`, the rows
`min_clearance` and `max_boundary_deviation`, the limits
`max_boundary_deviation` and `closure`, and the three `koflcraft_motion_*`
attributes of the mesh files. Every other entry of `motion.json` is
required. Where `min_clearance` is given, a value of 0 or less is refused.

FoehnCraft's own example (`foehn motion example`: a box chamber with a
piston, hexahedra, written with the HDF5 library) is such a fixture.
`motion.check` refuses it; its index, check values, weights and volumes
were held against the closed forms of this page with a separate script on
2026-12-04 (law values to 4e-17 m, volumes to 3e-15 relative).

## 9. What the solver side does with it

Outside this repository, for orientation: FoehnCraft reads the bundle
named in `[mesh_motion] bundle = "…"`, refuses it without certificate,
moves the nodes by section 2 on every step, computes the swept volumes
from the node positions, and at an event applies the transfer and repairs
the face fluxes. Its `motion.replay` moves the bundle without flow and
compares with `expected` and with the certificate.

## Changes from 0.3

- 2026-12-26 (stage KE3): valves that close (section 6a). New are `seals`,
  `regions` and `epochs[].closed_seals`; the four lists of an event that
  were reserved have a meaning now, and `regions_joined` and
  `regions_split` hold pairs of names. The transfer files are as in 0.3,
  and so is their own `format_version`. The index of a bundle without such
  a valve differs from 0.3 in the version only; a 0.3 reader refuses it by
  its version. FoehnCraft reads 0.4 from its stage EN2 on.

## Changes from 0.2

- 2026-12-05 (stage KE2b): a pair volume of a transfer file can be
  negative (section 6, negative pairs). Every other entry and the file
  layout are as in 0.2. A 0.2 reader refuses such a file by its version;
  KoflCraft reads both versions and refuses a negative volume in a 0.2
  file.

## Changes from 0.1

- `epochs[].overlap` is replaced by `valid_from` and `valid_to`: the new
  mesh must exist *before* its `start` for the old time levels, which the
  one number of 0.1 did not say.
- `events` and the transfer files are defined (section 6); a bundle built
  without `layers` still has none.
- A body has `sliding_patches` of its own (a valve stem): the wall
  velocity comes from the body, not from the nodes (section 2). The rule
  "weight exactly 1 on `bodies[].patches`" stays as it was.
- Table interpolation: `cubic_periodic` is now defined (the periodic
  spline with two continuous derivatives, as the solver reads it) and
  `monotone_cubic` is new, for lift tables with flat parts; `check` holds
  13 angles.
- The certificate rows also hold `domain_volume`; the limits also hold
  `max_boundary_deviation` and `closure`; `expected.domain_volume` names
  the epoch of every value.
- Epochs carry `cells` and `points`; mesh files carry three attributes
  of `/VTKHDF`.

## Made exact within 0.2

No file that KoflCraft writes changed with these, so the version stayed.
A reader may refuse a bundle that breaks one of them.

- 2026-12-04: the entries that are the mesher's own record and that a
  reader accepts a bundle without (section 8, bundles from another
  writer).
- 2026-12-04: the order of evaluation of `crank_slider` and
  `monotone_cubic` (section 5, rounding). Values moved by about 1e-17 m.
- 2026-12-04, from a damage check of the solver's reader with 2,140 broken
  index files: the valid range of an epoch reaches at most one period
  beyond `start` and `end`; the angles of a certificate entry and of
  `expected.domain_volume` lie inside the valid range of their epoch; the
  certificate has exactly one entry per epoch (section 3).
- 2026-12-04 (stage KE1): `events[].kind` has a second value,
  `polyhedral` (section 6), for bundles built with `transfer` =
  `polyhedral` or `alternate`. The transfer file and every other entry
  are as they were, and a bundle built without these keys is the same
  file byte for byte. A reader that applies transfers need not know the
  kind; one that checks it must accept both.
- 2026-12-04: the wall and its mesh are told apart in words (section 2):
  a liner is a wall at rest whose mesh lines slide; what lives on a wall
  (a film) is carried by the wall, not by its faces. The four patch lists
  are as they were.
