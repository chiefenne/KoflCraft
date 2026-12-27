# Meshes that move

Part of the [Example gallery](../gallery.md): the **motion bundle**, the
meshes of one whole cycle of a flow with a body on a prescribed, periodic
path, written for [FoehnCraft](https://github.com/chiefenne/Foehncraft)
before the run ([motion-bundle.md](../motion-bundle.md), requirements
section 16a). Inside an epoch the mesh keeps its cells and every node
follows the body by its weight; when the cell layers get too thick or too
thin, the mesh is renewed and a hand-over file holds the exact overlap
volumes between the old and the new cells.

Every entry runs from the folder of its inputs in
[examples/gallery/motion/](../../examples/gallery/motion/). `kofl` is
`target/release/kofl` (`cargo build --release -p mesh-cli`), and outputs
must not exist yet. The pictures are drawn from the files of the bundle
alone by `python3 tools/gallery/motion_gallery.py target/release/kofl target/gallery`
([tools/gallery](../../tools/gallery/README.md)): the script reads the
meshes, moves the nodes by their weights with its own evaluation of the
motion laws and colours the cut through the axis by the weight. The cells
around the axis are not shown; they are the O-grid of the pipe template
([gallery 37b](block.md#pipe-ogrid)).

Entries 136 and 136b are about the hand-over between two meshes that share
no cell (stage KE1, the tool `motion.transfer`); their pictures show a
field carried from the old mesh to the new one. Entry 140 builds a
bundle from a mesh file of `kofl mesh` (stage KE2a, `"case": "mesh"`),
one lets KoflCraft choose the meshes of a cycle from an STL (stage KE2b,
`"case": "stl"`), and the last closes a valve (stage KE3, `closed`).

| # | Example | Body and law | Meshes, cells |
|---|---|---|---|
| 134 | [A cylinder with a piston](#cylinder-piston) | piston, crank-slider | 1 mesh, 1,560; with layers 10 meshes, 312 to 2,808 |
| 134b | [A valve in a pipe](#valve-in-pipe) | valve, lift table | 1 mesh, 3,776; with layers 7 meshes, 3,456 to 4,416 |
| 136 | [A hand-over between two different meshes](#cylinder-alternate) | piston, crank-slider | 10 meshes with two cross-sections in turn, 312 to 2,376 |
| 136b | [A hand-over between two meshes of an elbow](#elbow-handover) | none: two mesh files | 5,319 and 8,959 polyhedra |
| 140 | [A valve that moves in a mesh of kofl mesh](#engine-chamber-valve) | valve, harmonic | 1 mesh file, 29,297 polyhedra |
| 144 | [KoflCraft chooses the meshes of a valve cycle](#engine-planner) | valve, harmonic | 7 meshes from the STL, 33,135 to 35,826 polyhedra |
| 307 | [A valve that closes](#valve-closing) | valve, lift table with a flat part | 9 meshes, 3,456 to 4,416 |

Every bundle below was replayed by `kofl motion check` from its files:
all digests, the motion law against its check values, the weights of
every patch, every certificate row and expected volume computed again,
and the closure of every hand-over.

---

<a id="cylinder-piston"></a>
## 134. A cylinder with a piston

<img src="../figures/gallery/motion-cylinder-piston.png" alt="Top: four cuts through the axis of a cylinder at 0, 60, 110 and 180 degrees crank angle. The head is at the top, the grey piston below moves down, and the cell layers between them, coloured from dark blue at the head (weight 0) to yellow at the piston (weight 1), grow from 2 to 18 layers. Bottom: three curves over the crank angle: the piston displacement from 0 to minus 86 mm, the cells of the mesh in use as steps from 312 to 2,808 and back, and the smallest cell volume against the stored mesh, a saw-tooth between 0.63 and 1.65 that restarts at 1 at each of the ten grey event lines." width="100%">

A closed cylinder, bore and stroke 86 mm, compression ratio 10, between a
flat head at x = 0 and a piston on a crank-slider (rod 148 mm). The mesh
is an O-grid with an H-core, 24 cells around. The head is fixed, the
piston nodes move with the piston (weight exactly 1), and the nodes of
the liner slide along it with a weight that grows linearly from the head
to the piston, so the layers between them stay evenly thick.

```
kofl motion build cylinder.json cylinder                  # one mesh for the whole cycle
kofl motion check cylinder
kofl motion build cylinder-layers.json cylinder-layers    # layers kept near 4 mm
kofl motion check cylinder-layers
```

`cylinder.json` asks for 10 layers and no events: one mesh, 1,560 cells,
whose layers stretch from 0.96 mm at top dead centre to 9.6 mm at the
bottom. `cylinder-layers.json` asks for `"layers": {"spacing": 0.004,
"growth": 1.5, "min": 2}`: the mesh is renewed whenever a layer leaves
2.7 to 6 mm, which gives 10 meshes (312 to 2,808 cells) and 10
hand-overs, the last one back to the first mesh at 360°.

Check (`cylinder-layers`): every hand-over closes to 3.8e-15 or better
(rows, columns, moments), the smallest cell volume against the stored
mesh is 0.63, largest non-orthogonality 23.0°, largest aspect ratio 4.2,
smallest clearance between piston and head 9.56 mm (the clearance height
at top dead centre), and no boundary node leaves its patch (2e-18 m).
The volume of the one-mesh bundle follows the crank-slider times the
area of the 24-sided polygon to round-off.

<a id="valve-in-pipe"></a>
## 134b. A valve in a pipe

<img src="../figures/gallery/motion-valve-in-pipe.png" alt="Top: four cuts through the axis of a pipe at 0, 70, 120 and 180 degrees. A narrow port comes from the top with a grey valve stem on the axis; below the port exit a grey flat valve head moves down into the wider pipe. The cells in the port are dark blue (weight 0), the cells beside and just below the valve head are yellow (weight 1), the cells further down fade back to dark blue at the outlet, and the gap between the port exit and the valve head gains layers from 2 to 8. Bottom: three curves over the angle: the valve lift from 1 to 8 mm, the cells of the mesh in use as steps from 3,456 to 4,416 and back, and the smallest cell volume against the stored mesh, which stays between 0.5 and 1 and restarts at 1 at each of the seven grey event lines." width="100%">

A pipe of 25 mm radius with a port of 12 mm radius, a stem of 3 mm on
the axis and a flat valve head of 16 mm radius below the port exit, which
opens into the pipe. The port, its wall, the seat plane and the outlet
are fixed; the valve head moves with the valve; the nodes of the pipe
wall slide along it; and the stem is a sliding patch *of the valve*: its
nodes slide along the stem, but its wall velocity is the valve's.

```
kofl motion build valve.json valve                        # one mesh, 4 layers in the gap
kofl motion check valve
kofl motion build valve-layers.json valve-layers          # gap layers kept near 1 mm
kofl motion check valve-layers
kofl motion build valve-lift-table.json valve-lift-table  # a lift table over 720 degrees
kofl motion check valve-lift-table
```

The default law is a table of twelve points of a raised cosine from 1 to
8 mm lift, interpolated with `cubic_periodic`. `valve-layers.json` keeps
the layers of the gap near 1 mm: 7 meshes, 3,456 to 4,416 cells, 7
hand-overs. Only the cells of the gap get rows in a hand-over file; the
3,136 cells of the port, beside and below the valve are identity cells,
which a solver copies. `valve-lift-table.json` gives its own lift table
over a 720° cycle (0.5 mm for the first 330°, then up to 9 mm and back)
with `monotone_cubic`, which keeps the flat part flat.

Check (`valve-layers`): every hand-over closes to 9.3e-15 or better, the
smallest cell volume against the stored mesh is 0.50, largest
non-orthogonality 13.8°, largest aspect ratio 18.6 (the small cells
below the stem), smallest clearance between valve head and seat 1.0 mm
(the smallest lift). `valve-lift-table`: smallest volume ratio 0.26
against the limit of 0.2, clearance 0.5 mm.

<a id="cylinder-alternate"></a>
## 136. A hand-over between two different meshes

<img src="../figures/gallery/motion-polyhedral-event.png" alt="Top: two cuts through the axis of the cylinder at 109 degrees, the mesh before the event with 12 cell layers and the mesh after it with 18 layers and other radial lines. Both carry the same smooth field, a yellow bump right of the axis on a dark blue ground, in coarser and finer cells. A third panel shows both meshes inside a dashed frame near the piston: wide blue lines of the old mesh and thin orange lines of the new one, which cross each other and coincide on two layers. Bottom: a bar chart of the old cells a new cell takes from, 1 to 12 with the most at 4; the closure measures rows, columns and moments of all ten hand-overs between 1e-15 and 2e-14, far below the dashed limit at 1e-10; and the values after the hand-over against the field itself, a narrow band on the diagonal." width="100%">

The cylinder of entry 134, but every second mesh of the cycle has another
cross-section: `"alternate": {"radial_cells": 4, "core_fraction": 0.45}`
beside 5 radial cells and a core of 0.6. Layers and cross-section change
together at every event, so no cell of the old mesh is a cell of the new
one, and no overlap is a plain slab between two layers. The hand-over is
found by cutting every new cell against the old cells it meets
(`"kind": "polyhedral"` in `events[]`; [motion-bundle.md, section 6](../motion-bundle.md#6-events-and-transfer-files)).

```
kofl motion build cylinder-alternate.json cylinder-alternate
kofl motion check cylinder-alternate
```

10 meshes (312, 396, 780, 1,056, 1,872, 2,376 cells and back) and 10
hand-overs with 1,904 to 11,424 overlaps; the build takes 4.4 s on four
threads, against 0.3 s for the layer overlaps of entry 134. Check: rows
and columns of every hand-over close to 2.2e-15 or better, the moments to
1.9e-14, against the limit of 1e-10.

The picture shows the event at 109°: 1,872 old and 2,376 new cells,
11,424 overlaps, 4.8 old cells per new cell on average and at most 12. The
script puts a smooth field on the old mesh and takes it to the new one
with the formula of the format page, from the hand-over file alone: the
integral of the field is the same to the last digit, and the new values
lie within 1.2 % of the range of the field at the new centroids. That is
the script's arithmetic, not a flow.

`alternate` is a method test: it makes meshes that share nothing but
their walls, for the solver's general hand-over. `"transfer":
"polyhedral"` alone keeps the meshes of entry 134 and finds their layer
overlaps again by cutting (volumes to 6e-15 of a cell, 7.5 s).

<a id="elbow-handover"></a>
## 136b. A hand-over between two meshes of an elbow

<img src="../figures/gallery/motion-transfer-elbow.png" alt="Top: two cuts through the middle of an L-shaped duct, meshed with 5,319 and with 8,959 polyhedral cells, thin layers along the walls. Both carry the same smooth field, a yellow bump in the corner of the duct on a dark blue ground. A third panel shows both meshes inside a dashed frame at the inner corner: wide blue lines of the old cells and thin orange lines of the new cells cross each other without a common line except at the walls. Bottom: a bar chart of the old cells a new cell takes from, 1 to 19 with the most at 6; the closure measures there and back, rows and columns near 3e-15 and moments near 4e-13, below the dashed limit at 1e-10; and the values after the hand-over against the field itself, a narrow band on the diagonal." width="100%">

`kofl motion transfer` writes the hand-over between any two mesh files of
the same domain, without a bundle. Here: the elbow fixture, meshed twice
with polyhedra and wall layers. From the repository root (`kofl` does not
create the folder above an output, so `out/` is made first):

```
mkdir -p out
kofl mesh test-fixtures/elbow/elbow.stl out/elbow-coarse --level coarse --units m
kofl mesh test-fixtures/elbow/elbow.stl out/elbow-medium --level medium --units m
kofl --check motion transfer out/elbow-coarse/foehncraft.vtkhdf out/elbow-medium/foehncraft.vtkhdf out/elbow-handover
kofl motion transfer out/elbow-coarse/foehncraft.vtkhdf out/elbow-medium/foehncraft.vtkhdf out/elbow-handover --back
```

The `--check` line prints the estimate (8,959 rows) and writes nothing.
`out/elbow-handover/` holds `transfer.h5` (old to new), `transfer_back.h5`
(new to old, the same overlaps bit for bit) and the report
`transfer.json`. 54,884 overlaps, 6.1 old cells per new cell on average
and at most 19; no cell is the same in both meshes. Closure: rows
3.7e-15, columns 2.9e-15, moments 2.8e-13 (back 5.2e-13), and the two
meshes have the same volume to 5.5e-15. Some cells of these meshes are
not convex; they are handled exactly (765 and 1,480 of the tetrahedra the
cells are made of count negative). 5.7 s on four threads.

The field of the picture: integral kept to 1e-16, values within 3.3 % of
the range of the field at the new centroids (the cells are coarse against
the bump).

Two meshes that do not bound the same domain are refused, and nothing is
written. The same elbow as swept hexahedra (`--mesher auto`, 19,200
cells) has no node on the two corner edges of the bend, so its cells cut
the corners: a volume of 4.99981 against 5.

```
kofl mesh test-fixtures/elbow/elbow.stl out/elbow-hex --mesher auto --units m
kofl motion transfer out/elbow-coarse/foehncraft.vtkhdf out/elbow-hex/foehncraft.vtkhdf out/elbow-refused
```

The second command ends with status 1 and `MOT004`: "the operator between
the two meshes does not close: … domain volume 3.84e-5 (limit 1e-10)".

What these bundles are for: FoehnCraft's reader of motion bundles and its
hand-over between meshes are tested on them. They are method tests, not
engine geometry, and no flow has been computed on them yet.

---

<a id="engine-chamber-valve"></a>
## 140. A valve that moves in a mesh of kofl mesh

<img src="../figures/gallery/motion-engine-chamber-weights.png" alt="Top left: a cut through an engine chamber with a port, a valve stem and a valve head with a 45 degree seat, coloured by node weight: yellow at the valve, blending through green into dark blue at the head, the liner and the piston. Top right: a line chart over the crank angle; the worst face of the moved mesh stays between 86 and 87.3 degrees, below the dashed limit at 88.4 degrees that was raised to the stored mesh and far above the dotted asked limit of 75 degrees; a grey curve shows the valve travel down to 1.5 mm. Bottom: the polyhedral mesh with three thin wall layers around the valve, stored at 8 mm lift and moved 1.5 mm towards the seat; the layers keep their shape and the cells below the valve are squeezed." width="100%">

A motion bundle from a mesh file of any geometry: the engine chamber of
[test-fixtures/engine-chamber](../../test-fixtures/engine-chamber/README.md)
(bore 86 mm, an offset valve with a 45 degree seat), meshed by `kofl mesh`
and given to `motion.build` with `"case": "mesh"`. From the folder
`examples/gallery/motion/engine-chamber-valve/`:

```
kofl mesh ../../../../test-fixtures/engine-chamber/chamber.stl chamber --settings ../../../../test-fixtures/engine-chamber/settings.json
kofl motion build valve-chamber.json valve-chamber
kofl motion check valve-chamber
```

`valve-chamber.json` names the mesh file, the angle where the valve stands
as the file has it (`rest` 0, lift 8 mm), and the valve by its patches:
`valve_head` moves with it, `valve_stem` slides along it in its guide, the
`liner` is a wall the valve slides along; every other patch is fixed. The
law is harmonic with `amplitude` 1.5 mm, so the valve closes by 1.5 mm at
180 degrees and comes back.

Every node gets a weight by radial basis functions (the default, 5.3 s for
248,251 points): 1 on the valve, 0 on the fixed walls, blending in
between. The mesh has faces of 86.4 degrees at rest, on top of the wall
layers, so the limit of 75 degrees is raised to the stored mesh: its worst
value plus 2 degrees (88.4), capped at 89.9. Moved, the worst face reaches
87.3 degrees at 180 degrees, a face of 82.1 degrees at rest near the edge
of the seat. The report names that face and its
position; `motion check` replays the bundle with every check passed.

One mesh lets the valve close by about 1.75 mm before a face passes the
limit (it opens 8 mm, [research/motion-node-weights.md](../../research/motion-node-weights.md)):
a whole valve lift needs several meshes, each stored at its own angle, and
the hand-over between them. Two meshes of this chamber from `kofl mesh`
(lift 8 and 7.6 mm, stored at 0 and 180 degrees) hand over at both events
to 1e-14 in rows and columns (about 297,000 overlaps each), and the bundle replays; that is a step
of `python3 tools/checks/motion_weights.py`. Choosing those angles is the
epoch planner of the next entry.

---

<a id="engine-planner"></a>
## 144. KoflCraft chooses the meshes of a valve cycle

<img src="../figures/gallery/motion-engine-planner.png" alt="Top: the valve lift over one cycle, from 8 mm at 0 degrees down to 2 mm at 180 degrees and back. Middle: a bar over the crank angle split into seven numbered epochs of 16 to 108 degrees, with a triangle above each at the angle its mesh was made: the first at 0, the others ahead of the start of their epoch. Bottom: cuts through the valve axis of three of the meshes, made at lift 8, 4.7 and 2.1 mm, each a fresh polyhedral mesh of kofl mesh with three thin wall layers around the valve head and the stem." width="100%">

The same chamber with the flat valve
([test-fixtures/engine-chamber/flat.stl](../../test-fixtures/engine-chamber/README.md)),
but no mesh is given: `motion.build` with `"case": "stl"` gets the STL,
the settings of `kofl mesh` and the valve, and plans the cycle itself.
From the folder `examples/gallery/motion/engine-planner/`, with
`flat.stl`, `flat.patches.json` and `settings.json` of the fixture beside
it:

```
kofl motion build valve-plan.json valve-plan
kofl motion check valve-plan
```

The planner moves the STL to an angle (the valve head rigid, the stem
stretched along its axis), meshes it with `kofl mesh`, moves the mesh by
its weights in steps of 2 degrees until a limit breaks, and makes the next
mesh there. Each mesh is stored ahead of the start of its epoch, by what
the last mesh lived backwards, so it serves both ways: 7 epochs from 12
meshes built (5 did not reach back far enough and were built again
nearer), 7 hand-overs, every one closed to 6e-14. Every epoch ended on
the non-orthogonality of a face on top of the wall layers at the valve
rim, raised to the stored mesh (its worst face plus 2 degrees).

Every mesh the planner made, kept or not, is in `valve-plan-plan/` with
its moved STL and `plan.json` (angle, cells, seconds, the epoch it serves
and the limit that ended it, or why it was not kept). The build took 15.7
minutes on four threads in the cloud; the hand-overs (about 75 s each)
take most of it. Stored at the start of every epoch instead
(`"placement": "start"`, the classic sequence), the same cycle needs 9
epochs from 10 meshes in 15.5 minutes: [research/motion-epoch-planner.md](../../research/motion-epoch-planner.md).

<a id="valve-closing"></a>
## 307. A valve that closes

<img src="../figures/gallery/motion-valve-closing.png" alt="Top: three cuts beside the axis near the valve seat at 0, 345 and 450 degrees. At 0 degrees the valve is closed at a lift of 0.5 mm: the cells of the port and of the gap inside the port edge are blue, the cells of the rest of the gap and of the pipe are green, and a short orange line at the port edge marks the seal between them. At 345 degrees (lift 1 mm) and 450 degrees (lift 9 mm) the valve is open and all cells are blue: one connected part. Bottom: the lift over 720 degrees, flat at 0.5 mm in the two shaded parts marked closed, 0 to 330 and 570 to 720 degrees, with a rise to 9 mm between them and grey lines where the mesh changes." width="100%">

The valve of entry 134b with the lift table over 720°, and one key more:
`"closed": {"from": 570.0, "to": 330.0}`, over the end of the cycle. In
that part the valve rests at its smallest lift, 0.5 mm, and the mesh is
cut along the edge of the port.

```
kofl motion build valve-closing.json valve-closing
kofl motion check valve-closing
```

A gap of 0.5 mm would leak. Here the 32 faces between the two sides of the
gap are cut into the walls `seat_port` and `seat_pipe`, and no face joins
the port to the pipe any more. The picture takes nothing from the index
for this: its colours are the connected parts of the mesh, found from the
faces the cells share. The gap keeps its cells, so the events at 330° and
570° hand over all 3,456 cells as they are, and no gas moves when the
valve closes or opens.

Check: 9 meshes, 9 hand-overs that close to 8.3e-15 or better; smallest
cell volume against the stored mesh 0.26, largest non-orthogonality 13.8°,
clearance 0.5 mm. The rules for the seals and regions of such a bundle are
in [motion-bundle.md, section 6a](../motion-bundle.md#6a-seals-and-regions-valves-that-close-04).
