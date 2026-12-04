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

The entries carry the temporary numbers KE0 and KE0b (the stage of the
engine plan) until the pull request of this feature gives them its
number.

| # | Example | Body and law | Meshes, cells |
|---|---|---|---|
| KE0 | [A cylinder with a piston](#cylinder-piston) | piston, crank-slider | 1 mesh, 1,560; with layers 10 meshes, 312 to 2,808 |
| KE0b | [A valve in a pipe](#valve-in-pipe) | valve, lift table | 1 mesh, 3,776; with layers 7 meshes, 3,456 to 4,416 |

Every bundle below was replayed by `kofl motion check` from its files:
all digests, the motion law against its check values, the weights of
every patch, every certificate row and expected volume computed again,
and the closure of every hand-over.

---

<a id="cylinder-piston"></a>
## KE0. A cylinder with a piston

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
## KE0b. A valve in a pipe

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

What these bundles are for: FoehnCraft's reader of motion bundles and its
hand-over between meshes are tested on them. They are method tests, not
engine geometry, and no flow has been computed on them yet.
