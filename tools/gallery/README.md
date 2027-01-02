# Gallery pictures

The pictures of [docs/gallery](../../docs/gallery.md) are KoflCraft meshes
pictured by [MurmelCraft](https://github.com/chiefenne/MurmelCraft)'s
headless `export.image`, made again by one script per gallery page.

1. `cargo build --release -p mesh-cli` here, and in a MurmelCraft checkout
   `cargo build --release -p murmel-cli` (with `display.explode`, MurmelCraft
   PR #124 or later).
2. A Vulkan driver for the offscreen render (`apt install
   mesa-vulkan-drivers` gives lavapipe) and Python 3 with Pillow.
3. `MURMEL=/path/to/murmel python3 tools/gallery/block_gallery.py target/release/kofl target/gallery [entry ...]`

[block_gallery.py](block_gallery.py) copies each entry's inputs from
`examples/gallery/block/<entry>/` into the work folder, runs the
commands the gallery page lists (`CALLS`: `kofl call` for the topology
tools, `kofl mesh TOPOLOGY.json OUT --settings settings.json --paraview`
for the grids, the block algorithm coming from the entry's settings
file), then for each shot
(`SHOTS`) writes a `murmel run --script` file (open `volume.vtu`, colour
by `BlockId`, explode, camera, `export.image` 1600 x 1000 at scale 2,
light theme) and puts the shots of an entry side by side into
`docs/figures/gallery/<figure>.jpg` (800 pixels wide each, JPEG quality
88). Each run's tool results and build reports are in
`<work>/<entry>/results.json`; the numbers on the gallery page come from
them.

[poly_gallery.py](poly_gallery.py) makes the page
[Polyhedral and layered meshes](../../docs/gallery/polyhedral.md) the same
way: `MURMEL=/path/to/murmel python3 tools/gallery/poly_gallery.py target/release/kofl target/gallery [entry ...]`.
Each entry (`SCRIPTS`) is the command block printed on the page, run by
bash in the work folder, which links `test-fixtures/` and `examples/`
and collects the outputs in `out/` (every mesh but M1 is a `kofl mesh`
run with `--handoff vtu`); the shots (`SHOTS`) open the meshes'
`foehncraft.vtu`, colour by patch or cell type and cut them with clip
planes. The seven-tube furnace needs `pip install gmsh numpy` (and, on a
bare Linux, `libglu1-mesa`). `RENDER_ONLY=1` renders from the outputs of
an earlier run without meshing again.

[feature_gallery.py](feature_gallery.py) makes the pages
[2D parts](../../docs/gallery/2d.md),
[Proposed blocks](../../docs/gallery/proposed-blocks.md),
[Blocking by hand](../../docs/gallery/blocking-by-hand.md),
[STEP assemblies and flow spaces](../../docs/gallery/assemblies.md) and
[Porous structures](../../docs/gallery/porous.md), the entries 257, 302, 362
and 376 of the polyhedral page, the cards at the top of
[the gallery](../../docs/gallery.md) and six squares of the README:
`MURMEL=/path/to/murmel CHROME=/path/to/chromium python3 tools/gallery/feature_gallery.py target/release/kofl target/gallery [entry ...]`.
It works like poly_gallery.py. Pictures that `kofl` draws itself (`mesh.svg`,
`blocks.svg`) are turned into pixels by Chromium. The pictures of
MurmelCraft's Blocking editor come from a MurmelCraft checkout
(`MURMELCRAFT`, default beside this one); `hand_flat_view.jpg` is two
screenshots of its window and is not made by the script.
`RENDER_ONLY=1` renders without meshing, `RUN_ONLY=1` meshes without
rendering. All entries take about six minutes on four cores; the heat
exchanger is the longest with two and a half.

[all_examples.py](all_examples.py) copies the entries of all pages in
`docs/gallery/` onto [docs/gallery.md](../../docs/gallery.md), so that they can
be read in one scroll. Change an entry on its own page, then run
`python3 tools/gallery/all_examples.py` (`--check` says whether it is needed).

[app_gallery.py](app_gallery.py) makes the pictures of the
[Application gallery](../../docs/applications.md): `MURMEL=/path/to/murmel python3 tools/gallery/app_gallery.py target/release/kofl target/gallery [heat-exchanger|furnace-7|airfoil]`.
It reuses the machinery of the two scripts above and writes to
`docs/figures/applications/`. The heat exchanger needs `pip install gmsh`
(its STEP file is read by Gmsh, not by KoflCraft), the furnace gmsh and numpy.

[motion_gallery.py](motion_gallery.py) makes the page
[Motion bundles](../../docs/gallery/motion.md) and needs no MurmelCraft:
`python3 tools/gallery/motion_gallery.py target/release/kofl target/gallery [cylinder-piston|valve-in-pipe|cylinder-alternate|elbow-handover|engine-chamber-valve|engine-planner]`
(Python 3 with `pip install numpy matplotlib h5py`). It copies the
configurations of `examples/gallery/motion/<entry>/` into the work folder,
runs `kofl motion build` and `kofl motion check` on each, keeps the two
results of every bundle in `<work>/motion/<entry>/results.json`, and draws
one figure per entry with matplotlib from the files of the bundles alone:
the cut through the axis of two meshes of the cycle, coloured by the
weight of the moving body, and three curves over the cycle (the motion
law, the cell count per mesh with the events, the smallest volume ratio of
the certificate against its limit). The script evaluates the motion law
itself and stops when it differs from the check values of the bundle; when
a mesh file lacks the weight array, it lists the point arrays the file
holds.
The entries `cylinder-alternate` and `elbow-handover` (the hand-over
between two meshes that share no cell) are drawn another way: both meshes
are cut by a plane cell by cell, a smooth field is put on the old mesh and
taken to the new one with the overlap volumes and centroids of the
transfer file (the second-order formula of
[motion-bundle.md](../../docs/motion-bundle.md), section 6, evaluated by
the script), and the lower panels show the old cells per new cell, the
closure measures against their limit and the values after the hand-over
against the field itself. `elbow-handover` has no input folder: it meshes
`test-fixtures/elbow/elbow.stl` twice with `kofl mesh` and runs
`kofl motion transfer --back`; its numbers are in
`<work>/motion/<entry>/handover.json`.
The entry `engine-chamber-valve` meshes
`test-fixtures/engine-chamber/chamber.stl` with `kofl mesh`, builds a
bundle from that mesh file (`"case": "mesh"`) and draws the cut through
the valve axis coloured by the node weight, the valve stored and moved by
its weights at 180 degrees, and the worst face of the certificate over the
cycle against the raised and the asked limit.
The entry `engine-planner` copies `flat.stl`, its patch map and
`settings.json` of `test-fixtures/engine-chamber/` into its folder, lets
`motion.build` plan a valve cycle from the STL (`"case": "stl"`, about 15
minutes) and draws the valve lift, the epochs with the angle of each mesh,
and the cut of three of the meshes at the valve. The pictures of these two
entries stay in the work folder; the gallery page does not show them.

[finned_pipe_gallery.py](finned_pipe_gallery.py) draws the mesh and the
temperature of the finned pipe (gallery 242) from FoehnCraft's result:
`python3 tools/gallery/finned_pipe_gallery.py result/fields.vtkhdf`
(PyVista, h5py, matplotlib and Pillow; no MurmelCraft). It does not run
the solver: recipe 242 does.
