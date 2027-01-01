# The polyhedral mesher: nonconvex STL volumes and wall layers

`kofl mesh` meshes a closed STL with the polyhedral mesher unless the
settings say otherwise ([mesh.md](mesh.md)): a polyhedral core with wall
layers on every wall, exposed at the ports. This page is the reference of
that mesher: what the settings set in it, how it builds and checks the
mesh, and what the fixtures give. The settings resolve to a partition (the
mesher's internal plan) and `settings.json` in the output holds every choice
written out.

The wall is remeshed onto the STL and the volume tetrahedralized in Rust
(the scaffold, [below](#scaffold-built-in-rust)); the core cells are the
median dual of that scaffold (`mesher.core: median_dual`, the default) or a
Voronoi diagram restricted to it and relaxed by Lloyd iterations
(`mesher.core: voronoi`). The earlier `bulk` and `layered` duct meshes and
the Gmsh scaffold went with the `generate-duct` command (maintainer,
2026-11-30).

## Generate and inspect

From the repository root, build the CLI and choose a new output directory for each run.

```sh
cargo build --locked --release -p mesh-cli
m=test-fixtures/manifold
target/release/kofl mesh $m/manifold.stl target/my-manifold --patches $m/patches.json --settings $m/settings.json --paraview --gmsh
target/release/kofl mesh test-fixtures/elbow/elbow.stl target/my-elbow --level fine --paraview
```

Without `--paraview` the output holds the solver mesh and the JSON files
only. With it, open `mesh.vtm` in ParaView for the volume and three named boundary blocks. Open `inlet.vtu` or `outlet.vtu` separately, choose **Surface With Edges**, and color by **LayerIndex**. Zero marks a core face. Positive indices count the prism layers inward from the wall. `OwnerCellId` gives the adjacent cell in `volume.vtu`. For an interior slice, open `volume.vtu` and apply **Slice**. The elbow midplane is at `z = 0.5`.

`volume.vtu` contains VTK polyhedra (type 42) and six-node prisms (type 13). To see the core faces in ParaView, slice the volume, clear **Triangulate the Slice**, and choose **Surface With Edges**. A horizontal slice at `z = 3.7` cuts through the Manifold interior. The wall surface shows the ends of the wall prisms. A second horizontal slice at `z = 40` passes through the outlet pipe.

The Gmsh file `mesh.msh` (`--gmsh`) preserves wall prisms and subdivides general polyhedra into native pyramids and tetrahedra. `ParentCellId` maps each volume element back to its zero-based cell ID in `volume.vtu`. Physical groups 1, 2, 3 and 4 are inlet, outlet, walls and fluid. The JSON report records source and configuration digests, cell counts, measured volume, patch coverage and per-layer wall-normal thickness ranges.

For MCP, place the STL and its patch map (and a settings file) in the server's authorized directory and call `mesh.build` with their filenames (`geometry`, `patches`, `settings`) and a new output directory name (`output`). The same Rust engine serves the CLI and MCP. The MCP default is 5,000,000 source facets and four layers; a larger input asks for approval.

## From a bare STL

A closed STL with two pipe ends needs no hand-written port file or settings. `patch.detect_ports` finds the planar end caps and writes a patch map with `walls`, `inlet` and `outlet`; `kofl mesh` reads it with `--patches` (or finds it as `<name>.patches.json` beside the STL) and sizes the mesh from the smaller port, so the cap facets may lie anywhere in the STL.

```sh
cargo build --locked --release -p mesh-cli
mkdir -p target/bare && cp test-fixtures/manifold/manifold.stl target/bare/
cd target/bare
echo '{"surface": "manifold.stl", "output": "ports.json"}' > detect.json
../release/kofl call patch.detect_ports --input detect.json
../release/kofl mesh manifold.stl mesh --patches ports.json
```

**Detection.** The surface is split into coplanar regions by a flood fill from each seed facet to neighbours whose normal is within `planar_angle_deg` (default 1°) of the seed's and whose corners lie on the seed's plane (to 1e-5 of the longest extent); comparing with the seed keeps a finely tessellated cylinder from creeping into one region. A region whose rim is one connected loop (a disc) is a candidate. Its score is the isoperimetric quotient 4πA/P² (1 for a circle, 0.785 for a square) times the share of rim edges where the wall turns away from the cap at 60° to 120°, as at the flat end of a pipe. The result lists the best `candidates` (default 8) with facets, area, centre, normal, equivalent radius, circularity, rim angles and score, and `margin`, the lead of the weaker picked cap over the third candidate. The two best are inlet and outlet; which is which is a guess, so check the centres and pass `inlet` and `outlet` (candidate ids) to swap them or pick others. Any `patch.*` tool can edit the map afterwards; `kofl mesh` takes any map in which every patch has a role: walls, inlets, outlets and symmetry planes ([several openings and symmetry](#several-openings-and-symmetry-planes)).

**Sizes.** Every length the settings leave open is a fixed fraction of the smallest opening's equivalent radius r, the fractions of the Manifold fixture (r = 25): chord tolerance r/500, wall sizes r/38.5 to r/4.17, rim size r/29.4, spacing rate 0.4, first layer r/312.5 with growth 1.4 and three layers, a wall deviation limit of 1.5 times the tolerance and a geometry error limit of 0.2% ([mesh.md](mesh.md#where-the-sizes-come-from)). These are the fractions of `size.level: fine`; `coarse` (the default) doubles every length and `medium` multiplies them by sqrt(2); a wall that then misses the geometry error limit is remeshed with the tolerance divided by sqrt(2), at most twice ([mesh.md](mesh.md#where-the-sizes-come-from)). `size.*`, `layers.*` and `advanced.*` set any of them; the `settings.json` of a run lists them all.

Two rules keep thin parts meshable ([note](../research/thin-gaps.md)). The chord tolerance is never below 1.25 times the STL's own facet error (the 99th percentile of β·w/8 over the smooth wall edges, with β the turn between two facets and w their width): a wall cannot follow the STL more closely than the STL follows its shape. And `advanced.thickness` sizes the wall from the local thickness of gaps and thin walls, one edge across (`across`), down to r/154 (`min_size`). Set `KOFL_TRACE=1` to see the remesh rounds, the smallest gap and wall found, the recovery passes, the layer squeezing and the wall-clock seconds of each stage (scaffold, core and checks, export) on standard error.

On the Manifold surface the two best candidates are exactly the port caps of its hand-made port file. Run `cargo test --release --locked -p mesh-engine --test ports`.

## From a MurmelCraft surface file

MurmelCraft opens an STL, lets you pick the boundary patches and their roles, and saves them in its surface file (`.vtkhdf`, VTKHDF PolyData; [format](https://github.com/chiefenne/MurmelCraft/blob/main/docs/surface-file.md)). KoflCraft takes that one file wherever it takes an STL and a patch map: `kofl mesh` and every `patch.*` tool without `patches`.

```sh
kofl mesh part.vtkhdf mesh
```

The surface file's facets, in the STL's order, are welded as the STL reader welds them, so the shell is the one the STL gives and a mesh from the surface file equals the mesh from its STL and the same patches. The patch names, roles and source names come from the file. The geometry is named by the STL's SHA-256 that the file records (`stl_sha256`), so a patch map made for it stays valid when you edit the patches in MurmelCraft and save again; a file without it is named by the SHA-256 of its points and facets. A `patch.*` tool given a surface file writes a patch map beside it (pass it as `patches` from then on). KoflCraft reads the file with its own HDF5 reader, written from the HDF5 specification ([reader](../crates/mesh-io/src/hdf5_read.rs)), and refuses a damaged, truncated or foreign file (no `murmelcraft_surface` attribute, another major version, other cells than triangles) with a message that says how to save it again. The fixture [T-junction half model](../test-fixtures/tjunction/README.md) holds a file MurmelCraft wrote. Run `cargo test --release --locked -p mesh-engine --test surface_file`.

## Flush openings and named walls

A patch map may name any number of wall patches, and at most one inlet and one outlet that contract as caps; more openings and symmetry planes take no layers ([below](#several-openings-and-symmetry-planes)). Every patch keeps its name and role through the mesh: in the report (`patches`: id, name, role, layered, STL area, mesh area), in the Gmsh physical groups of `mesh.msh` and in the FoehnCraft hand-off. The remesher keeps the borders between patches as feature lines, so no wall triangle crosses one, and sizes flush borders like port rims (`rim_size`).

An inlet or outlet whose rim turns by less than the feature angle (30°) everywhere sits flush in its wall, like a burner disc in a furnace wall. It cannot contract in its plane as a pipe-end cap does, so it grows wall layers like the walls around it; its faces are the wall faces of layer prisms, and its name and role stay. A duct may then have no cap at all. `inlet.vtu`, `outlet.vtu` and `walls.vtu` hold the two caps and the first wall patch; the Gmsh groups and the FoehnCraft hand-off hold every patch. `kofl mesh` sizes from the smallest inlet or outlet, flush or not.

The [furnace fixture](../test-fixtures/furnace/README.md) is FoehnCraft's gallery furnace (example 259) with one tube: a burner disc and an outlet flush with their walls, and the patches `walls`, `front`, `tubes`, `sides`, `burner` and `outlet`; its settings list `sides` under `layers.none_on`. Run `cargo test --release --locked -p mesh-cli --test workflow flush_openings`. With all seven tubes, 5 layers (first 2 mm, growth 1.2), wall sizes 0.042 to 0.125 m and rims of 0.03 m it has 640,528 cells (619,260 prisms) and passes the solver rules; FoehnCraft reads it as valid with a maximum non-orthogonality of 85.2°. At 0.12 m six core cells fail where a tube meets a side wall; the median dual core is fragile there.

## Layers in corners

Along a concave edge the layers of the two walls meet on the mitre. The wall points beside the edge turn towards it, less and less over about 1.5 layer stacks, so that thick layers do not run into the mitre and keep their height; everywhere else a layer grows along the exact wall normal. Where an opposite wall is near (within 45 degrees of facing it), the layers of each wall take 30 % of the gap, or half the gap less one cell where that is more; along the wall their height changes by at most 0.3 per unit length. FoehnCraft's layers on immersed bodies are to use the same rule, from the shared crate `mesh-layers` ([note](../research/shared-gap-rules.md)). The report says what came out under `layer_growth`: the `method`, how many wall points are `squeezed` below the asked height, the mean and least share of the height that was kept, and how skewed the faces between layer cells are (`beside` each other and `over` each other, in degrees). `{"advanced": {"plain_layer_growth": true}}` grows the layers along the wall normals and mitres only, as up to version 1.1.0. Measurements: [research note](../research/smooth-layer-growth.md).

Where a stack is squeezed, every layer gets thinner by the same share, the first cell at the wall too. With `{"layers": {"keep_first": 1}}` the first layer keeps its height (with 2 the first two, and so on) and the layers outside take the loss: their heights move towards the height of the last kept layer, all by the same part, and only a stack lower than one of equal outer layers shrinks as a whole again. The stack itself is as high as without the setting. The report has `kept_first`, `first_thinner` (wall points whose first cell is thinner than asked all the same) and `least_first_share` under `layer_growth`. On the square tee with six layers the first cell stays whole at 258 of the 289 squeezed wall points, and 20 faces between layer cells are above 70 degrees instead of 14; on the furnace with eight thick layers it is 726 of 1,039 points and 55 faces instead of 115 ([note](../research/first-layer-height.md)). The rule lives in the crate `mesh-layers`, which FoehnCraft is to share, so that a stack of the same settings has the same heights in both programs.

## Walls without layers

The settings may list wall patches that grow no layers: `{"layers": {"none_on": ["sides"]}}`. Each connected piece of such a patch must be planar. Where a layered wall meets it, the layers of that wall run straight into it instead of mitring with its own layers: their side faces lie in its plane and belong to it, and its own facets slide in its plane to make room, as an inlet cap contracts (a harmonic in-plane offset, pinned on borders to other patches without layers, so no patch changes its area). On the furnace, tube layers that end on the side walls show at the wall as rings around each tube. A flush opening inside a wall without layers grows none either. The report marks these patches `"layered": false`. Two patches without layers may meet only in one plane, and not at an inlet or outlet cap. Median dual core only.

## Several openings and symmetry planes

A duct may have any number of inlets and outlets and symmetry planes (role `symmetry`, as MurmelCraft sets it). Each one keeps its name and role through the report, the Gmsh groups and the FoehnCraft hand-off. A symmetry plane never grows layers: the wall layers end flush on it, as on a [wall without layers](#walls-without-layers). When the map has a symmetry plane or more than one inlet or outlet, `kofl mesh` meshes every inlet and outlet the same way: its faces are the plane's own faces and the wall layers run straight into it (the settings.json it writes lists them under `layers.none_on`). The mesh is sized from the smallest opening and counts a half opening on a symmetry plane as the whole one (its area times 2 per plane it touches).

```sh
cargo build --locked --release -p mesh-cli
target/release/kofl mesh test-fixtures/tjunction/tjunction.vtkhdf target/tjunction
```

The surface file carries the patches and their roles, so no patch map is needed.

**Opening layers.** An opening without wall layers would start with core cells cut by the opening. Instead each one gets a slab of layers along the flow (`layers.openings`: 3 layers by default, the first at the core cells and as high as they are long, growing by 1.2 towards the opening; `count` 0 turns them off, `patches` gives single openings their own; [examples](mesh.md#layers-at-the-openings)). KoflCraft solves one harmonic potential per opening on a scaffold of the full domain (0 at that opening, 1 at the others, no flux through walls and symmetry planes), cuts the domain at the level whose mean distance from the opening is the slab height, meshes the cut domain with the wall layers sliding on the cut, and extrudes the slab back out along the potential's field lines, with the end points on the STL. The report lists each slab under `opening_slabs` (level, thickness minimum, mean and maximum and their ratio, cells) and says why an opening kept none (a slab thicker than twice its thinnest part, or a single opening without a second one for the potential). Opening layers do not combine with `layers.yield_on`, shells, zones or the hex core yet: where one of these is set, they are left off and the report says so under `notes`; when the settings ask for both, the build is refused before it starts. A curved far-field opening (a dome) still fails at the corner where the dome meets a wall.

The [T-junction half model](../test-fixtures/tjunction/README.md) has `walls`, `symmetry`, `main_inlet`, `outlet` and `branch_inlet`. At the default level (coarse) it has 41,606 cells with 3 wall layers and 3 opening layers and builds in about 47 s (31,272 cells in 15 s with `"openings": {"count": 0}`). The symmetry plane keeps its STL area exactly, the openings to 1e-5, the first layer holds its 0.0016 everywhere, and each slab is uniform to 0.3 %. Run `cargo test --release --locked -p mesh-cli --test workflow tjunction`.

## Walls whose layers yield

`{"layers": {"yield_on": ["sides"]}}` keeps the layers of a planar wall and lets every wall that crosses it win: their layers run straight through its layers down to it, with no mitre. KoflCraft builds the duct with the yielding plane moved into the fluid by the total layer height, as a wall without layers, so the crossing walls' layers end on the moved plane. Vertices in a band of four layer heights in front of the plane move with it on a linear ramp, and the walls there stand at a right angle on it, so they slide in their own planes and the domain keeps its shape. Each face on the moved plane is then extruded back to the real wall through the layer heights (first layer at the wall): under a core cell this is the wall's own layer stack, and under a crossing wall's layer column it is a block of (crossing layer × yielding layer) hexahedra, so on the furnace each tube is ringed by such blocks at the side walls. The result is checked again against the full domain (areas, volume, solver rules). Flush openings in a yielding wall yield with it. Limits: median dual core only; each connected piece planar; walls within four layer heights of it at a right angle (about 6° slack for the chord facets of a triangulated tube); two yielding walls must not meet; a patch can't be under both `none_on` and `yield_on`.

## Hex core (opt-in)

`{"mesher": {"core": "hex_core"}}` fills the bulk with the cubes of a 2:1 balanced octree, sized from the scaffold spacing, and keeps them one cube edge plus the layer stack away from the wall. The median dual fills the gap between the wall layers and the cubes; each dual cell meets a cube in its own triangles on the cube side, and a cube next to smaller cubes has a face per small neighbour (hanging nodes, accepted by FoehnCraft). Optional `{"advanced": {"hex_core": {"size_factor": 1.0, "margin": 1.0}}}`: cube edge over the local spacing, and the gap in cube edges. The report's `scaffold.build.hex_core` lists the cubes per size. On the furnace at an interior size of 0.0625 it builds in 26 s instead of 42 s with 7% fewer faces but 3% more cells than the median dual, so it is not yet a choice of the region menu ([note and benchmark](../research/hex-core.md)). Median dual join only; no `layers.yield_on`. Run `cargo test --release --locked -p mesh-cli --test workflow hex_core`.

## Fixture results

Measured when these sections were written, with the fixture partitions of
before `kofl mesh`; `test-fixtures/manifold/settings.json` resolves to the
Manifold partition, and the [regression
ladder](../tests/ladder/ladder.toml) builds it with `kofl mesh` today
(138,115 cells).

| Case | Core tetrahedra | Core polyhedra | Wall prisms | Fluid volume | Inlet / outlet area |
|---|---:|---:|---:|---:|---:|
| 90° elbow | 0 | 1,004 | 0 | 5 | 1 / 1 |
| Manifold | 0 | 95,938 | 133,677 | 5,289,218.285507 | 1,963.240067 / 1,963.240102 |

The elbow consists of five unit cubes arranged in an L. Its two external openings are perpendicular. Inlet and outlet roles follow the supplied fixture convention. [Manifold settings](../test-fixtures/manifold/settings.json) · [Manifold patch map](../test-fixtures/manifold/patches.json)

Manifold uses layer increments of 0.08, 0.112 and 0.1568 model units. Its polyhedral mesh retains the original two 240-edge port outlines and both port areas to roundoff. Its wall is remeshed onto the STL to a chord tolerance of 0.05 model units (56,606 wall triangles): the largest sampled distance between the wall and the STL is 0.050 in both directions, reported as `scaffold.wall_deviation` and bounded by `max_wall_deviation`. The earlier Gmsh scaffold was 0.54 off ([note](../research/m4-rust-scaffold.md)). The fitted fluid volume is 0.028% smaller than the STL volume (Gmsh scaffold: 0.183%). Wall-normal advances in the first layer range from 0.0800 to 0.0836 units. Manifold joins its layers with wall columns, the default. On its curved walls and at its reentrant edges the core has one conforming seed per wall triangle (45,752 seeds for 56,606 wall triangles), so the core cell over such a triangle meets the wall in exactly that triangle, and 44,559 triangles keep their native prisms. The wall remesher ends with Delaunay flips, so the scaffold needs no recovery points on Manifold. Flat walls and sharp convex corners have no seeds; columns below 5% of their wall triangle join a neighbour in their plane ([note](../research/m4-wall-columns.md)). The mesher's own check finds 229,615 cells, no inverted face and a smallest cell of 5.6e-3. Before the Delaunay wall flips FoehnCraft read it as valid with 239,347 cells, maximum non-orthogonality 74.5° with 3 faces above 70°, skewness 1.44, largest volume ratio 1,882 and smallest cell 1.1e-3. With `"wall_join": "split_cap"` it has 224,028 cells, 89.1°, 1,931 faces above 70° and volume ratio 285. A build takes about 2 minutes.

The polyhedra count includes the wall-layer columns under the core cells (795 layer cells on the elbow, 24,186 on Manifold). The core itself has 209 cells on the elbow and 71,752 on Manifold. The previous radial core spanned up to 255.6 units in a single cell, measured by the diagonal of its axis-aligned bounding box. The distributed core stays below 25 units. On Manifold the Voronoi core's median sphericity is 0.744, its fifth percentile is 0.645 and its minimum is 0.558 (0.353 before the Delaunay wall flips) (median dual: 0.833, 0.695 and 0.344); two thirds of the core cells are the low cells of the wall seeds. Sphericity equals the surface area of a sphere of equal volume divided by the actual cell area. FoehnCraft measures a maximum non-orthogonality of 56.6° on the elbow and 74.5° on Manifold, with 0 and 3 faces above 70° (split cap: 85.9° and 89.1°, 44 and 1,931; median dual: 87.0° and 89.6°). [Design note and benchmark](../research/m4-voronoi-core.md) · [Wall columns](../research/m4-wall-columns.md) Flow accuracy remains untested.

## Scaffold built in Rust

The scaffold is made from the STL and needs no Gmsh. The wall facets (not the port caps, which are kept as they are) are remeshed onto the STL by split, collapse, flip, tangential smoothing and projection (Botsch & Kobbelt 2004), with target lengths from the curvature so that a facet stays within `advanced.tolerance` of the STL (Dunyach et al. 2013), between `size.min` and `size.max`, `advanced.rim_size` at the port rims and graded by `advanced.rate`. Edges sharper than `advanced.feature_angle` (default 30°) stay as feature lines, and their sharp turns and meetings stay as corners. A corner on a stub of its line, closer to the next corner than a quarter of the target size, is released when moving it onto that corner shifts the line by less than `advanced.tolerance`: tessellations leave such stubs where two pipes meet (2.4e-4 against a 0.013 target on the T-junction), and two fixed corners that close keep a sliver edge on which the layers shrink. The report counts them (`released_corners`). Facets still farther than the tolerance are split until they are not. The volume is then a Delaunay tetrahedralization with exact predicates, the wall recovered by midpoint splits on it, refined at circumcentres to the spacing grown from the wall, and cleaned of sliver tetrahedra by edge removal.

```json
{"size": {"min": 0.65, "max": 6.0},
 "layers": {"count": 3, "first_height": 0.08, "growth": 1.4},
 "advanced": {"tolerance": 0.05, "rate": 0.4, "rim_size": 0.85,
              "max_relative_geometry_error": 0.002, "max_wall_deviation": 0.06}}
```

The report's `scaffold` object names the source (`rust_remesh_delaunay_v1`), the build statistics and the measured `wall_deviation` both ways; `advanced.max_wall_deviation` fails the run when either exceeds it. [Design note and benchmark](../research/m4-rust-scaffold.md) · [Remesher](../crates/mesh-algorithms/src/remesh.rs) · [Tetrahedralization](../crates/mesh-algorithms/src/scaffold.rs)

## Local sizes: datum objects and coordinate regions

`size.sources` refines the mesh where you say, without touching the rest (GRD-02, GRD-03). A **datum object** (`kind: datum`: point, segment, plane, box, slab, sphere, cylinder or cone) holds `size` within `distance` of it and grows away from it at the build's `advanced.rate`; a **coordinate region** (`kind: region`: box, slab or cylinder) holds `size` inside it. Shapes may be given in a named frame (`size.frames`). Both the wall remesh and the interior refinement follow the smaller of their own size and the grading, so a datum that touches the wall refines the wall there too. The fields are described in [m2-stl](m2-stl.md#size-sources); the wall sizes itself (chord tolerance, `thickness`).

The simplest way is the grading tools, which read a settings file (or
none) and write a new one:

```sh
echo '{"settings": "mesh/settings.json", "output": "graded.json",
       "source": {"kind": "datum", "name": "probe", "size": 0.25, "distance": 1,
                  "shape": {"type": "sphere", "centre": [0, 0, 12], "radius": 1}}}' > add.json
kofl call grading.add --input add.json          # grading.list, grading.remove by name
kofl mesh pipe.stl mesh-graded --settings graded.json
```

The build report has a `grading` object: for each source, the core cells (no prisms) whose centroid lies in its zone where it sets the size, and their achieved cbrt(volume) quantiles, next to the median of all other core cells. On a round pipe (r = 5) a sphere datum of size 0.25 gives cells of median 0.27 and a box region of size 0.3 gives 0.33, against 0.52 elsewhere ([test](../crates/mesh-engine/tests/grading_duct.rs)). Sizes are cell sizes: the median cbrt(volume) of the cells in a zone lands within about 15 % of `size`.

## Thin shells: baffles and plates

A baffle, plate or fin of zero thickness inside the fluid is a `shells` entry in the settings: a name and a planar convex polygon (SHL-01 to SHL-03). The polygon may reach past the wall: only its part inside the fluid is meshed, and where it leaves the fluid it ends on the wall. Where it stays inside the fluid it has a free edge.

```json
{"shells": [
  {"name": "baffle", "polygon": [[-9, -9, 24.3], [0.7, -9, 24.3], [0.7, 9, 24.3], [-9, 9, 24.3]]},
  {"name": "plate",  "polygon": [[-2, -1.5, 11], [2, -1.5, 11.8], [2, 1.5, 11.8], [-2, 1.5, 11]]}
]}
```

An agent adds them with `shell.add` (name, polygon, optional `size` and `edge_size`), checks them with `shell.list` (give the STL as `geometry` to see the default sizes) and drops one with `shell.remove`; each reads a settings file (`shell.add` also none) and writes a new one for `kofl mesh --settings`, so nobody edits JSON by hand ([tools](tools.md)).

Each shell has its own cell size: by default the build's `max_size` or an eighth of the shell's narrow width inside the STL's box, whichever is smaller (about eight cells across), and half of that along its free edges, where the flow separates. Both go into the build's size field, so the wall is remeshed finer along the shell's line and the tetrahedra grade away from the shell at the build's rate. The shell is graded from the edges of its line on the wall too: a polygonal wall keeps every kink on that line, and a line edge far shorter than its neighbours asks for short pieces of the free edge beside it. Where a refinement point would crowd the boundary, the boundary edge is split instead (Ruppert 1995): free-edge pieces as often as the size asks, wall-line edges once, with their wall triangles bisected.

Each shell becomes two wall patches, `<name>` on the side its normal points to and `<name>_back` on the other, with one owner cell per face, so the solver sees two walls back to back. On the default median-dual core the shell goes into the scaffold before the cells are built: the wall is cut along the shell, the shell is triangulated at the local cell size (2D constrained Delaunay with refinement), its triangles are recovered in the tetrahedra and the scaffold is split into two sides there. The wall layers run into the shell and stop at its free edges; the shell itself has no layers yet (SHL-04). On the Voronoi core the finished cells are cut by the shell instead, which needs convex cells.

The build report has a `shells` list: per shell the two patches, the polygon area, the area of each side and its face count, the free-edge length, the length of the line along the wall, the sizes and where they came from, and the achieved shell edge lengths and splits. A half baffle and a plate in a round pipe give both sides of equal area, the plate's area equals its polygon and no cell fails the solver rules; with the default sizes the 4 x 3 plate has 390 triangles (12 at the interior size) with angles above 35 degrees, and the baffle's smallest angle is 15.4 degrees (4.5 before) ([test](../crates/mesh-engine/tests/shell_duct.rs)). For now a shell may meet walls only: a shell over an inlet or outlet cap, two shells that touch and a shell lying in a wall facet are refused with the shell's name. [Shell surface](../crates/mesh-algorithms/src/shell_surface.rs) · [Planar Delaunay](../crates/mesh-algorithms/src/planar.rs) · [Crack](../crates/mesh-algorithms/src/duct/volume_dual.rs)

## Construction and checks

- The importer verifies the source hash against the patch map, reads the closed shell and checks that the facet ranges partition it exactly once. The backend detects intersections using a bounding-volume tree and triangle contact tests.
- Rust offsets the wall and extends its displacement through interior points by inverse-squared edge-length weighting. Every deformed tetrahedron must retain positive orientation. Edge midpoints, face centroids and tetrahedron centroids define a quadrilateral between each pair of adjacent vertex cells inside each tetrahedron. The quadrilateral lies in the plane where the two barycentric coordinates are equal. The checker compares every cell's signed shell volume with one quarter of the sum of its incident tetrahedron volumes. At a reentrant wall edge a wall vertex's dual cell is L-shaped and its centroid falls behind the wall planes, so the faces to the wall prisms there would have S·d ≤ 0; such a cell is split along scaffold faces through the vertex into one part per wall plane (10 cells on the elbow, 3 on Manifold). [Note](../research/m4-reentrant-dual-split.md) A cell that would be tangled as exported, two of its faces passing through each other (where two pieces of a face between the same two cells meet at a sharp angle, on top of the wall layers at a convex wall edge), breaks the solver rules too and is split into parts along scaffold faces until none is left (CORE-09; 79 such cells on an engine chamber of 33,652 cells cost 1.2% more cells). [Note](../research/tangled-cells.md) Each coarse wall prism splits into six subprisms whose end triangles match the dual shell exactly. The subprisms of one layer around one wall vertex then become one polygon prism (BL-11), one per sector of the vertex's wall triangles that lie on one patch and turn by less than 30° from their neighbour, so each layer column stands on the dual polygon of its wall vertex, as in production dual meshers; the subprisms stay the cell's exact prism decomposition (the Gmsh file writes them as prisms). The wall triangles stay as they are, so the wall area matches the STL exactly. Where the wall bends so much across the polygon that the cell centre falls behind some of its wall triangles (a curved wall under a thin first layer), the polygon prism would fail the solver rules as exported: such a column, found from the centre of its first-layer prism, starts as the prisms of each wall-triangle corner (two subprisms each, whose faces keep the wall vertex). A polygon prism that still fails as exported splits its whole column the same way, and a corner prism that fails into its two subprisms. On Manifold this gives about 138,000 cells instead of about 1.08 million. [Volume dual construction](../crates/mesh-algorithms/src/duct/volume_dual.rs)
- Voronoi core (`volume_clipped_voronoi_cvt_v1`, `mesher.core: voronoi`): each scaffold tetrahedron is clipped by the bisector planes of its nearest sites, with the security-radius stop of ALG-04. The sites move ten times to the density-weighted centroids of their cells (Lloyd). The density follows the scaffold spacing. In the final diagram every vertex is named by the scaffold nodes and sites that define it; its coordinates follow from the name, and its side of a further bisector is the exact sign of a determinant of squared distances (filtered, then expansion arithmetic), so neighbouring tetrahedra and both cells of a face agree about thin pieces, and all points are welded once, globally ([note](../research/voronoi-symbolic.md)). A site's pieces are joined into star-shaped cells. A cell that wraps a reentrant wall edge has its site replaced by a pair mirrored across the plane that halves the wall angle, and the diagram is rebuilt. The core cells cut the innermost wall surface into one polygon per core cell and wall triangle. Each polygon is extruded through the layers at fixed barycentric coordinates, so it splits the coarse wall wedges exactly. A polygon need not be convex; it is triangulated by ear clipping for the layer check. The polygons of one core cell over triangles that are coplanar on every layer surface merge into one column, so on a flat wall each core cell sits on one layer cell per layer. On curved walls each polygon stays its own column, because FoehnCraft fans a bent face about its node average. So that these polygons are whole wall triangles and not slivers, the wall triangles at edges where columns end (curved walls, reentrant edges; not sharp convex corners) each get a fixed site on the balls of their three corners (conforming wall seeds, after VoroCrust), the other sites keep out of the balls, and a column below 5% of its wall triangle joins a neighbour in its plane. Every layer cell is checked through its sub-wedges' Jacobians and volumes. `{"advanced": {"wall_join": "split_cap"}}` keeps the earlier join, where the innermost wedge shared by several core cells became one polyhedron with a split wall face. [Wall columns](../crates/mesh-algorithms/src/duct/columns.rs) · [Note](../research/m4-wall-columns.md) The median-dual bullet above applies with `mesher.core: median_dual`, the default. [Voronoi core](../crates/mesh-algorithms/src/duct/voronoi_core.rs) · [Note](../research/m4-voronoi-core.md)
- Wall nodes advance along directions derived from angle-weighted incident triangle normals. At sharp edges, the algorithm offsets the distinct wall planes together. Each planar port contracts about its rim center in its own plane. This preserves its original triangulation. The strips between adjacent port rims carry the same physical patch as the core opening.
- Every layer front is checked for self-intersection. For each prism the Jacobian determinant is affine across a triangle at fixed height and quadratic along each vertical edge. Checking the three edge minima over the full height detects interior inversions. Integrating these quadratics gives the prism volume. Strict mode rejects collisions, invalid kernel clearance and nonpositive elements. [Dyedov et al., prismatic boundary layers and Jacobian validity](https://pmc.ncbi.nlm.nih.gov/articles/PMC2745959/)
- The checker independently pairs opposite internal face cycles, matches the owner and winding of every boundary face, and verifies volumes and all three patch areas against the meshed shell to relative tolerance `1e-9`. For a remeshed scaffold, the report gives both the original and fitted volume and patch areas. The fixture regression also checks achieved normal thickness and that every layer reaches both ports. Run `cargo test --release --locked -p mesh-cli nonconvex_ -- --include-ignored` (the Manifold case is ignored in the fast run). [Mesher and checks](../crates/mesh-algorithms/src/duct/mod.rs)
