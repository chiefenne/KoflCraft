# Changelog

## Unreleased

Nothing yet.

## Summary

| Version | Milestone | Highlights |
|---|---|---|
| 1.2.0 (2026-12-31) | 2D mesher started (M2D), better openings | Layers at the inlets and outlets start at the polyhedra with one layer cell per polyhedron, grow towards the opening and can be set for each opening; wall layers keep their height in corners; `kofl` prints short text in place of JSON and refuses an existing output folder at once; a first 2D mesher for thin parts: triangles or quads only on blocks you can look at and change by hand. |
| 1.1.2 (2026-12-31) | Fixes to 1.1.1 | Large ICEM CFD blockings (millions of cells) are meshed without a bad block; bent blocks whose edges ask for different spacings, and narrow walls round a bend, no longer fold; places with folded cells are repaired and the rest of the grid stays |
| 1.1.1 (2026-12-29) | Fixes to 1.1.0 | The quick start's pipe junction meshes without a settings file; opening layers and layers beside a symmetry plane no longer stop the mesh (`MESH006`) or keep it running without end; the same input gives the same file; OpenFOAM's own `checkMesh` reads the OpenFOAM export; the Gmsh file of a mesh from an STL is in metres throughout; repaired links in the docs. |
| 1.1.0 (2026-12-27) | M5b, B4 and KE3 in work | Released with MurmelCraft 1.1.0 and FoehnCraft 2.4.0. `kofl heal` finds and repairs broken STLs; an STL is in millimetres and its mesh in metres; the heat exchanger meshes at default sizes with half the memory and a hand-off five times as fast; every zone of a STEP assembly held to its CAD volume, contacts on spheres; far fewer steep cells at swept tubes and plates; ducts with sharp edges of any angle; automatic blocks for round T-junctions and swept-back wheel passages with wall layers; closing valves in motion bundles (format 0.4); a quick start. |
| 1.0.0 (2026-12-24) | M5b first stages, B4 in work | STEP assemblies as one mesh of fluids and solids with shared contacts on the exact CAD faces, thin plates and tube walls as swept prisms, a table of regions; the flow space of metal parts found from their openings (`kofl flow`); automatic rough blocking of pipes, parts of revolution, sectors and vaned wheel passages with your confirm; several materials in block meshes and a finned pipe solved by FoehnCraft; periodic pairs; porous structures in housings; Fluent part meshes connected, ICEM CFD blockings imported; feature lines, heal checks and repairs; a bill of materials with every download. **From 1.0 on, every 1.x version reads the files that 1.0.0 reads.** |
| 0.6.0 (2026-12-08) | Block-dominant meshing, block grids on CAD | Variational block grid as default (B0, B1), block nodes sliding on cylinders, STL walls and exact STEP faces with kept or relaxed edges (B2, `step.inspect`), a hand-made all-hexahedra template of a 4-valve engine head with ports (B3) and a 3.5x faster smoother; no tangled cells (CORE-09), walls of surfaces of revolution at every position (CORE-10); motion bundles from mesh files and STLs with an epoch planner (KE2), crank offset; rotor and stator zones (MD-01, MD-02, MD-05). |
| 0.5.0 (2026-12-05) | Block-dominant meshing, engine meshes | Motion bundles for FoehnCraft's moving piston and valve flows: `kofl motion build` writes the meshes of one cycle for a body on a prescribed periodic path with a certificate per mesh, `kofl motion check` replays a bundle from its files, and `kofl motion transfer` hands a field over between two general polyhedral meshes with exact overlap volumes (KE0, KE1); the cell layers at the rim of a cut keep their thickness; the Mac programs are signed with an Apple Developer ID and notarized by Apple, so they start without Open Anyway. |
| 0.4.0 (2026-12-01) | Block-dominant meshing, one command | One meshing command, `kofl mesh`, for STL files, MurmelCraft's surface file and block topologies, with hexahedra swept into pipes, a plan to change, several inlets and outlets, symmetry planes and opening layers; the old build commands and their code are removed; the shared Linux install into `/opt/foehncraft/KoflCraft` with chosen permissions. |
| 0.3.2 (2026-11-28) | Block-dominant meshing, follow-up | Kraxn, the installer of all three programs, on the release, and "Quick install with Kraxn" in the README; Linux ARM downloads; wall layers that retract where they fold, port caps meshed in their plane (the bare elbow STL in about 3 s), a bounded scaffold build and a regression ladder in CI. |
| 0.3.1 (2026-11-28) | Block-dominant meshing, follow-up | Parallel tubes and reducers swept (heat exchanger tube side joined to both bonnets), tubes into box headers on coarse STLs, square cuts zipped at their corners, face overlay and non-conformal tet split (BS-16), README guide to connect an AI assistant. |
| 0.3.0 (2026-11-28) | Block-dominant meshing, first steps | Region proposal (`regions.propose`: heat-method wall distance, flow potential, skeleton, regions) and sweep fill (`regions.fill`: swept O-grids of hexahedra joined conformally to polyhedra, MD-25; H-grid for rectangular ducts), with the elbow and the joined Manifold read back by FoehnCraft in the acceptance run; block T-junctions with a count solve, triangle and tet splits in 3D and a measured 3D trigger; ready-to-run programs for macOS, Linux and Windows on each release; README hero pictures. |
| 0.2.0 (2026-11-27) | Galleries and install guide | Example gallery (eight block-mesher and eleven polyhedral entries), recipes and an application gallery (heat exchanger shell side, seven-tube furnace, three-element airfoil), every entry with its exact commands, checked numbers and a MurmelCraft picture; install guide for macOS, Linux and Windows. No change to the mesher, its file formats or its tools. |
| 0.1.0 (2026-11-26) | M1 done, M2 to M5 and MB1 as prototypes | First release. Clipped Voronoi polyhedra in a box (M1, verified), convex STL meshing with size fields, geometry-derived sizes and boundary patch tools (M2), nonconvex ducts on a Rust scaffold with prism layers to the ports, named wall patches, flush openings, zero-thickness shells, polygon-prism layers and the solver rules of production codes (M3 to M5 prototypes), a block-structured mesher with templates (pipe, elbow, airfoil C-grid, multi-element airfoil), edit tools, elliptic smoothing and a layout optimiser (MB1), the blocked VTKHDF hand-off read by FoehnCraft and MurmelCraft, and one tool registry behind the CLI and the MCP server. **Every mesh checked before it is written; FoehnCraft reads every acceptance mesh back in CI; the seven-tube furnace (1.9 million cells) passes the solver rules.** |

## 1.2.0 (2026-12-31) – better layers at the openings, and a first 2D mesher

**In one paragraph.** The cells at the inlets and outlets now go on from the
polyhedra: each polyhedron gets one column of layer cells with its own
outline, the first as long as the polyhedron and the next ones growing
towards the opening. Every opening can have its own layers. Wall layers keep
their height in corners. `kofl` speaks in short text, and it says at once
when the output folder exists. New is a 2D mesher for thin parts with one
constant section, with triangles or with quads only.

### Highlights

- **Layers at the openings**: about a sixth of the cells there (990 in place
  of 6,246 on the quick start's pipe junction), fewer skewed faces, and
  settings for each inlet and outlet (`layers.openings.patches`).
- **Wall layers in corners** turn towards the corner and keep 98 % of the
  asked height in a square tee, where they kept 80 % before.
- **Clear messages**: a short summary in the terminal, errors with the way
  out, all problems of the settings at once, `--overwrite` for a second try.
- **2D mesher (partial)**: `kofl mesh` finds out that a part is one thin
  section and meshes it in 2D. `--cells quads` gives quads only, `--plan`
  shows the blocks first, `kofl section set-blocks` changes them.
- **[Quick start](docs/quickstart.md)** with the new layers.

### Upgrading from 1.1

- Settings files with `"format_version": 2` or 1 keep their meaning, and the
  layers at the openings are built as before, with a note. Write
  `"format_version": 3` for the new ones. Without a settings file you get
  the new ones.
- KoflCraft 1.1 and older do not read settings files with
  `"format_version": 3`.
- Cell counts change: fewer cells at the openings, and wall layers in
  corners have another shape.
- A thin part with one constant section is meshed in 2D now. `--dimension 3d`
  gives the 3D mesh as before.
- In a terminal `kofl` prints text. Programs that read its output get the
  JSON as before; `--json` asks for it.

### Known limits

- The known limits of 1.1.0 to 1.1.2 stand.
- The 2D mesher is in its first steps. Not built yet: moving bodies, blocks
  and triangles combined, DXF input, a periodic pair of sides.
- No flow has been computed in FoehnCraft on the 2D meshes for a comparison
  with measurements.

### All changes

#### Layers at the openings

- **Defaults give way to what you set.** `mesher.core hex_core`, shells, zones and `layers.yield_on` failed on a part with several openings, because the layers at the openings are on by default. They are now left off, with a note. With `layers.openings` in the settings the combination is refused at once, with the way out.
- **All problems of the settings in one message**, before the mesh is made. A wrong patch name comes with the names the part has; the Voronoi core on a part with patches without wall layers is refused at once with their names.
- **Layers for each inlet and outlet.** `layers.openings.patches.NAME` sets count, first height and growth for one opening, `layers.openings` for all. They now also work in a part with one inlet and one outlet ([examples](docs/mesh.md#layers-at-the-openings)).
- **The layers at the openings start at the polyhedra and grow towards the opening**, by 1.2 from layer to layer. The first one is as high as the polyhedra there are long (`"first_height": "cell"`, the default), so the cells go on evenly. This changes the default mesh of parts with several openings. Settings files with `format_version` 2 make the same mesh as before and say so; write `"format_version": 3` to get the new layers.
- **Layers without room** are refused before the mesh is made when they are set, with a count and a first height that fit. Before, they were thinned or left out and only the report said so. The summary lists what each opening got.
- **One layer cell per polyhedron at the openings.** Each polyhedron goes on as one column of layer cells with the same outline, in place of about eleven thin cells: 990 opening layer cells instead of 6,246 on the quick-start T-junction, with fewer skewed faces. Settings files with `format_version` 2 keep their mesh.

#### Messages and output folders

- **Text in the terminal instead of JSON.** `kofl` prints a short summary (cells, checks, patches, layers at the openings, what to do next) and names the file with the numbers. Errors are sentences: what is wrong, where, and what to do. `--json` prints the JSON; programs and files that take the output get it anyway. The JSON error object now has the way out in `fix`.
- **An output folder that exists is refused at once** (`IO005`), with its name. Before, the whole mesh was computed and then lost with "File exists (os error 17)".
- **`kofl mesh … --overwrite`** replaces an earlier mesh once the new one is finished. A failed build leaves the old mesh; a folder with files of others is never replaced.

#### Wall layers

- **Wall layers keep their height in corners** (BL-12). Beside a concave edge the layers turn towards the corner, by one vector heat step over the wall, so thick layers no longer run into each other and get pressed thin; everywhere else they grow along the exact wall normal as before. A square tee with six layers keeps 98 % of the asked height instead of 80 %, and faces above 70 degrees between layer cells drop from 63 to 14; a cooling jacket from 408 to 49, a heat exchanger with five layers from 432 to 171. The mean angle between layer cells rises where a corner fills up. Meshes with sharp concave edges come out slightly different from 1.1.0; `advanced.plain_layer_growth: true` gives the former layers. The report has a new block `layer_growth` with the method, the share of the height that was kept and the angles between layer cells. Gallery and recipe 352, `research/smooth-layer-growth.md`.

#### 2D mesher

- **Requirements of the 2D mesher.** Section 4h of the requirements (PL-01 to PL-42, milestone M2D) describes a mesher for parts with one constant section: `kofl mesh` finds the section, meshes it in 2D with quad layers at the walls and triangles inside, with all quads on blocks, or with both combined, and extrudes it; inner bodies such as guide vanes can be named moving geometry for optimisation. The note `research/mesher-2d.md` records what the papers behind the methods prove and what they do not. No code yet.
- **2D mesher, step 1: a thin part is meshed in 2D with triangles and quad layers.** `kofl mesh PART OUT` finds out itself that a STEP file or a bare STL is one section of a constant thickness and thinner than that section is wide, says so, and meshes the section: layers of quads at every wall, triangles in the rest (frontal Delaunay, smoothed), pushed through the thickness as hexahedra and prisms, one cell thick with the symmetry planes `front` and `back` unless `mesh2d.extrude` asks for several layers and walls. `--dimension 2d` meshes the section of a part that is not thin, `--dimension 3d` keeps the 3D meshers. A STEP file gives the lines and arcs of the outline exactly; in an STL the arcs are found again in the facets, and the report gives the deviation. On the flue gas channel of `test-fixtures/flue-gas-channel` both files give the same 16 lines and 13 arcs; the coarse mesh has 11,242 cells, no triangle angle below 35°, every quad at a scaled Jacobian of 0.89 or more, and FoehnCraft reads it as valid and solves a laminar flow on it (PL-01 to PL-06, PL-09, PL-34 to PL-40; [mesh.md](docs/mesh.md#2d-parts), recipe 319).
- **2D mesher: names are proposed, and changed in a section file.** The narrowest open end is `inlet`, the other open ends `outlet`, the rest of the outline `walls`, holes `tube`, `vane_1` … or `body`, each with its reason. `kofl section propose` writes them with a picture to look at first; `kofl section set` renames, sets roles, joins, splits, picks single edges and marks bodies as moving; `kofl mesh FILE.section.json OUT` meshes the result (tools `section.propose`, `section.set`; PL-07, PL-08, PL-25; recipe 319b).
- **2D mesher: wall layers by first height or y+, kept in narrow gaps.** Count, first height and growth come from `layers`, for single walls from `mesh2d.walls`, and the first height from a y+ with speed and fluid (`mesh2d.y_plus`, an estimate from the friction of a flat plate that the report spells out). Where two walls are close every layer is kept and all are squeezed by one factor, and the report lists the places. A sharp corner that points into the flow gets a fan; at an open end the stack ends on that edge; where an edge without layers runs on along the wall (a symmetry line in front of a plate) the stack ends square with its side to the triangles. For flow solvers the columns leave the wall at right angles and bend only higher up, the squeeze changes slowly along flat wall cells, and a curved wall under thin layers gets shorter edges: on the y+ 1 mesh of the channel FoehnCraft's largest non-orthogonality fell from 66° to 24° (PL-10 to PL-13; recipe 319c).
- **2D mesher: cell sizes from curvature, gaps and zones.** The level gives the largest cell (an eighth of the narrowest open end at `coarse`), `mesh2d.cells_per_circle` and `mesh2d.cells_across_gap` the sizes at curved walls and between walls, and `mesh2d.zones` boxes, circles, lines and the wake behind a body with their own size (PL-14, PL-15).
- **2D mesher: every mesh is measured.** `report.json` gives the scaled Jacobian of every quad and the shape of every triangle against the limits 0.4 and 0.2 with the place of the worst, the smallest triangle angle, and non-orthogonality, wall non-orthogonality and skewness as a solver measures them. A folded cell is never written; an outline that is open or crosses itself is refused with the place (PL-37 to PL-39).
- **Research: the frontal placement of new points is kept against the classical circumcentre placement (ALG-16).** On six test outlines its triangles have the better mean shape and the larger smallest angle on all six after smoothing; table and outcome in `research/mesher-2d.md`, rerun with `cargo run --release -p mesh-algorithms --example mesh2d_benchmark`.
- Not in this step: all-quad meshes from blocks, moving bodies, the combined mode, DXF input, a periodic pair of sides, and two stacks at a sharp tip in place of the fan (PL-12, PL-16 to PL-33, PL-35).
- **2D mesher: a flat drawing without thickness is tested and says what it is.** Flat triangles in an STL and one flat face in a STEP file are meshed in 2D, one largest cell thick or `mesh2d.extrude.thickness` (PL-02). `mesher.why` now reads "the part is a flat face in the x-y plane, without thickness" in place of a sentence about a section thinner than wide. New fixture `test-fixtures/flat-face/plate.stl`, recipe 320, two tests.
- **2D mesher, step 2 part 1: quads only.** `kofl mesh PART OUT --cells quads` (settings key `mesh2d.cells`, tool input `cells`) meshes the section of a 2D part without triangles: the quad layers at the walls as before, free quads in the rest, hexahedra only when pushed through the thickness. The mesh is built at twice the size, its triangles are joined in pairs along the rows they lie in, every cell is split once and the inside is smoothed without folding a cell. The layers come out as asked, with every wall node on its curve; an odd count gets one layer more at the same first height and thickness, and the report says so. The report counts the inner nodes where not four cells meet beside the fewest any quad mesh of the section could have (`quads.irregular_nodes`). On the flue gas channel: 7,428, 13,259 and 22,844 cells at the three levels, every quad at a scaled Jacobian of 0.53 or more, 253 to 379 irregular nodes against 20 possible; FoehnCraft reads the three meshes as valid (PL-17; [mesh.md](docs/mesh.md#quads-only), recipe 321).
- **Research: joining triangles along their rows is kept against joining best first (ALG-16).** On six test outlines joining along the rows, then best first, then along chains leaves a third to two thirds of the irregular nodes (203 against 618 on the channel), with a higher mean scaled Jacobian on five of them; the worst cell is lower on three (0.59 against 0.66 on the channel) and stays above 0.54 everywhere; table and outcome in `research/mesher-2d.md`, rerun with `cargo run --release -p mesh-algorithms --example mesh2d_quads_benchmark`.
- Free quads are the backup of the all-quad mode. Blocks at the walls and along the centre lines, their proposal and their editing are the next parts (PL-18 to PL-23).
- **2D mesher, step 2 part 2a: blocks along the centre lines of the inside (algorithm, not yet used by `kofl mesh`).** `mesh_algorithms::mesh2d::centreline` finds the centre lines (medial axis) of what the wall layers of a section leave; `mesh2d::blocks` cuts them into stretches by the angle between the two radii, lays the blocks of the paper of Cheny, Corman, Ledoux, Ray and Sokolov (2026) along them, with one more pattern for the centre line between two bodies in open space (the stem), chooses cell counts that fit together by construction and grids every block. On the inside of the six test outlines no cell is below a scaled Jacobian of 0.4 after smoothing (least 0.54 to 0.89), with 1 to 32 irregular nodes: the fewest possible on four outlines, 24 against 20 on the channel (PL-19, part of PL-20; `research/mesher-2d.md`).
- **Research: the blocks are kept as the proposal for the inside against free quads (ALG-16).** Free quads have 6 to 57 times the irregular nodes (203 against 24 on the channel); the worst cell of the blocks is better on four outlines and within 0.02 on two. Table and outcome in `research/mesher-2d.md`, rerun with `cargo run --release -p mesh-algorithms --example mesh2d_centre_lines`.
- `--cells quads` still means free quads everywhere. The join of the blocks to the wall layers, the check cell by cell with free quads as backup, and the command are the next part.
- **2D mesher, step 2 part 2b: `--cells quads` meshes the inside in blocks.** The blocks along the centre lines of part 2a are joined to the wall layers node to node (`mesh_algorithms::mesh2d::block_quads`): each wall and body keeps its own ring of layers, a column of layer nodes stands under every wall node of the blocks with every layer at its height, the fan of a sharp tip keeps its sectors, and every cell is split once, which gives quads only. The flue gas channel gets 8,140, 14,468 and 24,980 hexahedra at the three levels in 75 to 78 blocks, with 22 inner nodes where not four cells meet against 20 possible (free quads: 253 to 379) and every cell at a scaled Jacobian of 0.59 or more; FoehnCraft reads the meshes as valid (PL-17, PL-18, PL-21, part of PL-20).
- **Free quads are the backup, and the report says so.** Every cell is checked after the join. Where the blocks cannot be made, or a cell is folded or below 0.2, the whole part gets the free quads of part 1; `quads.method`, `quads.backup` (why and where), a note and the answer of the command name it, and the evidence file names the method that really made the mesh (`mesh2d_layers_centre_line_blocks_v1` or `mesh2d_layers_free_quads_v1`). Cells between 0.2 and 0.4 are listed by stretch of blocks (`quads.blocks.flagged`). A three-element wing with a slat close to its main element is such a part today.
- **New settings key `mesh2d.quads`: `blocks` (the default) or `free`.** `free` skips the blocks; `settings.json` of a run holds the key, so one word changes between the two meshes. **A mesh of quads only made with the same settings as before now has blocks**, with other cell counts (the coarse channel 8,140 in place of 7,428); set the key to `free` for the mesh of before.
- **In the blocks:** each wall of a block gets the cells its sizes ask and the finer of two walls decides (the mean left an airfoil with 59 % of its wall cells), the lines across a stretch follow its radii, and two junctions of the centre lines closer than one cell are one.
- **Research: the blocks are kept as the default against free quads (ALG-16).** On five of six test outlines every cell is good and the irregular nodes are 6 to 15 times fewer, at 0.9 to 1.3 times the cells; the worst cell is better on two outlines and worse on three (the airfoil 0.44 against 0.54). Tables and outcome in `research/mesher-2d.md`, rerun with `cargo run --release -p mesh-algorithms --example mesh2d_block_quads`. Recipe 323 reads the report and compares the two meshes.
- **2D mesher, step 2 part 2c: free quads only where a block fails.** A mesh of quads only (`--cells quads`) keeps its blocks where they work. The blocks are tried stretch by stretch of the centre lines: a stretch that cannot be made, or that leaves a cell folded or below a scaled Jacobian of 0.2, is taken out, and its place is filled with free quads that meet the blocks and the wall layers node to node (`mesh_algorithms::mesh2d::block_quads`, PL-17). Before, one such stretch gave free quads for the whole part. A three-element wing with a slat close to its main element keeps 28 blocks and has free quads in two places on 0.8 % of its area, every cell at 0.42 or more and 92 inner nodes where not four cells meet (free quads everywhere: 280); at half the cell size it is meshed in blocks alone.
- **The report lists the places.** `quads.method` is `blocks`, `blocks and free quads` or `free quads`. For a mixed mesh `quads.free_quads` gives the share of the area and, for every place, the reason, where it is, the stretches taken out, its cells, area, least scaled Jacobian and box; a note and the answer of the command name the largest place, `mesh.svg` shows the free quads in orange, and the evidence file names the method `mesh2d_layers_centre_line_blocks_free_quads_v1`. `quads.backup` stays for a part in which no block can be kept.
- **Blocks laid with folded cells get a second try (PL-21).** They are untangled before the join to the layers (`mesh2d::relax::untangle`, the foldover-free energy of Garanzha et al. 2021 with its regularisation taken to zero) and stay when every cell of them reaches 0.4 in the finished mesh; else their place gets free quads. A finer sampling of the centre lines, the second try the requirement named, was measured and left out: the same places failed.
- **A rounded end of a region gets free quads and the rest keeps its blocks.** A dead-end slot with a half circle at its end was meshed with free quads everywhere and now has them in the end only (8.8 % of its area, 8 inner nodes where not four cells meet against 23). New test part `test-fixtures/slot-rounded-end`, recipe 324.
- **A part whose blocks worked before has the same mesh as before** (the flue gas channel: 8,140, 14,468 and 24,980 cells at the three levels). A part that got free quads everywhere because of one place now has blocks, with other cell counts; `"mesh2d": {"quads": "free"}` gives the mesh of before.
- **Research: three ways to treat blocks that are laid folded (ALG-16).** Over six outlines at five sizes, untangling and keeping only good blocks leaves every cell at 0.4 or more at the test sizes; keeping every untangled block above 0.2 leaves 11 to 26 flagged cells on the wing, and free quads at once leave 6.9 % of the wing to free quads against 0.8 %. Tables and outcome in `research/mesher-2d.md`; rerun with `cargo run --release -p mesh-algorithms --example mesh2d_block_quads` (add `-- sizes` for the sweep).
- **2D mesher, step 2 part 3a: look at the blocks before a mesh is made.** `kofl mesh PART PLAN --cells quads --plan` writes the blocks of a mesh of quads and no mesh (PL-22): the picture `blocks.svg` (the edges of the blocks over the cells, the cells of every block along its two directions, a dot at every inner node where three or five cells meet, a numbered marker in every place with free quads and its reason below the picture), the file `blocks.json`, `section.json` and `settings.json`. The answer names the picture and the command that meshes these blocks: `kofl mesh PART OUT --settings PLAN/settings.json`. Before, `--plan` was refused for a 2D part; it still is where there are no blocks to show (triangles, `mesh2d.quads: free`), with the switch to add.
- **Every mesh of blocks writes the same two files** beside `mesh.svg`, and the answer of `kofl mesh` points to them (`blocks`). The proposal is the blocking of a mesh made with the same settings and thrown away, so the plan and the mesh have the same blocks, byte for byte.
- **`blocks.json`** (`koflcraft.section-blocks`, version 1): corners, edges (each with its cells, its blocks, its points and what lies across it: a block, the wall layers, free quads or the boundary), blocks (four corners, the edges of the four sides, cells, pattern, worst cell), the layers of each wall, the places with free quads and a summary. A block that ends on the side of another gives a corner there (a T). `layout` is `centre_lines`; `alternatives` is empty until a second layout exists (PL-19).
- **The flue gas channel** at the level coarse: 75 blocks with 124 corners and 203 edges, 4,864 of 8,140 cells in blocks and 3,276 in the wall layers. The slot with a rounded end: 4 blocks and one place with free quads on 8.8 % of the area. Recipe 325.
- **Fixed: the limitations in the answer of a 2D build.** The envelope of `mesh.build` said for a 2D part that the mesher auto had meshed the domain polyhedral and named the elbow and Manifold fixtures. It now says what holds for a 2D mesh: names proposed by the tool and not confirmed, and flow accuracy untested; for a plan, that no mesh was written.
- **2D mesher, step 2 part 3b: the cross field takes bodies in the flow.** The ground for a second layout of the blocks to pick (PL-19): `block::cross_field::Field::with_holes` lays the field along the outline and along every body, and `mesh2d::field::of` gives the field of the region the blocks are laid in. No command changes yet. A ring has no irregular node, a square with a round hole four, a square with a square hole none.
- **Where the field puts its irregular nodes beside a body.** Round a round body in a wide section the four nodes where five blocks meet lie at (13/5)^(1/8) = 1.127 radii from its middle, 0.13 radii off the wall (derived, and measured as 1.126): closer than a cell is wide, so they are corners on the ring of the body.
- **Measured against the blocks along the centre lines** on the six test outlines (`cargo run --release -p mesh-algorithms --example mesh2d_cross_field`, `research/mesher-2d.md`): the field is resolved on two (the cylinder in a duct gets the layout of a hand blocking) and refused with the reason on four, where its irregular nodes lie closer to a wall than its mesh resolves. The centre lines stay the layout that is proposed.
- **2D mesher, step 2 part 3c: tight roundings are corners of the cross field.** A rounding the field does not resolve (the fan the wall layers leave round a corner of the part, the end of a vane, a trailing edge, the nose of a small airfoil) is replaced by the corners of the polygon around it before the field is laid (`mesh2d::field::sharpened`, used by `mesh2d::field::of`). No command changes yet (PL-19).
- **All six test outlines now have a field**, where four were refused: the backward step with two lines from the corner of the step (the three blocks of a hand blocking), the airfoil with four corners on its ring and eight lines (the H-grid), the three-element wing the same for each element, the channel with four corners on each vane. `cargo run --release -p mesh-algorithms --example mesh2d_cross_field`, `research/mesher-2d.md`. The lines are not joined into blocks yet; the blocks along the centre lines stay the layout that is proposed.
- A body in the field may have as few as four wall points (it needed eight).
- **2D mesher, step 2 part 3d: a place where five blocks meet with no room for a cell is a corner on the wall.** A singular point of the cross field closer to a wall than one cell there, or than two mesh sizes of the field, goes onto the point of that wall nearest to it, where three blocks then meet the wall (`mesh2d::field::without_room`, used by `mesh2d::field::of`). The field is laid again from the points that stay (`block::cross_field::Field::with_points`), until none is left. No command changes yet (PL-19).
- **The cylinder in a duct now has four corners on its ring and no point in the flow**, the hand blocking round a ring of wall layers; the plate with holes has its 36 places on the rings of the holes, the channel one on the inner wall of its bend. Of all six test outlines one point is left in the flow (three blocks, at the bend of the channel). `cargo run --release -p mesh-algorithms --example mesh2d_cross_field`, `research/mesher-2d.md`. The lines are not joined into blocks yet; the blocks along the centre lines stay the layout that is proposed.
- **2D mesher, step 2 part 3e: the lines of the cross field close into four-sided patches.** `mesh_algorithms::mesh2d::patches` makes the lines of the field and the walls of a 2D part one graph whose faces have four corners, by two rules: a line that passes a corner or a singular point within half a cell ends there, and a line stops where it meets one that was there first (the motorcycle graph). Five of the six test outlines close into patches that cover the section once: the flue gas channel has 40 patches where the blocks along the centre lines are 75, the cylinder in a duct the 8 of a blocking drawn by hand. Traced to the wall, as the classical layout has them, the same lines give 117 faces on the channel, 44 of them thinner than half a cell. No command changes yet (PL-19): the patches have no cells, and the blocks along the centre lines stay the layout that is proposed. `cargo run --release -p mesh-algorithms --example mesh2d_cross_field`, `research/mesher-2d.md`.
- **The trace of the cross field's lines can leave the catching to its caller** (`block::cross_field::Field::separatrices_with`, `Catch`); `Field::separatrices` and the section layouts of the block proposals are unchanged.
- **2D mesher, step 2 part 3f: the patches of the cross field get cells that fit.** `mesh_algorithms::mesh2d::patch_grid` finds counts of cells that fit round every patch although the patches have nodes on their sides: the cells are counted on the strips of all lines traced to the wall, and an edge of the patches has the sum of the cells of its pieces. Each patch gets a grid of its counts, with the nodes on an edge spread by the sizes asked. Measured cell by cell against the blocks along the centre lines on the same inside: on the flue gas channel the patches give 722 cells with a worst cell of 0.76 and 1 irregular node inside, against 1,356 cells, 0.60 and 22; the cylinder and the step are about the same; on the airfoil and the plate with holes the centre lines are better, and the three-element wing has no patches yet. No command changes yet (PL-19): the patches are not joined to the wall layers, and the blocks along the centre lines stay the layout that is proposed. `cargo run --release -p mesh-algorithms --example mesh2d_patch_grid`, `research/mesher-2d.md`.
- **2D mesher, step 2 part 3g: the patches of the cross field are blocks on the wall layers.** `mesh_algorithms::mesh2d::block_quads::mesh_from_patches` meshes a part as a whole from the patches of its cross field: their wall nodes go onto the loops the wall layers left, with a node wherever the layers need one (`patch_grid::lay_on`), and the patches then get the same join to the wall layers, split, check of every cell and free quads where a block fails as the blocks along the centre lines. On five of the six test outlines, at six cell sizes, every mesh from patches is valid with every patch kept. The flue gas channel has 6,824 quads with a worst cell of 0.68 in 40 blocks, against 10,000, 0.54 and 75 from the centre lines; the cylinder and the step are within 0.1; the airfoil and the plate with holes are worse (0.32 and 0.33 against 0.44 and 0.63), and the three-element wing has no patches yet. No command changes yet (PL-19): no key picks the second layout, and the blocks along the centre lines stay the layout that is proposed. `cargo run --release -p mesh-algorithms --example mesh2d_block_quads`, `research/mesher-2d.md`.
- **2D mesher, step 2 part 3h: an edge of the patches has a node where a line of the field crosses it.** The nodes of an edge of the patches of the cross field were spread along the whole edge by the sizes asked, each edge by itself, so the nodes on the two sides of a patch did not face each other. Now each piece of an edge between two lines of the field takes its own length, and the sizes asked spread the nodes inside a piece only (`mesh_algorithms::mesh2d::patch_grid`). Whole meshes from the patches (`block_quads::mesh_from_patches`): the plate with holes has no cell below 0.4 left (53 before) and a worst cell of 0.53 (0.33), the other outlines are within 0.03 with the same or a better mean. One spacing for a whole strip and a spacing evened between neighbouring faces were measured and not kept (`research/mesher-2d.md`). In the library only: no command lays or picks the second layout yet (PL-19).
- **2D mesher, step 2 part 3i: pick between two layouts of the blocks.** `kofl mesh PART PLAN --cells quads --plan` lays the blocks of a mesh of quads in two ways, along the centre lines and between the lines of a cross field, shows both in `blocks.svg`, gives the numbers of both and names the better one with the reason: the worst cell first, then less area with free quads, fewer blocks and fewer irregular nodes (PL-19, PL-20). The new key `mesh2d.layout` in the settings (`centre_lines` or `cross_field`) picks (PL-22). Without it every mesh keeps its blocks from the centre lines, as before.
- **`blocks.json`** of a plan lists the other layout under `alternatives` (its summary, or why it cannot be laid) and the better one under `better`; `summary` has the new count `flagged_cells`, and `report.json` names the layout (`quads.layout`). `settings.json` of a mesh of blocks has the key written out.
- **The flue gas channel** at the level coarse: 43 blocks with a worst cell of 0.69 from the cross field against 75 and 0.59 from the centre lines. The slot with a rounded end needs no free quads with the cross field. A part whose cross field has no layout (a rectangle, a section without a corner) keeps its proposal from the centre lines; picked there, the cross field is refused with the reason and the way out. Recipe 341.
- **2D mesher, step 2 part 3j: blocks in sections without a corner.** With `mesh2d.layout` set to `cross_field`, a disc, an ellipse, a rounded square or a slot with two round ends is meshed as an O-grid of 5 to 10 blocks without free quads. These sections were refused before because "a line of the cross field does not end". A slot of 250 by 100 mm with two round ends: 5 blocks and a worst cell of 0.84, against 2 blocks, free quads on 24 % of the area and 0.74 from the centre lines. Other meshes do not change. Recipe 342.
- **`--plan` on a disc**, whose centre lines give no block, names the setting that lays its blocks instead of sending you to free quads.
- **2D mesher, step 2 part 3k: a disc is meshed in blocks without a setting.** Where the centre lines give no block at all, `--cells quads` now lays the blocks of the cross field by itself in place of free quads: a disc gets an O-grid of 5 blocks, and `--plan` shows it instead of refusing. The answer and `report.json` say why. Parts with any block along their centre lines, and settings that pick a layout, mesh as before. Recipe 342.
- **The section of an STL is the same in every run.** Its outline was read in a random order, so two equal runs of the 2D mesher could differ in the last digits, and a mesh from the settings of a `--plan` in the tenth digit of its worst cell.
- **2D mesher: set the cells of single blocks by hand.** `kofl section set-blocks PLAN/blocks.json NEW_PLAN --cells 12=20x8` gives block 12 of the picture 20 cells along its text and 8 across, and `kofl mesh NEW_PLAN/blocks.json OUT` meshes the changed blocks (tool `section.set_blocks`; part of PL-23, recipe 344). The number runs through the row of blocks that share their edges, and the answer lists every block that changed. A change that would fold a cell or bring one below the quality limit is refused with the block and the reason. With other sizes the blocks keep their lines and the cells set by hand.
- **`blocks.svg` numbers the blocks.** `12: 20×8` is block 12 with 20 cells along the text and 8 across; the text runs along the direction of the first count. Small blocks show their number only.
- **`blocks.json` is version 2** (`koflcraft.section-blocks`): it holds the section and what the mesher lays the blocks from, so it can be meshed by itself with the `settings.json` beside it. Files of version 1 are not read; write them again with `--plan`.
- **2D mesher: move a corner of a block by hand.** `kofl section set-blocks PLAN/blocks.json NEW_PLAN --move 17=2,-1` moves corner 17 of the picture by 2 in x and -1 in y, in the unit of the part (tool `section.set_blocks`, change `move`; part of PL-23, recipe 345). A corner inside is held exactly there, one on a wall slides along the wall, and the answer says where each went. A move that would spoil a block, or past the next corner of the wall, is refused with the reason.
- **`blocks.svg` numbers the corners** in blue and has a ruler in the unit of the part. `blocks.json` lists `number` and `held` for every corner.
- **2D mesher: split a block by hand, or delete one.** `kofl section set-blocks PLAN/blocks.json NEW_PLAN --split 12=across` cuts block 12 of the picture in two by a line across its text (`along` for one along it, `12=across:0.3` for another place than the middle), and `--delete 14` takes block 14 out, with free quads in its place (tool `section.set_blocks`, changes `split` and `delete`; part of PL-23, recipe 346). The blocks beside a split one stay whole; `--split-row 12=across` runs the cut on through the whole row. Each part can get its own cells, and a block given the cells it has is held at them. All numbers of one command are those of the picture it starts from.
- **2D blocks in the shared crate.** The section, the mesh of its blocks and the changes by hand of `kofl section set-blocks` moved from `mesh-engine` into `mesh-blocking`, which MurmelCraft uses too, as the first step of editing 2D blocks with the mouse there (PL-23). `mesh_blocking::section::change::Edited` opens a blocks file in memory and gives the same file as the tool for the same changes. Meshes, files and commands stay as they were; a refused change now ends with "The blocks stay as they are".
- **2D blocks with the mouse.** The guide and PL-23 say how MurmelCraft's flat view makes the changes of `kofl section set-blocks`: drag a corner, set cells, split a block or its row by a right click, delete, save, then `kofl mesh PLAN/blocks.json OUT`.

#### Quick start

- **The quick start stands out.** The README shows it in one line under the title and first in the link row.
- **The quick start's mesh settings name their unit.** `mesh_coarse.json` says `"units": "mm"`, so the mesh is in metres and the case needs no `scale` ([quick start](docs/quickstart.md)).
- **Quick start (docs).** The cell counts are those of KoflCraft 1.1.1.
- **The quick start says which KoflCraft it needs.** Version 1.1.0 or newer; an older one stops with `unknown field units` ([quick start](docs/quickstart.md#before-you-start)).
- **The quick start uses the new layers.** Its settings files have `format_version` 3: 21,966 cells in place of 27,198 on the coarse mesh and 70,838 in place of 87,644 on the finer one, with 2 skewed faces in place of 19 and none in place of 56. FoehnCraft gets the same outlet temperature and pressure drop. It needs KoflCraft 1.2.0 ([quick start](docs/quickstart.md)).

## 1.1.2 (2026-12-31) – large ICEM CFD blockings, and bent blocks without folds

**In one paragraph.** KoflCraft 1.1.2 is 1.1.1 with one thing repaired: large
ICEM CFD blockings, which came over with bad blocks and were refused, can be
meshed. On the way two faults of the block mesher were found and repaired
that could fold the cells of any bent block. It reads and writes the same
files as 1.1.1. Meshes from STL files are those of 1.1.1.

### Known limits

- The known limits of 1.1.1 stand, but for large ICEM CFD blockings.
- A large blocking meshed without the smoother (`kind` `tfi`) keeps some
  strongly skewed cells: smallest scaled Jacobian 0.0007 and 0.004 in the two
  large samples. No flow was computed on these two meshes, and smoothing
  them was not run.
- Vertices that a blocking does not list are guessed. The import says how
  many it moved and how far; look at the farthest before you trust the flow
  there.

### Blocks

- **Large ICEM CFD blockings can be meshed.** The two large sample blockings (525 blocks with 5.64 million cells, 3,102 blocks with 3.44 million cells) came over with 36 and 12 bad blocks and were refused. Now every block is valid, and `kofl mesh` with `"mesher": {"block": {"kind": "tfi"}}` makes both meshes in 2 minutes and 40 seconds on 4 cores, without a folded cell. The import moves a guessed vertex where a block would fold, in parts that repeat around an axis it takes a wrong guess from the good copies, lets the edges follow curved walls, and takes the patch names from the file's own list of faces (recipe 232). Without smoothing some cells stay strongly skewed: read `min_scaled_jacobian` in the report.
- **Bent blocks with spacing laws no longer fold.** A bent block whose edges ask for different spacings, and a narrow wall face round a bend, could be filled with folded cells. Both are now filled along the bend.
- **Folded places are repaired in place.** Where cells of a block grid still fold, the nodes in a few cells around them move and the rest of the grid stays as it is, also with `kind` `tfi` (`smoothing.unfolded` in the report).

## 1.1.1 (2026-12-29) – pipe junctions with size sources, and an export OpenFOAM has read

**In one paragraph.** KoflCraft 1.1.1 holds only fixes to 1.1.0; it reads
and writes the same files. The Gmsh file (`mesh.msh`) of a mesh from an STL
mixed metres and millimetres in 1.1.0: write it again if you use it. A pipe
junction like the one of the quick start
no longer needs a settings file, and size sources near its openings, its
symmetry plane or its rounded edge no longer stop the mesh. Two runs with
the same input now give the same file.

### Known limits

- The known limits of 1.1.0 stand, but for the junction.
- The OpenFOAM export is offered for box meshes only.
- What 1.1.0 changed in the import of ICEM CFD blockings is tested on small
  blockings; it was not yet run again on large ones.

### Ducts

- **The junction of the quick start meshes without a settings file.** It stopped with `MESH001` ("differs from the STL by -0.202 % in volume (limit 0.200 %)"). With layers at the openings the wall is remeshed twice, and each time alone kept the limit; now both together do.
- **Layers beside a symmetry plane give way there too.** Where the wall is curved about as strongly as the layers are thick, the layers get thinner. Only on a symmetry plane they kept their full height, so they turned a facet of the plane over or ran into each other, and the run stopped with `MESH006`. This showed with size sources near the rounded edge of a branch. A mesh that was built before is built the same way: the layers give way on the plane only where they do not fit otherwise.
- **Opening layers end at the opening.** A line that the cells of these layers follow could creep on along the opening, into the line beside it (a tangled cell, `MESH006`) or for so many steps that the run did not end within minutes. It ends there now, as it did already for STEP files. Of 72 random sets of size sources on the junction of the quick start all mesh now.
- **The same input gives the same file again.** With opening layers a few points could differ from run to run by about 0.1 µm (1e-4 of the STL's millimetres).

### Export

- **The Gmsh file of a mesh from an STL is right again.** Since STL files are read in millimetres (1.1.0), `mesh.msh` (`--gmsh`) of a polyhedral mesh mixed both units: its nodes were in metres, the points added inside the cells still in millimetres. FoehnCraft and other readers refused it or saw cells turned inside out. All points are in metres now. The mesh for FoehnCraft (`foehncraft.vtkhdf`) was never affected; with `--units m` the Gmsh file was not either.
- **OpenFOAM export checked by OpenFOAM.** The acceptance run has OpenFOAM's own `checkMesh` read the `polyMesh` of every box fixture (`cargo m1 --require-openfoam`): each must end with `Mesh OK`, or object to nothing but skewed faces (one small face of the roughest box, 4.4 where the limit is 4), and show the points, faces, cells, patches and volume of KoflCraft's summary. The export is still offered for box meshes only.

### Docs

- **Docs links repaired.** Nine links of the changelog pointed outside the repository, two section links had gone stale, and links to six files that left with the convex STL mesher and the channel prototype now say so.

## 1.1.0 (2026-12-27) – broken STLs healed, millimetres, leaner assemblies and swept wheel passages

**In one paragraph.** KoflCraft 1.1.0 comes out together with MurmelCraft
1.1.0 and FoehnCraft 2.4.0. A broken STL is no longer the end: `kofl heal`
lists everything that is wrong with it and repairs it, and `kofl mesh` does
the safe repairs itself. **An STL is in millimetres and its mesh in
metres**, in all three programs. The shell and tube heat exchanger now
meshes at its default sizes, with half the memory and a hand-off five times
as fast. Every zone of a STEP assembly is held to the volume of its CAD
body, bodies that touch on a sphere join, and swept tubes and plates leave
far fewer steep cells. Automatic blocks cover round T-junctions and wheel
passages with swept-back vanes, with wall layers. Valves close in a motion
bundle.

### Highlights

- **`kofl heal`**: holes, crossings, fins, duplicates, winding and loose
  pieces listed with their places and repairs; the same code runs in
  MurmelCraft's Heal step.
- **Millimetres**: the numbers of an STL are millimetres unless `--units`
  says otherwise, and the mesh for FoehnCraft is in metres, so a case needs
  no `scale`.
- **Large assemblies**: the heat exchanger of the fixtures at default sizes
  (777,104 cells) holds 4.7 GB at its peak; a machine with 15 GB could not
  mesh it before.
- **STEP assemblies**: every zone within 0.2 % of the volume of its body,
  finer triangles only on the faces that need them, contacts on spheres
  (ball valves, round pins), wall layers at the tip of sharp wedges.
- **Swept plates and tubes** with far fewer faces above 70 degrees, and thick
  solids swept with as many rows as they need.
- **Ducts with a sharp edge** of any angle from 20° to 90° get their mesh.
- **Automatic blocks**: round T-junctions; wheel passages with vanes swept
  back at the nose and the tail; wall layers on vane, hub and shroud.
- **Closing valves** in motion bundles (format 0.4).
- **[Quick start](docs/quickstart.md)** from an STL to a mesh, a flow and a
  picture.

### Upgrading from 1.0

- An STL in metres that is meshed without a settings file, or with one that
  says no version, needs `--units m` now. Settings files with
  `"format_version": 1` and no `units` mesh as before.
- Cell counts change: most polyhedral meshes have 1 to 8 per cent more
  cells, assemblies with thin first layers clearly fewer.
- Motion bundles are written in format 0.4, which needs FoehnCraft 2.4.0;
  0.3 and 0.2 are still read.
- `swept_cells` in the report counts a face above 70 degrees once per pair of
  cells, so its numbers are lower than before for the same mesh.

### Known limits

- Contacts between parts are joined on planes, cylinders, cones and spheres,
  not on tori and free-form faces. Parts that overlap are refused.
- The water inside a swept tube sheet keeps some steep cells (70 and 52 in
  the two sheets of the heat exchanger at default sizes).
- Rough blocking takes STL and surface files, not STEP. It does not block
  chambers off the pipes' axis or bodies in the flow; a strongly swept vane
  with a round or cut-off tail, and an inlet or outlet close to the vane,
  are not covered either.
- No flow has been computed in FoehnCraft on the new wheel passage grids.
- The motion bundle's closing valve is there for the generated case
  `valve_in_pipe` only.
- A porous structure is written as a solid; a mesh of it with its fluids is
  not built.
- ICEM blockings come over with straight edges, except those tied to a
  curve.

### All changes

#### STL files, healing and shared geometry

- **Broken surfaces: `kofl heal`.** `kofl heal part.stl` lists everything that is wrong with an STL or a surface file at once (holes, crossings, fins, duplicates, winding, loose pieces), each with its place and the repairs to choose from; `kofl heal part.stl healed.vtkhdf` does the safe repairs in a new file, `--all` also fills holes, cuts crossings and removes fins and small loose pieces. The tools behind it are `heal.check` and `heal.repair`; patches and roles are kept, and the surface file holds the list of repairs.
- `kofl mesh` does the safe repairs itself on a surface that needs them (near points joined, duplicates out, wound outward) and says so, with the healed surface beside the mesh; a surface that needs more is refused with the whole list instead of the first fault. A sound surface is meshed as before.
- A triangle without area is now taken out by an edge flip, so the surface stays closed.
- **An STL is in millimetres, its mesh in metres.** `kofl mesh` takes the
  numbers of an STL as millimetres and writes the mesh for FoehnCraft in
  metres, so a case needs no `scale` any more. `--units` or `units` in the
  settings say `cm`, `m` or `in`; a STEP file says its unit itself, and a
  surface file may (`length_unit`). The lengths of the settings are in the
  unit of the geometry. The result names the unit and the size of the part
  in metres ([docs/mesh.md](docs/mesh.md#units)).
- **Existing cases keep theirs.** Settings files with `"format_version": 1`
  and no `units` mesh in the numbers of the STL as before. New settings are
  version 2. An STL in metres that is meshed without a settings file, or
  with one that says no version, needs `--units m` from now on.
- Proposed blocks say the unit of their STL (block topology 1.4), and
  `bc.skeleton` writes the motion of a periodic pair in metres.
- **One geometry code for all three programs.** The new crate `mesh-query` holds what FoehnCraft, KoflCraft and MurmelCraft all need to judge a triangle surface: exact side tests, search trees, nearest point, rays, the winding number (what is inside, for broken surfaces too), signed distance and the STL reader. It came from FoehnCraft with its accuracy tests, gives the same numbers bit for bit and depends on nothing. FoehnCraft and MurmelCraft take it over next.
- **Cavities are judged right wherever they lie.** `kofl heal` and `kofl mesh` called a sound cavity wrongly wound when an edge of the body stood in line with it, because one ray decided. The winding number decides now.
- The surface check finds crossing triangles on all threads (1 million triangles: 1.5 s instead of 2.5 s), and ASCII STL files are read by their words, so capitals and files on one line are accepted.
- **More of KoflCraft on the crate `mesh-query`.** The gap finder, the caps,
  the shells and the porous housings had search trees, rays and inside tests of
  their own; they use the ones shared with FoehnCraft and MurmelCraft now,
  with the same answers up to rounding. Sides and distances of a porous housing
  take half the time or less, and closing an opening with many wall triangles
  no longer tries every one of them for each point.
- **A duct is meshed whatever the angle of its sharp edge.** A duct with two walls that meet at 40.01° to 45°, and most ducts with a sharper edge, stopped with `MESH006` ("the wall could not be recovered in the volume mesh: it needs more than 50000 extra points"): of 26 ducts with an edge of 20° to 90°, 13 got no mesh, and now all 26 do. Where such an edge ends at an inlet or outlet, the rim of the opening is cut as fine as the wall beside it asks in the gap, the wall layers on the rim give way with the wall (the way of a rim point along the opening is held to the share of the gap the layers take), the points inside the opening move with their rim, and the wall beside the rim slides along with it. Nothing is to set.
- Where a duct with a sharp edge was meshed before, its mesh is better: at 40° 973 faces steeper than 70° instead of 2,689 (FoehnCraft's count), in 9,769 cells instead of 10,613. Its wall mesh takes longer (13 s instead of 8 s).
- Meshes without a gap at the rim of an opening are as they were; STEP assemblies set no size by gaps and are unchanged.

#### STEP assemblies

- **Wall layers at the tip of a sharp wedge of fluid.** Where two walls
  of a fluid meet at 45° or less (a valve plug on its seat, a duct with
  a sharp edge), the wall layers along the tip keep a height, the one
  their neighbours on the wall have. Before, the layers there were
  squeezed to nothing and the build ended with "cells fail the solver
  rules (pyramids ...)".
- **Names of fluids in a STEP assembly.** A fluid is named by the word
  its caps share also where a cap counts its kind after the role:
  `water_inlet`, `water_outlet_a` and `water_outlet_b` close `water`
  (before: `space_1`). A second space with the same word, as the outlet
  side of a closed valve, is `water_2` (before: `space_2`).
- **A contact on a sphere is refused by name.** Two bodies whose faces
  cover one sphere all round (a ball in its socket) are named in the
  problems of `domain.bodies` and in the refusal of `kofl mesh`; before,
  the ball was listed as touching over its whole surface and the refusal
  named only a body that is not closed. Contacts on a sphere are not
  joined yet.
- Six more small STEP assemblies in `test-fixtures/step-assemblies`
  (flanges with a gasket, a finned tube across a duct, a valve open and
  closed, a T-piece, a ball in a socket), with tests and with what each
  gives today in the list there.
- **Bodies that touch on a sphere join.** A ball in its socket, a pin
  with a round end in a round hole and the ball of a ball valve in its
  seat share their part of the sphere in `domain.bodies`, in the flow
  space of an assembly and in the mesh of `kofl mesh`, also where the
  faces of the two bodies cover the sphere all round. Before, such an
  assembly was refused. A ball valve is meshed open (body, ball, water)
  and shut (the water in two zones that end at the ball, the shut bore of
  the ball a closed zone of its own).
- **The inside test of a sphere face with its poles inside.** A sphere
  face whose seam ends at a pole inside the face (a ball with a bore
  through its seam, as a CAD kernel writes it) was read as lying outside
  its own loop; a point of its upper half was "6 mm from the face". It
  is read right now.
- Four more small STEP assemblies in `test-fixtures/step-assemblies` (a
  ball between two sockets, a round pin in a round hole, a ball valve
  open and shut), with tests.
- **Every zone of a STEP assembly is held to the volume of its body.**
  `kofl mesh` checked the mesh of an assembly against the exact CAD
  faces of its outer boundary only, so a small round part inside the
  others could miss its volume unseen (a pin of 5 mm radius in a block:
  0.37 % small). Now the surface is meshed finer where the cells of a
  zone would miss `advanced.max_relative_geometry_error` (0.2 %), the
  finished mesh is checked zone by zone, and `mesh-evidence.json` gives
  every zone its `cad_volume` and the difference `volume_error`. The
  report names the zone that asked for the finer surface
  (`scaffold.build.wall_tolerance`). Assemblies with small round parts
  get more cells (the pin's: 4,565 in place of 2,225).
- **A cap that cannot get better no longer keeps the others off.** Where
  the surface of an assembly is meshed again for a patch area, a miss
  that the finer surface does not shrink (a small round cap that keeps
  its rim points) is left out from then on. Before, it ended the tries
  for every patch: the outlet cap of the valve fixture stayed 0.35 %
  small, and is within the limit now (64,227 cells in place of 47,822).
- **Only the faces of what asks are meshed finer** (MD-14). A zone of a
  STEP assembly that would miss the volume of its body, or a patch that
  misses its area, gets a finer chord tolerance on its own faces; the
  other faces keep their triangles. Before, the whole surface was meshed
  finer: the valve of the fixtures has 49,105 cells in place of 64,227,
  the tee 34,619 in place of 50,139, two tubes in a block 44,660 in
  place of 61,519. The volume inside the outer boundary asks for nothing
  of its own any more: it is the sum of the zones, each held to its
  body.
- **`advanced.tolerance_of`**: the chord tolerance of single zones and
  patches of a STEP assembly, by name. A build writes what it tightened
  into `settings.json` (`{"pin": 2.21e-05}`) and lists it in the report
  (`scaffold.build.wall_tolerance.finer`), so a build from the written
  settings gives the same mesh at once; `advanced.tolerance` stays as
  chosen. The table can be written by hand: a zone or patch named there
  keeps its value.
- **A patch of a STEP assembly is judged by the faces its cells will have (MD-14).** A cap or a wall patch whose area missed the exact CAD faces by more than `advanced.max_relative_geometry_error` (0.2 %) had its faces meshed again at a finer tolerance, and the area that decided was the one of the flat surface triangles. The faces of the cells have the middles of the triangles' edges as corners too, on the exact faces and edges: the rim of a round cap has twice the points, and the cap a quarter of the miss. The patch areas are now forecast from the surface mesh as the cells will hold them, as the zone volumes are, and that forecast decides. Small caps no longer ask for a finer surface that the mesh does not need: the valve of the fixtures is meshed with one surface in place of two (47,822 cells in 25 s, 49,105 in 35 s before), and its written `settings.json` has no `advanced.tolerance_of` for its caps. The forecast agrees with the finished mesh to 0.0005 % of a patch area on the fixture assemblies (0.003 % with swept solids). Settings written by an earlier build that name a cap in `advanced.tolerance_of` keep that value and give the mesh they gave.

#### Swept plates and tubes, cells at walls

- **A solid that is thick along its sweep gets rows that fit its rim edges (MD-24).** Swept prisms (`mesher: thin_prisms`) had three rows whatever the way of the sweep. A block with bores, thin between its walls but swept along the bores, then carried needle faces on its sides, and the tube walls and fluids beside it stood on them: `two_tubes_in_block.step` with block and tube walls swept, as `domain.propose` suggests, was valid with 56,005 faces above 70 degrees. A sweep now has as many rows as keep a row at most 1.5 times as tall as the edges on the rim of its start face are long, and at least three: that mesh has 33 rows in the block, 81 such faces, 49,944 cells in place of 80,164 and takes 20 s in place of 112 s. Thin plates, tube walls and gaskets keep three rows. `domain.propose` names the way and the rows of such a solid in its reason and counts it apart in its notes.
- **The surface mesher leaves no short piece on a line where it splits an edge.** Its rule that keeps sharp edges in the tetrahedra (no facet apex in the diametral ball of a feature edge) split an edge at the foot of the apex, also when the foot was close to an end. On a heat exchanger meshed finer this left a rim edge of 0.33 mm beside edges of 2.1 mm on a baffle; the swept tube beside it had six columns cut into sectors, with 35 inner faces above 70 degrees. Where the foot is in an outer fifth of the edge and the middle frees the apex as well, the edge is now split in its middle: no swept column of that mesh is cut, and its swept solids have no inner face above 70 degrees (worst 68 degrees, 85 before). Other meshes change little or not at all (of 23 test assemblies at default sizes one, by 80 cells).
- **Swept tubes through swept plates at default sizes.** Where a swept tube passes through a swept plate its cells stand on the strips of the plate's hole, and on a strip much narrower than its row is high they had faces above 70 degrees; the corners the cells share on a strip now lie near the middle of each quadrilateral, square to its diagonal. Heat exchanger of the fixtures at default sizes with all twelve solids swept, read back by FoehnCraft: 28 tube cells with a face above 70 degrees where there were 92, four of the seven tubes with none.
- A plate with two free ends starts its sweep from the end with clearly more points on its rim (over a tenth more), and a point exactly one edge from the sweep counts as reached: the outlet tube sheet of the heat exchanger, refused before, is swept. The water in the tubes has more steep cells inside a swept sheet than inside one that is not (166 and 297 against 9; 3,129 of 432,885 water cells in all where there were 2,474), an open point named in `docs/mesh.md`.
- `swept_cells` in the report counts a face above 70 degrees per pair of cells, all the pieces they share taken as the one face the solver file has; it counted every piece on its own and so too many (98 where the file has 92 cells).
- **Fewer steep cells beside every wall: the points inside stand closer to the wall's own.** Beside a wall triangle the interior of the tetrahedral scaffold is spaced at 0.8 of the triangle's mean edge, and at 1.2 times its shortest edge where that is less (never below half the mean edge). Spaced by the mean edge, the inner points stood up to 1.6 times as far apart as the wall's points; one inner point then faced a dozen wall points, its cell passed through itself and was split, and the pieces had the steep faces. That was the cause of the steep water cells inside a swept tube sheet. Heat exchanger of the fixtures at default sizes with all solids swept, read back by FoehnCraft: water cells with a face above 70 degrees 3,129 to 2,218, air 2,245 to 1,925, housing 144 to 57, faces above 70 degrees in the whole mesh 3,939 to 3,038; inside the two tube sheets 166 and 297 to 77 and 182. At the coarse sizes of the recipe: water 2,187 to 1,054, whole mesh 1,956 to 1,214.
- Most polyhedral meshes have 1 to 8 per cent more cells (the heat exchanger at default sizes 1,232,130, not 1,183,050); cell counts quoted for older meshes are that much lower than a new run.
- What is left inside the tube sheets sits over a few very narrow strips, where the surface mesher splits a rim edge of a plate's hole right beside a close point of the tube; not mended here (research/thin-swept-prisms.md).
- **A sharp edge that ends at an opening no longer stops the mesh by chance.** Where the wall layers are squeezed at the rim of an inlet or outlet, the points inside the opening now give way with their rim. They moved their whole way before, past squeezed neighbours, and a cell beside the opening stayed turned over: a duct with two walls at 40 degrees then ended with "inverted scaffold tetrahedron after wall offset" for some heights and not for others that differ in the last digit (2 of 40 with the closer inner points of this change, none of 40 before it, none of 40 now).
- The command-line tests show the error of a call that failed, not `null`.
- **Swept tube walls without steep cells, and less of them in the water inside a swept tube sheet.** In an assembly a rim edge that has to be split beside a close point of another body (the hole of a plate beside the tube that passes through it) is split as near to its middle as that point allows, not right beside it. The very narrow strips this left on a plate's hole, and their image on the tube's bore, are gone. Heat exchanger at default sizes with every tube, sheet and baffle swept: no tube cell has a face above 70 degrees any more (28 before), 2 columns of the tubes are cut (14), the water has 1,641 such cells of 445,171 (2,218), 70 and 52 of them inside the two tube sheets (77 and 182), and the whole mesh 2,453 such faces (3,038). Single parts from STL keep the split they had.
- **A plate that cannot be swept from one end is tried from the other.** A plate with two free ends cut into as many faces can start from either; a sweep that is refused from the end it would start from is now tried from the other before the plate is given back to polyhedral cells. `from` in `swept_surfaces` says which end it started from. The inlet tube sheet of the heat exchanger needed that.
- The heat exchanger at default sizes without swept solids now has 777,104 cells and holds 4.7 GB at its peak (730,441 and 4.1 GB before the closer inner points of the last change).
- A wall shared by a fluid and a meshed solid keeps one polygon prism per point and layer also under a very thin first layer: the coarse heat exchanger has 217,000 cells in place of 368,000 (269,000 in place of 434,000 with swept tubes), with fewer steep faces.
- Where parts of an assembly are left out of the mesh, or a single part has walls that bulge into the fluid under a thin first layer, a layer column is cut into two to four slices in place of about six cells: both fluids of the coarse heat exchanger have 235,000 cells in place of 333,000, with fewer steep faces.

#### Memory and speed

- **The heat exchanger meshes at the default sizes, and every build needs less memory.** The shell and tube heat exchanger of the fixtures, meshed with no size set by hand, was stopped by the system at 12 GB on a machine with 15 GB. It now gives 730,441 cells in 15 zones in nine minutes with 9.5 GB at the peak, every zone within 0.15 % of its CAD volume, and FoehnCraft reads it as valid. The meshes themselves do not change (the same file, bit for bit). Three parts of the polyhedral build are smaller: the corner pieces of the scaffold tetrahedra lie in two flat tables (they were three lists each in a list per vertex, 3 kB per tetrahedron); the tables of the build are freed before the last check; and the faces of the cells move into the hand-off mesh where they were copied twice. The coarse recipe mesh of the same model goes from 3.8 GB to 2.6 GB. With `--paraview` or `--gmsh` the hand-off still works on a copy, because those files are written from the cells at the same time.
- **The trace of a build tells its memory.** With `KOFL_TRACE=1` every stage line ends with the memory the process holds (`kofl trace: dual first check: 8.29 s, 2.56 GB held`; on Linux).
- **Half the memory for a large assembly.** `kofl mesh` holds 4.1 GB at the peak for the heat exchanger of the fixtures at default sizes (730,441 cells) where it held 9.5 GB, and 5.5 GB in place of 11.4 GB with swept tube walls and plates; the coarse recipe mesh of the same model goes from 2.6 GB to 1.3 GB. The meshes themselves do not change (the same file, bit for bit), and a run takes the time it took. A cell keeps its faces in one block of memory where every face was a list of its own; the corner pieces of the dual and the face table of the cell check use 32 bit numbers; the hash maps of the check fit the faces where half of their places were empty; and tables of the build go when they were last read ([note](research/mesher-memory.md)).
- A mesh can have 4,294,967,295 points at most, since a cell numbers its points with 32 bits; `kofl mesh` refuses more.
- **The hand-off to FoehnCraft is made five times faster.** The faces of all cells are kept in one block of memory, the two cells of a face are found by its lowest vertex, and the work is shared out among the processors. The heat exchanger at default sizes (777,104 cells) takes 7 s in place of 38 s for its hand-off mesh and holds 3.4 GB in place of 4.1 GB meanwhile; the quality numbers of the evidence file take 6 s in place of 20 s. The mesh file is the same, bit for bit. The most memory a whole build holds is as it was (4.7 GB, while the core cells are made).
- All cells of a mesh together can have 4,294,967,294 face corners at most; a larger mesh is refused by name.

#### Automatic blocks and ICEM blockings

- `--plan` blocks a passage of a wheel whose vane is swept back, cut
  along two curved faces that follow the vane (BS-24, BS-26, BS-32).
  `patch.propose` pairs the two curved cut faces: faces that are no
  planes, have the same neighbours, do not meet and have the vane
  between them, the axis read from the walls of revolution they end on,
  and one of them, turned by a whole fraction of a turn about it, lying
  on the other within 0.5 % of its size; they come out as `periodic_1`
  and `periodic_2`, so from the bare surface only the inlet and the
  outlet are named. The stack reads the cut line at every station from
  the first cut face and lays its blocks between that line and its
  turned copy. A ring corner now lies between two section points, where
  the wall has turned 45° from the nose's direction, instead of at the
  nearest point: the first grid no longer folds at the nose (the
  smoother took up to 15,000 steps there, now a few hundred), and the
  three passages before change a little (straight vane scaled Jacobian
  0.83 to 0.81, cambered 0.64 to 0.66 with faces at most 32.8° instead
  of 43.3°, radial 0.62 to 0.67). The made-up radial passage with the
  vane swept back by 45° (new test part `ducts::swept_vaned_sector`, the
  seventh part of the rough-blocking test kit, now 40 steps): 16 blocks,
  488 cells, gate good, scaled Jacobian 0.43; `--confirm` writes it and
  the wheel of eight (3,904 cells). The cells at the cut faces lean by
  about the sweep: the gate is good up to 50°, flagged at 55°, and at
  60° the cut faces of the test part are not paired. The flow of this
  part was not compared in FoehnCraft. Design note step 1c part 12.
- A blocked passage of a wheel has more cells from hub to shroud and,
  with a wall spacing asked, wall layers on the vane, the hub and the
  shroud (BS-06, BS-24). The span was counted with the cell size of the
  vane's outline alone (6, 6, 3 and 2 cells on the four passages of the
  test kit); it now has at least as many cells as the passage has from
  cut face to cut face past the vane (12, 15, 12 and 10; 4,224, 6,810,
  3,072 and 2,440 cells, the gate good as before with scaled Jacobians
  0.81, 0.67, 0.66 and 0.43). With `layers.first_height` in the
  settings (`layers.growth` for the growth, 1.25 without) the ring
  round the vane takes the cells that grow from that height across it,
  the lines that leave the ring carry the growth on until the even cell
  size is reached, and the span starts with that height on the hub and
  on the shroud; the report's `cells` names `cut_to_cut` beside `span`,
  and the gate's `wall_spacing` the height asked, the median and the
  largest first cell. On the test kit (now 48 steps, about four minutes)
  no first cell is more than a quarter taller than asked, and their
  median is the height asked on the straight and the cambered vane
  (0.030 of 0.03) and lower on the radial ones (0.032 of 0.04, 0.048 of
  0.08), where the ring is thinner than its cells at that height in
  places and keeps even cells there. Straight vane 11,136 cells, scaled
  Jacobian 0.81; cambered 17,424, 0.51; radial 24,640, 0.59, all good.
  The passage with the vane
  swept back by 45° is only flagged with layers (16,672 cells, 0.34 at
  a corner of the sharp tail on the hub): its blocks lean at the cut
  faces as before, and the layers leave less room for it. A first height
  the ring cannot hold (the ring is 5 % of the chord thick) gives layers
  on the hub and the shroud only. No flow was computed on the new grids
  in FoehnCraft. Design note step 1c part 13.
- **A round T-junction is blocked automatically**: `kofl mesh PART PLAN
  --mesher block --plan` finds a straight round pipe with a branch at a right
  angle in the STL and proposes its blocks, 27 for a half model with a
  symmetry plane and 54 for the full part, also when the edge between the
  pipes is rounded (gallery and recipe 293).
- A blade passage whose vane has a sharp tail swept back between curved
  cut faces gets a layout of its own, by itself: `ring_h_swept_tail`,
  21 blocks (BS-24, BS-25, BS-26). With the ring and ten H blocks the
  cells at the cut faces lean by about the vane's sweep; in the new
  layout the ring ends at the trailing edge, a wake line runs from the
  edge straight to the outlet, the lines behind the tail stand square on
  the cut faces, and the triangle this leaves behind the tail is filled
  by three blocks round a centre point. On the test kit's passage with
  the vane swept back by 45° the gate reads a scaled Jacobian of 0.47
  and faces leaning at most 37.1° (0.43 and 54.0° before; 3,047 cells
  for 2,440), and with wall layers the passage is good (0.51, was
  flagged with 0.34), so the kit now passes that step on good only. The
  wall cell at the tip of the tail stands at 0.102 for the 0.08 asked
  (0.082 before), and the kit's limit for the tallest wall cell is now
  30 % over the height asked, not 25 %. The
  same part swept back by 50° and 55° is good (0.48 and 0.50 in about
  10 s, was flagged with 0.39 and 0.33 after a minute and a half), with
  wall layers too (0.51 and 0.50, was 0.31). The layout is taken
  wherever it fits at every station, on that part from a sweep of 15°,
  and its scaled Jacobian is no worse than that of the ring and ten H
  blocks anywhere there. The proposal names both layouts under
  `alternatives`, `mesher.layouts` chooses either by name
  (`{"0": "ring_h"}`), a choice that does not fit is refused with the
  reason, and a passage whose swept-tail layout does not pass the gate
  is proposed with the ring and ten H blocks as before. Not covered: a
  strongly swept vane with a round or cut-off tail and a passage whose
  outlet lies far behind the tail keep the ring and ten H blocks; the
  nose, which now holds the worst cells, has no layout of its own; where
  a cut face meets the outlet at a constant radius no cell is better
  than the cosine of the sweep; at 60° the test part's cut faces are
  still not paired. No flow was computed on the new grids in FoehnCraft.
  Design note step 1c part 14.
- A blade passage whose cut faces lean by 40° or more at the vane's
  nose gets a layout of its own, by itself: `ring_h_swept_nose_tail`,
  40 blocks, with the layout of a swept tail behind the nose (BS-24,
  BS-25, BS-26). With the layouts so far the lines ahead of a strongly
  swept nose run nearly along the vane and the first grid folds; in the
  new layout the nose's line stands square on both cut faces, a cross
  line joins the cut faces further up the passage where they lean less,
  and between the two lie a triangle of blocks round a centre point and
  a row of blocks set off by one. On a new made-up radial passage with a
  round nose (`swept_nose_sector`, the test kit's eighth part at 65°)
  the gate is good with the nose swept back by 55°, 60°, 65° and 70°
  (scaled Jacobian 0.45, 0.42, 0.46 and 0.45 in 4 to 9 s; before:
  flagged with 0.37 at 55°, and from 60° no grid, its corners still
  folded after a minute), and with wall layers of a first height of
  0.08 too (0.53, 0.50, 0.45 and 0.42). Below 40° the passage keeps the
  layout of a swept tail, which does as well there with 21 blocks; the
  seven earlier parts of the test kit are unchanged. The proposal lists
  the layouts a passage can have under `alternatives`; a layout chosen
  by name that does not fit is refused with the reason and the layout
  the passage gets by itself, and one that does not pass the gate is
  now refused with its name and the gate's number. Not covered: a
  strongly swept nose ahead of a round or cut-off tail (the layout
  carries that of a swept tail), a passage whose inlet lies close to the
  nose, and a vane that runs into hub or shroud through a fillet. No
  flow was computed on the new grids in FoehnCraft. Design note step 1c
  part 15.
- **ICEM import: split blocks keep their shape.** `icem.import` places the
  vertices that only a split block lists along their lattice lines, with the
  layout of a parallel listed line, on the tied `.tin` curve and, on the
  boundary, on the nearest `.tin` surface. Curve points are chained by their
  edges, and a curve piece that runs back and forth is refused.

#### Motion bundles

- **Valves that close in a motion bundle** (format 0.4, MOT-25, first part of
  stage KE3): with `"closed": {"from": …, "to": …}` the valve of the generated
  case `valve_in_pipe` rests at its smallest lift and the mesh is cut along the
  edge of the port, so no face joins the port to the pipe and no gas can pass.
  The events that close and open it hand every cell over as it is. The index
  names the seals, the regions they separate and what every event does to them
  ([motion-bundle.md](docs/motion-bundle.md), section 6a), and `kofl motion
  check` holds them against the meshes. Every bundle now says 0.4; 0.3 and 0.2
  are still read, and FoehnCraft reads 0.4 from its engine stage EN2 on.

#### Quick start

- **Quick start: from an STL to a mesh, a flow and a picture** ([docs/quickstart.md](docs/quickstart.md)).
  A pipe junction with two inlets and a symmetry plane is meshed coarse and
  then finer with the same wall layers, by hand and with an AI assistant
  (journal in `examples/agent/quickstart/`), with help for the usual setup
  problems. It is the middle part of a chain with MurmelCraft and FoehnCraft.

## 1.0.0 (2026-12-24) – from a CAD assembly to one mesh of fluids and solids

**In one paragraph.** KoflCraft 1.0.0 meshes CAD assemblies. A STEP file
with several parts becomes one mesh in which every fluid and every solid is
a cell zone of its own and neighbours share the faces of their contact, with
the walls on the exact CAD faces and thin plates and tube walls as swept
prisms. The fluid does not have to be drawn: the flow space is found from
the openings of the metal parts and kept in a readable file with a table of
regions. Block grids no longer have to start from a template: for bent and
stepped pipes, parts of revolution, their sectors, and passages of vaned
wheels KoflCraft proposes the blocks, shows them and grids them after your
confirm. Porous structures, connected part meshes from Fluent files, ICEM
CFD blockings and a finned pipe from parameters are new as well. The files
that MurmelCraft 1.0.0 writes for KoflCraft need this release.

### Highlights

- **STEP assemblies as one mesh**: `kofl mesh part.step out` makes a zone of
  every solid and of every closed space between them. The shell and tube
  heat exchanger of the fixtures (13 solids, water and air) has 15 zones and
  63 shared contacts, and FoehnCraft reads the mesh as valid
  ([recipe 254](docs/recipes/polyhedral.md)).
- **Thin plates and tube walls as swept prisms**: three cells across the
  thickness, joined face by face to the cells around them. The table of
  regions (`domain.propose`) suggests where, with the reason.
- **Flow spaces** (`kofl flow find`, `propose`, `check`): the space inside
  metal parts, one per fluid, from openings that are found and ranked; gaps
  between parts closed or kept one by one. `kofl mesh part.flow.toml out`
  meshes the fluid alone or the fluids and solids together
  ([recipes 253, 256 and 269](docs/recipes/polyhedral.md)).
- **Automatic rough blocking** (`--mesher block --plan`, then `--confirm`):
  blocks for ducts of any section, closed coils, sectors, half models and
  whole parts of revolution, stepped chambers, and one passage of an axial
  or a radial vaned wheel, written with matching periodic faces or as the
  whole wheel ([recipes](docs/recipes/block.md)).
- **Several materials in one block mesh**, with a **finned pipe** from
  parameters and its FoehnCraft case
  ([gallery 242](docs/gallery/block.md)).
- **Porous structures** (`kofl porous`): TPMS lattices and honeycombs with
  walls and cells that change across the part, joined into an STL or STEP
  housing as one closed solid ([docs/porous.md](docs/porous.md)).
- **Meshes from other programs**: `mesh.connect` joins Fluent part meshes,
  with conformal, imprinted or sliding interfaces; `icem.import` takes over
  an ICEM CFD blocking.
- **Feature lines and heal**: the mesh follows the lines you keep, narrow
  rings are resolved, blind gaps are capped, and every polyhedral run writes
  a report ([docs/feature-lines.md](docs/feature-lines.md)).
- **Shared crates** for STEP, flow spaces, feature lines, blockings and
  porous structures, so MurmelCraft shows what KoflCraft meshes.

### What 1.0 promises

- Every 1.x version reads the files and settings that 1.0.0 reads and
  writes. A file format may gain optional entries under a new minor version
  of the format; an older KoflCraft refuses such a file.
- Meshes are not frozen: cell counts and cell shapes may change from one
  version to the next.
- 1.0 is no claim that every feature is finished. The
  [status page](docs/status.md) grades each one, and most are graded
  *partial*: they work on the named test cases, with the gaps listed there.

### Upgrading from 0.6

- `kofl mesh` on a STEP file with several solids, or one solid with caps,
  now meshes all of them with the fluids between them.
- Block grids with a wall spacing change a little: the spacing now holds on
  every grid line, and the two-sided law makes its end cells as long as
  asked. The boundary faces of a cell on one patch are joined per flat side,
  so face counts of polyhedral meshes change.
- Meshes with settings from 0.6 can differ in their cell counts, because
  wall recovery and the refinement beside coarse walls were corrected.
- The MCP server asks for a person's approval only above much higher limits
  (files of 1 GiB, 5,000,000 facets, 5,000,000 cells, 8 GiB of output).
- The Kraxn files on the release no longer carry a version in their name.

### Known limits

- Contacts between parts are joined on planes, cylinders, cones and spheres
  from a flow space file, and on planes and cylinders from a STEP file with
  caps; not on tori and free-form faces. Parts that overlap are refused.
- The heat exchanger is verified at coarse sizes; at the default sizes it
  needs more than 15 GB of memory. The fluid inside swept tubes keeps more
  steep cells than with polyhedral tube walls.
- Rough blocking does not block junctions, chambers off the pipes' axis,
  bodies in the flow or wheels with swept-back vanes; it lists them as not
  blocked, with the reason. It takes STL and surface files, not STEP.
- A porous structure is written as a solid; a mesh of it with its fluids is
  not built.
- ICEM blockings come over with straight edges, except those tied to a
  curve.

### All changes

#### Several materials in one mesh (STEP assemblies, regions)

- **Several materials in one block mesh.** Blocks of different `domain`s, water, metal and air for example, mesh into one conformal mesh whose zones share the faces of their contacts. The new `zones` of a block topology (version 1.2, tool `block.set_zone`) say whether each is a fluid, a solid or porous and name its material; the evidence (1.3) and the solver mesh carry both, and the report lists every contact with its area and names two fluids that touch.
- **Contacts keep their shape.** The surfaces between two domains stay flat and round to rounding under every block grid algorithm. Before, the elliptic and the variational grid moved their nodes like nodes inside one material, up to 0.1 mm on a pipe wall of 2 mm. A spacing asked for at a contact now holds on every grid line that leaves it, and the variational grid treats a contact between a solid and a fluid as a wall of the fluid. Block meshes with one domain are as before.
- **Finned pipe for conjugate heat transfer.** `block.template` has a new template `finned_pipe`: a piece of a pipe with fins, water inside and air across, as one mesh of hexahedra with the zones `water`, `metal` and `air` and periodic ends. The fins are equal ones by number or a list with an angle, a thickness and a length for each; `refine` makes the grids of a mesh study.
- **FoehnCraft case for several materials.** `block.template` with `case`, and `bc.skeleton` with a `topology` in place of a surface, write the case with one region per zone, the periodic pairs and the patch types. Every physical value stays a `TODO` line. The note on an outlet's pressure now says that FoehnCraft reads it as absolute.
- **The finned pipe, solved.** Recipe and gallery entry 242: from one tool call to a steady conjugate heat transfer run in FoehnCraft, with the filled-in case, its settings and pictures of the mesh and the temperature.
- **Several regions in one polyhedral mesh (`domains`, first step of M5b).** `kofl mesh` takes the new settings key `domains`: the regions of a model, each named by a point inside it with its kind (fluid, solid, porous) and material, and the contact surfaces between them as flat polygons or surfaces of revolution. The STL is the outer hull of all regions. The contacts go into the one tet scaffold, so the cells of two regions share faces and points on their contact; every cell gets the zone of its region, and the hand-off carries kind and material per zone and lists each contact with its faces and area. Wall layers grow in the fluids only, also on a fluid's side of a contact with a solid. `interface: internal` (default) welds each contact into interior faces, `patches` keeps two interface patches per contact. The finished mesh is checked against the settings: each zone has cells, the sides of a contact agree, and interior faces between two zones exist only where the settings have a contact between those regions. Cases: water beside a steel block, water beside oil, and water in a copper tube in a box of air (47,735 cells, three zones, two welded curved contacts, no inverted face). Contacts are given by hand for now; reading the bodies of a STEP assembly as regions is the next step. Not with `zones`, shells, `layers.yield_on`, the Voronoi or hex core, mesher auto or blocks; opening layers are left off.
- The solver-rule check of the polyhedral mesher judges layer cells at a welded interface as the hand-off joins them, and solid sides of a contact are left out of the layer collision and gap measures. Meshes without `domains` are unchanged.
- **The bodies of a STEP assembly, joined where they touch (M5b, step 2a).** The new tool `domain.bodies` reads a STEP file with several bodies and lists what a mesh with several regions starts from: every solid with its volume and the solids it touches, every contact with its area, every closed space between solids and caps (the fluids, named after their caps: `water` between `water_inlet` and `water_outlet`) with its volume, and what does not join (bodies that run into each other, open bodies). The contacts are found on the CAD faces themselves: faces of two bodies on the same plane or cylinder are cut along each other's edges, and the common area becomes one face with a solid on each side, so the triangles of two bodies meet point by point. The heat exchanger fixture gives 13 solids, 40 contacts within 0.2 % of the exact areas and the two spaces water and air in half a second. `kofl mesh` does not read the joined bodies yet; contacts on cones, spheres, tori and free-form faces are not joined. Method: [research/assembly-contacts.md](research/assembly-contacts.md); recipe 249.
- **One surface mesh for all bodies of a STEP assembly (M5b, step 2b).** The joined faces of an assembly are now meshed once on their exact CAD faces: a contact carries the same triangles for both of its bodies, and the line where a contact meets the free faces carries the same points for every sheet that meets there. The wall remesh learned to work on such lines (`RemeshOptions::complex`): an edge of three or more triangles is split and shortened with all of them. The closed surface of every solid and every fluid comes from the one mesh. On the heat exchanger (13 solids, 40 contacts, 2 fluids) the mesh is closed for all 15 at 10.9, 5.4 and 3.6 mm and lies within 0.4 mm of the CAD faces at 5.4 mm (61,195 triangles, 17 s). The deviation pass of the wall remesh measures a triangle once instead of up to eight times, with the same meshes to the bit. No command yet: `kofl mesh` does not mesh an assembly until the volume mesh from this surface is built. Method: [research/assembly-surface-mesh.md](research/assembly-surface-mesh.md).
- `kofl mesh part.step out` meshes a STEP assembly (M5b step 2c): a file
  with two or more solids is read as its joined bodies. Every solid is a
  `solid` zone named after its body, every space the solids and caps close
  a `fluid` zone; the contacts are meshed once and shared by the cells of
  both sides; each cap is a boundary patch with the role its name says and
  the outside of every solid a wall patch `<body>_wall`. No `domains`
  settings are needed. Verified on assemblies of boxes so far.
- Fixed: where three regions meet along a line, the weld of the contacts
  left two of the three copies of a point apart, and the hand-off refused
  the mesh.
- The shell and tube heat exchanger of the fixtures meshes end to end from
  its STEP file (M5b step 3): 13 solids, water and air as 15 zones with 63
  shared contacts, 576,852 cells at 5.5 mm, and FoehnCraft reads the mesh
  as valid (recipe 254).
- `domains.regions` in the settings gives a body or space of a STEP
  assembly its kind and material by name (`tube_*` for every tube; the
  exact name before a pattern, a longer pattern before a shorter one). A
  body made a fluid grows wall layers. `settings.json` of a run lists
  every region with its kind and material. `domains` is no longer refused
  with an assembly; `point` and `contacts` are.
- Fixed: the curved outside of a solid without layers stopped the build
  ("may bend gently but not fold"). A closed piece of wall that never
  moves in the layer build is left out of that check.
- The surface mesh of an assembly is made again at a smaller tolerance
  (as the wall of one body is) when its outer boundary misses the volume
  or a patch area of the start mesh by more than
  `advanced.max_relative_geometry_error`.
- Added: the table of regions of a STEP assembly (`kofl call
  domain.propose`). One row per region, every solid body and every closed
  space: kind, material, the mesher suggested for it with the reason in a
  sentence, wall layers and the regions it touches with their areas. A
  fluid gets polyhedral cells with layers, a solid polyhedral cells, a
  thin solid swept prisms. A row is changed by its name or a pattern
  (`regions`, the same list as `domains.regions` of the settings), and
  the answer carries that list for every region, ready as the settings
  file of `kofl mesh`. The thin mesher is not built yet: the table says
  what `kofl mesh` builds for such a row today.
- Added: `domain.bodies` measures the thickness of every solid on its own
  surface (the largest ball between opposite walls; of the heat exchanger
  3.0 mm for a tube, 6.0 mm for the housing and the plates) and lists the
  area each fluid wets on each solid, the name of each body's cell zone
  and the hull of the model.
- Added: the flow space file holds the table of regions (file version
  1.2; 1.0 and 1.1 are still read). `kofl flow propose` gives every solid
  part the mesher suggested for it (`polyhedral`, or `thin_prisms` for a
  thin one), its measured thickness and the reason, and every space a
  `[[fluid]]` row with its material and `polyhedral_layers`. `kofl flow
  check` lists the rows. This is the file MurmelCraft shows and edits.
  The solids of a flow space file are not meshed yet, and the thin mesher
  is not built.
- Added: `kofl mesh part.flow.toml` builds fluids and solids in one mesh
  from the table of regions in the flow space file (MD-06, MD-26). Every
  `[[solid]]` row has a line `meshed`: `true` makes the part a cell zone
  of the same mesh as the fluids, with the kind, the material and the
  mesher of its row (`thin_prisms` as swept prisms); `false` leaves it
  out, and its faces are walls of the fluid. All spaces of the file are
  meshed then, openings keep their names and roles. `kofl flow propose`
  writes `meshed = false`; `--solids` (`solids: true` of `flow.propose`)
  switches all rows on. This is the way for a CAD assembly without caps
  over its openings; the table can be edited in the file or in
  MurmelCraft. Heat exchanger of the fixtures with open nozzles, all 13
  parts: 15 cell zones, valid in FoehnCraft.
- Changed: the flow space file is version 1.3 (new key `meshed`). Files
  of 1.0 to 1.2 are read and mesh the fluid alone, as before.
- Changed: a body of a STEP assembly that touches nothing (a block that
  floats in a tank) is found in the space it lies in. It is a region
  inside the fluid, or with `meshed = false` a hole in it; before it was
  refused as a body that touches no space.
- **Small STEP assemblies with round parts** in
  `test-fixtures/step-assemblies` (shaft in sleeve, collar on shaft, L
  bracket, pipe, two pipes, tube in block, tube through plate, two tubes
  in a block), written by a CAD kernel with `make.py`. New fast tests of
  the join and of `kofl mesh` on them, among them the first fast test
  that sweeps a tube wall; the folder's README lists what each file gives
  today and the runs the mesher still refuses.
- Added: two solids with a closed gap between them are meshed together
  from a flow space file (MD-06). With both parts switched on
  (`meshed = true`) and the gap closed, the filling of the gap is part
  of one of the two, and the parts share their faces there. The filling
  goes to the part whose faces at the gap are the smaller (the wall with
  the hole, not the pipe through it), so that no strip as narrow as the
  gap is left in the mesh. A part with a filling is not swept and the
  report says why. Before, this case was refused.
- Changed: a CAD edge is a line of the surface mesh of an assembly only
  for the faces that are meshed; a face that is left out no longer keeps
  the edge.
- Added: fixture `test-fixtures/step-assemblies/duct_gap.step`, a duct of
  four plates whose roof lies 2 mm above its side walls.
- Fixed: a STEP file with one solid and caps (a pipe with a surface body
  over each end) is meshed as the solid and its fluid (MD-06). Before, a
  file was an assembly only from two solids on, and such a file was
  refused with "the start mesh of the faces is open".
- Changed: a flow space file with a solid that is meshed counts as an
  assembly when the settings are read.
- **A STEP assembly is held to its exact CAD faces.** The areas and the
  volume `kofl mesh` checks an assembly against were those of its own
  start mesh; they are now measured on the CAD faces of its outer
  boundary, and the wall is meshed again at a finer tolerance where it
  misses them. Small round ports (caps of 6 and 7 mm radius) pass the
  default 0.2 % without a looser `advanced.max_relative_geometry_error`.
- **Swept prisms: a column is cut where it would tangle.** A column of
  prisms over a point whose triangles leave a corner turned in (a tube
  wall), or beside a neighbour whose cell would meet it in two places, is
  cut from the point into sectors; before, such a tube ended the run with
  tangled cells, "cells fail the solver rules after the edit" or "share
  faces that do not merge into one polygon". The report of a swept solid
  says so in `columns_cut` and `cells_from_cuts`. The collar on a shaft,
  the sleeve round a shaft and the tube in a block of
  `test-fixtures/step-assemblies` are swept with the default settings.
- **A contact between two solids keeps its edges.** Where such a contact
  turns round an edge (a block in the corner of a bracket), the cell
  round the edge is split, one part per plane; before, one bent face per
  cell pair cut the edge off (783 mm² of 800 on `l_bracket.step`). The
  flat faces of the contact and the volumes of both solids are exact now.
- **Regions that touch nowhere are meshed in one mesh.** A flow space
  file with several spaces is meshed with all of them, a cell zone each
  with its own inlets and outlets, also when no part is switched on (it
  was refused until a space was named; `--space` still meshes one alone).
  Groups of regions with a part left out between them, and bodies of a
  STEP file that lie apart, are meshed too. The report lists the groups
  (`domains.groups`), and with more than one the answer of `kofl mesh`
  begins with them, so that a gap that was not meant shows. Heat
  exchanger of the fixtures with all its metal left out: two fluids,
  329,528 cells in a little over two minutes at coarse sizes.

#### Thin plates and tube walls as swept prisms

- Added: the table of regions checks whether a thin solid can be swept
  before it suggests swept prisms (MD-24): a plate between two parallel
  planes or a tube wall between two cylinders about one axis, read on the
  CAD faces. `domain.bodies` and `domain.propose` give `sweep` per solid
  (shape, exact thickness, direction, faces, or `refused` with the
  reason). A thin solid that cannot be swept (a housing with nozzles, a
  tank) keeps `polyhedral`, and its reason names the CAD face in the way;
  `kofl flow propose` writes the same into the flow space file, with the
  exact thickness of a swept wall. On the heat exchanger the seven tubes
  and five plates can be swept, the housing cannot. The thin mesher
  itself is not built; its plan is in `research/thin-swept-prisms.md`.
- Changed: the check whether a thin solid can be swept lives in the
  shared STEP crate now (`mesh_step::sweep`, before
  `mesh_engine::thin`), beside the CAD faces it reads, so the surface
  mesher below the engine and MurmelCraft can call it. Nothing changes in
  what the tools answer.
- Added: the surface mesh of thin solids that are swept
  (`mesh_algorithms::assembly_sweep`, thin swept prisms part 2). The far
  face of a plate or a tube wall carries the image of its start face,
  its side faces carry one strip per layer, and the free faces of the
  neighbours are zipped to the new points. A solid that does not fit
  stays as the free mesher made it, with the reason. `kofl mesh` does
  not call it yet: the cells follow.
- Added: thin plates of a STEP assembly as swept prisms (MD-24, thin
  swept prisms part 3a). A solid with `"mesher": "thin_prisms"` in
  `domains.regions` that is a plate gets three cells through its
  thickness, a column of prisms over every point of one flat face,
  joined face by face to the cells around it. The table of regions
  (`domain.propose`) says so for plates (`meshed_as: thin_prisms`,
  `summary.swept`), writes the mesher into the list for the settings and
  takes `mesher` per row. The report lists the swept solids
  (`swept_cells`, `scaffold.build.swept_surfaces`). A tube wall is held
  back and a plate the scaffold cannot keep is given back to the
  polyhedral cells, each with the reason; `thin_prisms` for a region of
  an STL is refused.
- Added: thin tube walls of a STEP assembly as swept prisms (MD-24, thin
  swept prisms part 3b). A tube wall with `"mesher": "thin_prisms"` in
  `domains.regions` gets three cells through its wall, a column of
  prisms over every point of its outside down to the bore, joined face
  by face to the cells around it. The tetrahedral scaffold keeps the
  two ends of a swept solid alike while it recovers the surface: it
  turns an edge and its image together, splits what is left on both
  ends at once and lets a solid go to the polyhedral cells when that
  needs too many points (report: `scaffold.build.mirrored_splits`,
  `mirrored_flips`, `turned_ties`). The table of regions
  (`domain.propose`) now says `meshed_as: thin_prisms` for tube walls
  too. Heat exchanger of the fixtures: all seven tube walls and five
  plates swept, 407,729 cells, valid in FoehnCraft.
- Changed: a cell beside a swept solid is checked with its wall faces
  joined into one polygon, as the mesh file holds them. A thin first
  layer cell on a curved bore could pass the mesher's check and be
  tangled in the file.
- Known cost: the fluid inside a swept tube gets the mesh of the tube's
  outside on its wall, pressed together. On the heat exchanger 3.7 % of
  the water cells have a face above 70 degrees, against 1.4 % with
  polyhedral cells in the tube walls. `"mesher": "polyhedral"` for the
  tubes keeps the old mesh there.
- **Swept prisms: tube and plate swept at once.** The volume check of
  the cells beside swept solids took them after their curved faces were
  joined and refused the mesh ("mesh volume differs") where little else
  was left; it takes them as built now. All small round assemblies of
  `test-fixtures/step-assemblies` are meshed with the settings
  `domain.propose` suggests.
- **A wall retry that cannot help is dropped.** Where a finer tolerance
  does not bring the wall of an assembly closer to its exact CAD faces
  (round caps whose rims are within the tolerance already), the first
  wall stands; the heat exchanger meshed its surface three times and took
  over twice as long.
- **Swept tube walls: fewer steep cells in the fluid inside.** The far
  side of a swept tube wall carries the triangles of the side it is swept
  from on another radius, and the cells over such squeezed triangles have
  faces that stand askew. The side a tube is swept from is now meshed
  with edges a little shorter along the axis, so that both sides share
  the squeeze; the row of the tube in `scaffold.build.swept_surfaces`
  names the aim as `start_edges` (`along_axis`, `round_axis`). Heat
  exchanger of the fixtures with twelve swept solids: 2,146 of 99,901
  water cells have a face above 70 degrees (3,630 of 98,791 before), at
  5 % more cells.
- **Swept prisms are judged as the solver file has them.** The file
  holds one face between two cells, so the small triangles a prism
  shares with one neighbour cell become one polygon there, and on a
  curved wall that polygon can fold over: the cell was sound in the
  mesher and tangled in the file. Two runs of the heat exchanger ended
  so after five minutes ("1 of 408971 cells are tangled ... no mesh is
  written"): a tube prism beside a baffle cell split in three, and a
  tube prism beside a swept baffle. The prisms of a swept solid, and the
  cells across them, are now judged with those pieces joined per pair of
  cells, and a column is cut into sectors only where a cell fails so.
  Both runs mesh; the first cuts one column in its seven tubes where the
  rules before cut 64 to 80 columns per tube.
- The checks of a single prism column no longer start threads (the
  swept prisms of the heat exchanger at a fine wall took 91 s, now 39 s).

#### Flow spaces of CAD parts

- **The flow space of a CAD part (FS-09 to FS-14, FS-18).** A housing drawn as metal can be meshed for the flow inside it without drawing the fluid first. `kofl flow find PART.step` lists its openings, each with a size, a rank (likely, possible, unlikely) and the reason; `kofl flow propose PART.step PART.flow.toml` writes the likely ones into a file one can read and change; `kofl flow check PART.flow.toml` says what the file makes: the CAD faces the fluid touches, its volume, its patches; and `kofl mesh PART.flow.toml OUT` meshes it. Bolt holes, screw holes and through holes for fasteners are told from the ends of the flow. An opening is given by its CAD edges, so it holds at every resolution. Each can get a straight duct in front of it (`extend_mm`), and a hole can be closed (`role = "wall"`). A hole nobody marked is a refusal that names the hole, its size and its place. The same four steps are the tools `flow.find`, `flow.propose` and `flow.check` and the `mesh.build` tool for an assistant. The housing of the heat exchanger fixture has its four nozzles, 11 of its 30 faces and 3.109 litres; seven made parts (elbow with flanges, valve body, manifold with oval outlets, port in a curved wall, funnel, ring duct, two channels) give the volume of the CAD kernel to 0.002 %. The search, the file and the caps are the new crate `mesh-flow`, shared with MurmelCraft.
- **STEP parts with several inlets or outlets mesh.** Such a file used to stop in the wall recovery. The mesh is now measured against the volume and the areas of the exact CAD faces instead of the start mesh's triangles (a circle of the start mesh is up to 1.1 % too small, and the mesher refined the wall in vain to meet that), rims lie on the exact CAD edges and a round rim gets at least 56 pieces, whatever the level. Openings may be rings. Opening layers (`layers.openings.count`) are off for a STEP file unless asked for; where they are asked for, their points stay on the exact faces and edges.
- **A 45° bevel of a STEP file no longer makes tiny cells.** A wedge of exactly the thickness rule's angle (every 45° chamfer of a CAD part) counted as a gap on some of its facets and not on others.
- **The starter case for FoehnCraft from a flow space file:** `bc.skeleton` takes `part.flow.toml` as its `surface`. The skeleton names `foehn flow CASE.toml --check`, the command FoehnCraft has, for the list of what is missing.
- **The flow spaces of an assembly (FS-15, FS-16).** `kofl flow` takes several solid parts together, by default all a STEP file shows. Parts that touch are cut along their contact (planes, cylinders, cones, spheres), so the spaces between them are apart where the metal is tight: the heat exchanger of the fixtures gives its air side (1,166,687 mm³, Gmsh 1,166,661) and its water side (1,483,856 mm³) in one call, the same with and without the caps the CAD file has. Each space has a name, the walls of each part are a patch of their own (`tube_center_wall`), and `kofl mesh PART.flow.toml OUT --space NAME` meshes one (`space` of `mesh.build` and `bc.skeleton`).
- **Gaps between parts are listed one by one**, with the two parts, the width and the place, to close (`state = "close"`) or to keep (`"keep"`); `kofl mesh` waits until each is decided. `--gaps close` or `--gaps keep` decides all at once, `--gap-limit` says how wide a gap is still listed. Parts that run into each other are refused with their names and the place.
- **`koflcraft.flow-space` 1.1:** `parts`, a `space` for every opening, `keep`, `[[gap]]`, `wall_per_part`, and `[[solid]]`, which keeps the name, kind and material of every part for heat transfer in the metal (not meshed yet). Files of version 1.0 still read. In `flow.find` and `flow.propose` a list `parts` takes the place of `part`; `kofl flow --part NAME` may be given several times.
- **A straight pipe through a larger space is a likely passage**, not a drilled hole.
- **A body that floats in the fluid is left out of the mesh.** A STEP domain with a hollow inside it (a ball in its cage) was refused; its inside is now told from the fluid by the way its surface looks.

#### STEP files

- **STEP in a shared crate.** The STEP reader, the exact CAD surfaces and curves and the trimmed faces with their closest points move from `mesh-geometry` into the new crate `mesh-step`, which depends on no other KoflCraft crate (only `step-io`, MIT or Apache-2.0), so MurmelCraft can use the same code unchanged. Block grids on STEP faces and `step.inspect` give the same results as before.
- `kofl mesh` reads STEP files (`.step`, `.stp`): the patch tools work on
  their start mesh, every CAD face goes whole to one patch, and the
  polyhedral wall is remeshed onto the exact CAD faces and the curves of
  the CAD edges it follows; `report.json` measures the wall against the
  exact faces (STEP route 2, STP-05/STP-07).
- **STEP problems as heal items.** `mesh_step::check` lists what a STEP model has that a mesh must know about (unshared, unmatched and non-manifold edges, edges off their face, narrow faces, short edges, open solids, faces the tessellation could not mesh, what the reader skipped), each with its CAD faces and edges; `match_edges` makes two edges that lie on each other one edge. With its feature `step`, `mesh-features` puts them into the one heal report as HEAL14 to HEAL22, with the triangles or edge points they lie on.
- **Watertight STEP tessellation.** The shared crate `mesh-step` tessellates the faces of a STEP file: every CAD edge is cut once and used by both its faces, each face is meshed in its parameter plane to a chord tolerance, and every triangle carries its CAD face number and every corner its (u, v). It is closed on every public STEP fixture; faces it cannot mesh in their parameter plane are listed by number with the reason. It is the start mesh for meshing on the exact faces (next) and MurmelCraft's picture of a STEP model.
- **STEP: a full cylinder with holes is triangulated right at every fineness.** A cylinder that goes all the way round, with nozzles cut into it, could be read with its holes a turn away from its outline: the holes stayed closed and the face pointed inwards. A single triangle of boundary points on one parameter line could also refuse a whole face. Both showed in the heat exchanger fixture cut at 10 degrees, where a porous structure then filled only its nozzles.
- **STEP: you set how finely the CAD faces are cut** (STP-05, FS-05, FS-06): `resolution` is `coarse`, `normal` or `fine` (within 1/500, 1/2,000 and 1/10,000 of the model's size), with own values for the largest distance, the largest angle and the longest edge on top. `patch.init`, `patch.propose`, `patch.detect_ports` and `mesh.build` take it, `kofl mesh` has `--resolution`, and a patch map keeps the resolution it was made at (`koflcraft.patch-map` 1.2; a map at the normal one stays 1.0 or 1.1). A map used at another resolution is refused instead of naming the wrong faces. The mesh itself starts from the normal resolution at least and follows the exact faces at any.
- **STEP: rounded shapes close.** Faces that reach a pole (spheres, cone tips, the end of a capsule, a filleted box corner), faces without a border (a whole sphere or torus) and pipes whose holes leave no straight cut were refused or left open. Thirteen such shapes now close at every resolution with the volume the CAD program gives.
- **STEP: a triangle is measured against the exact face, edges included.** The deviation reported for a face left out how far its edges lie off it, and a face could come out coarser than asked. Fine resolutions are also faster: a part with many curved faces at 1/10,000 takes 0.5 s instead of 1.8 s.
- **STEP: broken files are refused with a message** (STP-08, FS-03): a file that was cut off or that makes the parser give up; a face whose edge cannot be followed is named, and an assembly stops at 100,000 placed parts with a note. A thousand files with one damaged entity are read in every test run.
- **STEP: colours, material names, cavities, hidden bodies and parts placed by mapped items are read** (STP-01, STP-03, STP-04, STP-13), and what the file holds besides is listed.
- **Closest point on a closed B-spline face whose loop starts on the seam.** The blend between an air nozzle and the housing of the heat exchanger is a B-spline surface closed round the nozzle. The closest point of that face came out on its seam, up to 31 mm away from the true one, because the start points of the search were evaluated one period above the surface's domain, where the evaluation clamped them to the seam. A closed B-spline is now evaluated periodically. The wall remesh on exact STEP faces left edges of a few micrometres on such a face; other faces are not touched.
- Added: the wall corners of the polyhedral cells lie on the exact CAD
  faces of a STEP file. A cell's wall face has the middles of the surface
  edges and the centres of the surface triangles as corners (five of six
  wall points); they lay on the flat triangles and now go to the closest
  point of the exact faces, along a CAD edge to its curve, with every
  layer row over them and alike on both sides of a contact between two
  bodies. A move with which a cell would fold is taken back; a mesh that
  fails its checks with the moves is built with flat wall faces and says
  so. STEP elbow: volume 0.158 % to 0.033 % off the CAD, port area 0.094 %
  to 0.023 %. Heat exchanger: opening areas 0.65 % to 0.16 % off, faces
  above 70 degrees 2,732 to 1,871, and 362,677 cells instead of 567,581,
  because layer columns on concave walls now merge into polygon prisms.
  `report.json`: `scaffold.build.wall_corners` and `wall_corners`.
  `"advanced": {"flat_wall_faces": true}` keeps the corners on the
  triangles. Meshes of STL input do not change.

#### Automatic rough blocking

- **Requirements for automatic rough blocking.** `docs/requirements.md` v1.12 adds BS-22 to BS-36: a proposed block topology from a closed STL, a surface file or a STEP file (`kofl mesh PART OUT --mesher block --plan`, tool `block.propose`), built by the method skeleton, sections, sweep; one sector of a repeating part, written as the full part or with a periodic pair (new patch role `periodic`, hand-off FC-13); one proposal with named alternatives that the engineer confirms; a quality gate on the minimum scaled Jacobian (0.4 good, 0.2 minimum); solid parts without openings; synthetic fixtures only. Nothing is built yet. The design note `research/automatic-rough-blocking.md` holds the literature, the method, the test ladder and the decisions; the meshing guide names the plan and what to use until it exists.
- **Automatic rough blocking, first step: blocks for swept ducts (engine).** The pipe regions of an STL are proposed as a block topology (BS-22, BS-23): the stations of the sweep fill, a section layout carried along them (the O-grid for a round section, one block for a section with four sharp corners, the O-grid as its named alternative), spline edges through the stations, the wall faces tied to the STL's wall patches. A new segment starts at a mitre, at both ends of a bend, at both ends of a change of section, and every 30° of a bend. Each region passes the gate of BS-31 on a trial grid: `block.check`, the variational smoother without a fold, scaled Jacobian 0.4 good and 0.2 minimum; a region no layout passes, and every junction, chamber and body in the flow, is listed as not blocked with its reason. On scripted ducts the proposals have the blocks and the quality of the hand templates (pipe, elbow) and of the hand blocking of the square to round transition. Engine only: the tool `block.propose`, `kofl mesh PART OUT --mesher block --plan`, the picture and the confirm step follow. The sweep fill's stations are now a public step of their own (`fields::sweep::skeleton`), with no change to the swept meshes.
- **Automatic rough blocking: the command, the picture and the confirm step.** `kofl mesh PART PLAN_DIR --mesher block --plan` (tool `block.propose`) proposes the blocks of a pipe-like part from its STL or surface file and writes a plan folder and no mesh: `blocks.json` (a block topology marked as a proposal that is not confirmed), `blocks.svg` (the part from four sides with the block edges on it, solid in view and dashed behind the surface, and a line per region with its layout, quality and other layouts, or why it is not blocked), `proposal.json`, the surface with its patch map, and `settings.json`. `kofl mesh PLAN_DIR/blocks.json MESH_DIR` refuses an unconfirmed proposal (new code BLOCK002) and names the picture; `--confirm` is the engineer's confirm and grids it; the tool `block.confirm` writes a confirmed copy instead. A proposal that blocks only part of the domain is not gridded by `--confirm`. `mesher.layouts` in the settings (or `layouts` of `block.propose`) switches a region to its other layout; the proposal takes `size.level`, `mesher.sweep.cells_around`, `core_fraction` and `layers.first_height` with `growth`, and refuses the keys of a mesh by name. Over MCP an assistant proposes but does not confirm: the server asks the person before `block.confirm` or a build with `confirm` runs (new policy rule `confirm_blocking`, default `ask`). The picture marks the stretch of a pipe between its last block and a junction as not blocked. New fixture `test-fixtures/tee` (a square T of unit cubes). Long lines under a plan picture (a reason, a next step) now wrap inside the picture instead of being cut at its right edge, in the picture of `--mesher auto --plan` too; a region under half a percent of the volume reads "under 1 %".
- **Automatic rough blocking: the section layout from a cross field (algorithm and benchmark, not yet used by proposals).** New `mesh_algorithms::block::cross_field`: a section, given as its outline and its sharp corners, is cut into four-sided patches by a boundary-aligned cross field (singular points counted from the corners, placed by a harmonic field with a few diffuse-and-normalise steps, moved to their equilibrium by a Levenberg–Marquardt iteration, lines traced from them with stopping rules, patches from the planar graph). A disc gets the O-grid with its corners at 0.850 of the radius, a square one patch, a triangle the triangle split, and sections without a template are laid out too: a half disc in 4 patches, a quarter disc in 3, an L-shape in 3. New `block::section` holds the template catalogue (O-grid, one patch, triangle split) and turns a layout into the block topology of a straight duct. Benchmark on ten sections (`cargo run --release -p mesh-algorithms --example section_layout_benchmark`, [design note](research/automatic-rough-blocking.md)): the cross-field layout has the catalogue's block count and at least its quality where the catalogue has an entry (slot 3:1: smallest scaled Jacobian 0.84 against 0.63), and the hand-built medial axis layouts need 1 to 9 times its blocks for the same quality; outcome per ALG-16: kept. `block.propose` and `kofl mesh --mesher block --plan` are unchanged.
- **Automatic rough blocking: ducts with any section, and the best layout recommended.** `kofl mesh PART PLAN_DIR --mesher block --plan` (`block.propose`) has a third section layout, `cross_field`: the blocks a boundary-aligned cross field cuts the section into. It is a layout of every pipe region whose sections keep their sharp corners, and the only one where the templates have none, so ducts that were "not blocked" now get blocks: a half-round duct 4 blocks (quality 0.85), with a 90° bend 20 blocks at the same quality, a quarter-round duct 3 blocks (0.85), an L-shaped duct 3 blocks (1.00). Every layout of a region is now measured on the trial grid and the best one is recommended, a template (`ogrid`, `h_block`) unless `cross_field` is better by more than 0.05: a round pipe keeps the O-grid of the pipe template (0.81; the cross-field layout reaches 0.85, inside the margin), a slot gets the cross-field layout (0.80 against 0.50). The picture gives what the other layouts reached (`other layouts: ogrid (0.50)`), and `proposal.json` lists every layout with its numbers; a layout set in `mesher.layouts` is taken as set. The sweep stations take sections with any number of sharp corners, the same at every station (`SweepOptions::any_corners`; the sweep fill of `--mesher auto` still needs four or none); the inner vertices of a cross-field layout are carried by mean value coordinates of the section's loop, and the lines of the field that bend beside a curved wall are curved block edges. With a wall spacing (`layers.first_height`) every block edge has it at each end with a wall across it, `proposal.json` gives the wall spacing the trial grid of a region reached (`gate.wall_spacing`: `asked`, `median`, `largest`), and the region's line in the picture says so when a wall cell is more than 1.5 times as tall as asked (`wall cells up to 0.00985 tall (0.005 asked)` under the arc of a half round: the spacing holds on the block edges and follows the thickness of the block between them). A pipe region's `alternatives` in `proposal.json` now include `cross_field`, and a region that has none says why (`no_cross_field_layout`). New scripted test ducts: half round, half round with a bend, quarter round, L-shape, slot.
- **Automatic rough blocking: a closed tube cut open at one section (algorithm and benchmark, not yet used by proposals).** New `mesh_algorithms::fields::loop_cut`: the tetrahedral mesh of a part without openings that is one closed tube (a ring, a coil) is cut open at one section, whose two sides become an inlet and an outlet with the same nodes, so the flow potential, the regions and the sweep stations follow as for a pipe. The section is a level set of the potential that runs once round the loop (a harmonic function with a jump of one across a seam; the seam is a piece of a distance front that does not cut the mesh in two), the flattest of 24 levels. On a torus the volume is kept, the section is flat, and the potential of the cut mesh is the angle round the ring; a part with an opening or without a loop is refused with the reason. Benchmark of three sections on five rings (`cargo run --release -p mesh-algorithms --example loop_cut_benchmark`, [design note](research/automatic-rough-blocking.md)): the harmonic section is flat within 0.024 of the tube's side and square to the centreline within 3.2°, a piece of the distance front is tilted by 30° to 41°, and a nodal section of the Fiedler vector is nearly as flat at 1.5 to 2 times the cost on a structured coil and 87 s against 4 s on a real scaffold; outcome per ALG-16: the harmonic section is kept. `block.propose` and `kofl mesh --mesher block --plan` are unchanged.
- **Automatic rough blocking: a coil or a ring without openings is blocked as a pipe that closes on itself.** `kofl mesh coil.stl plan --mesher block --plan` (`block.propose`) takes a part whose patch map has walls only when it is one closed tube (`patch.propose` writes that map for a bare STL): its scaffold is cut open at one section (#179), the stations run once round the loop, a round section's frame is turned back evenly where the loop does not lie in a plane, and the blocks of the last segment end on the vertices of the first, so the wall is the only boundary. A scripted coil of five lobes, 35 diameters long, is 145 blocks with the quality of the pipe template (smallest scaled Jacobian 0.81), proposed in about 30 s and gridded in 2 s; FoehnCraft reads the grid back as 8,112 hexahedra with one boundary and no inverted face (by hand). The picture names the region `pipe that closes on itself`; `proposal.json` has the cut (`closed_loop`) and per region `closed` and `loop_turn_deg`. A part without openings that has no loop is refused at once with what to do. New recipe 180; requirements v1.15 (BS-34: the cut at a section of the loop's potential takes the place of the distance skeleton the draft named).
- **Fixed: a pipe that turns back past its start was not blocked.** The last station of a sweep took its direction from the way from the first station to the last, which points against the flow at the end of a hook; the last loop was turned over and every layout folded. The direction now comes from the station before. A round pipe bent by 270° is blocked with the template's quality (0.81), and `--mesher auto` fills it with hexahedra from port to port. Bends up to 90° are not affected.
- **Automatic rough blocking: a sector of a part of revolution is blocked round its axis.** `kofl mesh sector.stl plan --mesher block --plan` (`block.propose`) takes a part cut between two planes through its axis whose two cut faces have the role `symmetry` (a bowl, a chamber sector); it needs no inlet and no outlet. The axis is the line the cut planes meet in; the stations are the meridional sections at equal angles from one cut face to the other, so the sections may change round the axis (bumps on the wall); the layout of the first section is carried round the axis, and where the section touches the axis each block there is split into a kite and two blocks, so none collapses and every cell is a hexahedron. A scripted bowl sector of 45° is 8 blocks with the cross-field layout (smallest scaled Jacobian 0.61, 0.59 with bumps), proposed in 0.2 s; with a wall spacing of 0.01 FoehnCraft reads its 5,584 hexahedra back with no inverted face (by hand). The picture names the region `sector blocked round its axis`; `proposal.json` has the axis and the angle under `sector`. A section that rounds off at a fillet is not blocked yet, and the report says why. New recipe 187; requirements v1.18 (BS-24: the split at the axis instead of a wedge piece).
- **Automatic rough blocking: a sector whose section has a fillet is blocked.** A fillet in the meridional section of a sector (a bowl whose floor meets its wall in a rounding) counts as a corner: the section is laid out as if it were sharp where the straight walls beside the fillet meet, and the layout is carried to the real wall. Such a section is also proposed with the new layout `cross_field_ring`, a ring of thin blocks along the wall whose inner side has the cell spacing of its wall side, so the wall spacing holds on the fillet too. With `layers.first_height` set, a layout whose tallest wall cell is more than 2 times smaller than another's is recommended before it, whatever their scaled Jacobians (maintainer card); the wall cell height is now measured normal to the wall. A scripted bowl sector with a fillet of 0.5: plain layout 0.57 recommended without a wall spacing; with 0.01 the ring is recommended (0.46 to 0.49, wall cells of at most 0.022, against 0.20 to 0.22 on the fillet with the plain layout), 9,536 hexahedra that FoehnCraft reads back with no inverted face (by hand). A section that rounds off completely is still not blocked and says why. New recipe 190; requirements v1.19 (BS-25, BS-30, BS-31).
- **Automatic rough blocking: cell sizes that fit where the wall ring meets the axis, and skewness in the proposal.** FoehnCraft's reader marked six cells as skewed (0.98) on a bowl sector with a fillet and a wall spacing, and cells 7.6 times the volume of their neighbour at the bowl's lip. Three causes are fixed in the layout: the inner side of a ring block now follows the wall at the ring's depth, round a fillet too (it was a straight line past the fillet, the ring 1.8 times thicker there); a line that leaves the ring at the copy of a sharp corner starts with the wall spacing; and the block at the axis of a sector (the kite) takes the first cells of the sides that leave the axis, as many as it has across the turn, so its cells are as long as the cells beside it (it ended at half of a side, two wide cells beside twenty; `core_fraction` is now its largest share). The gate reports the largest skewness of a region's trial grid as a finite-volume solver measures it (`gate.max_skewness` in `proposal.json`, between the centroids of volumes and faces: the number `foehn mesh` gives), and the picture names it above 0.9. With a wall spacing of 0.01 on the scripted bowl sectors: fillet 0.5 with the ring, skewness 0.98 to 0.33, growth 8.9 to 3.0, volume ratio 7.6 to 2.8, 11,984 hexahedra instead of 9,536, proposal 7 s instead of 22 s, read back by FoehnCraft with no face above 0.9 (by hand); sharp bowl, skewness 0.68 to 0.22 with 6,928 hexahedra instead of 5,056. Proposals with a wall spacing in a sector change; without one these bowls stay as they were. A bowl with bumps on its wall keeps two faces at 1.17 (four cells span the turn of a wall that waves): the picture says so, `--level medium` brings it to 0.52. Requirements v1.20 (BS-24, BS-25, BS-31); design note, step 1b part 3.
- **`patch.propose` finds the two cut faces of a sector and proposes them as symmetry planes.** A bowl or a chamber meshed as one sector round its axis had its cut faces selected by hand, with a point and a normal each, because a proposal knew planes on the bounding box only (a cut face at 45° went into `walls`). Two plane faces are now taken for the cut faces of a sector when the whole part lies behind both planes, they stand at 360° / n, they meet on the axis, each is the other turned about it (area, centroid, extent), the same other faces of the part end on both, and no other pair passes. They are written as `symmetry_1` and `symmetry_2` with the role symmetry, one patch per plane (a flow solver wants a symmetry boundary flat; FoehnCraft warns otherwise). The result has `proposal.sector` (axis, angle, number of sectors, the share of the walls that is a surface of revolution) and says in `proposal.next` what was assumed and how to change it. A bare bowl sector is blocked with three commands and no plane typed in (recipe 187: `patch.propose`, `patch.set_role` for the flat head, `kofl mesh sector.stl plan --mesher block --plan`); the blocks are the ones of the map written by hand, and FoehnCraft reads the two cut faces as two boundaries (by hand). Parts that only look like a sector keep the proposal they had: the two ends of a bend, the outer walls of a mitred elbow, pipe ends at a right angle, boxes, prisms. Not found: a sector that does not reach its axis (a ring is not told from a bend), a half model. Tool result: `suggestion` of a region can be `sector_cut`; a proposal of a sector whose cut faces were box sides (`ymin`, …) names them `symmetry_1`, `symmetry_2` now. Requirements v1.21 (BC-03); [note](research/bc-03-patch-proposals.md).
- **Rough blocking: roundings that are no plain fillets are corners of a sector's section.** A sector of a bowl was blocked when its roundings were fillets between two straight walls. A re-entrant bowl has other ones: a small rounding right beside its sharp rim, a rounded lip that turns the other way, a torus too wide to show as a corner; and the rim of a thin disc is a half round. They are corners of the section now, found without a setting: a sharp corner keeps its place beside a rounding, a half round is two corners, and a wide rounding gets the corner the section's cross field asks for (its singular point at the wall is moved onto the wall, after Lyon, Campen and Kobbelt 2021). The corners are found on the first cut face and followed round the axis, so a rounding that is just a corner in one section and just none in the next no longer refuses the sector. A rounded corner is laid out on the rounding itself, not on the section made sharp. New: a thin disc with a half-round rim is blocked (0.71; before "not blocked"); a re-entrant bowl is blocked with a wall spacing set (22 blocks, 0.47 at a spacing of 0.05; FoehnCraft reads the grid back with no inverted face and a largest skewness of 0.56, by hand; recipe 199). The bowls with a sharp corner or a fillet keep their blocks and numbers. Not yet: the re-entrant bowl without a wall spacing (the default level has too few cells round its roundings; the report says what each layout reached), and a rim that is a knife edge, which the report now explains in plain words. Requirements v1.22 (BS-24, BS-25); [design note](research/automatic-rough-blocking.md#step-1b-part-5-roundings-as-corners-of-the-section).
- **Block grids: a rounding beside a sharp edge no longer loses its row of nodes to the edge on a coarse grid.** The variational smoother lets a wall node on a crease slide along the crease's feature curve. On a coarse grid a rounding is a crease of the grid too, and its row of nodes took the nearest feature curve within two cell lengths, the sharp edge beside it: two rows on one curve, the cells between them closed, and thousands of smoother steps to unfold them. A node now takes a curve only when no wall neighbour across the grid's crease is nearer to it; otherwise it stays where it is. In rough blocking this was why a re-entrant bowl sector needed a wall spacing: at the default level it is now blocked in about a second with a trial grid of 0.63 (before: not blocked, 0.03, 9 s), and `--level medium` and `fine` give 0.50 in one to two seconds (before: no result after two minutes). The fillet bowls, the rim disc and the thirteen cases of the smoother benchmark are unchanged ([recipe 199](docs/recipes/block.md#propose-reentrant-bowl), [finding and numbers](research/automatic-rough-blocking.md#step-1b-part-6-a-rounding-beside-a-sharp-edge-on-a-coarse-grid)).
- **Rough blocking: a thin wall ring keeps the wall spacing asked for, and the cells beside it follow on.** Where the ring of thin blocks along the wall (`cross_field_ring`) is thinner than the stack of cells the wall spacing asks for, three rules now set its cell sizes. The edge across the ring at a sharp corner stands on a mitre and is longer than the ring is thick; it takes no more cells than fill the ring's thickness, so the lines normal to the wall no longer shrink away from it (0.05, 0.03, 0.01 before). A line that leaves the ring into the section starts with the ring's last cell instead of the plain cell size. And no edge asks for an end cell longer than its even cell, which a short edge with the count of a longer one did. The re-entrant bowl of recipe 199 with a wall spacing of 0.05: the proposal takes 4 s instead of 16 s, the trial grid has 0.51 instead of 0.47, and FoehnCraft reads the grid back with a largest skewness of 0.42 (0.56) and a largest volume ratio of 8 (15.5). With a spacing of 0.01 the trial grid has 0.46 instead of 0.42 and the largest step in cell size is 6 instead of 12; that proposal still takes 90 s. The fillet bowls, the rim disc and every case without a wall spacing keep their numbers ([recipe 199](docs/recipes/block.md#propose-reentrant-bowl), [rules and numbers](research/automatic-rough-blocking.md#step-1b-part-7-cell-sizes-across-and-beside-a-thin-wall-ring)).
- **Rough blocking: a half model of a part of revolution is blocked round its axis, and `patch.propose` finds its cut face.** Half a bowl, half a tank: a body of revolution cut by one plane through its axis has one cut face and no second plane that says where the axis is, so it was refused as a part without openings. The axis is now read from the walls: every normal of a surface of revolution meets its axis, and the line in the cut plane that the normals meet best is found by a small eigenvalue problem (line geometry, after Pottmann and Randrup 1998), with the fit repeated without bumps, pockets and flat faces and the line kept about which most of the wall is round. A part with one symmetry plane counts as a half model when its walls turn about such a line, at least half of the walls that can tell are a surface of revolution about it, and the cut face lies on both sides of it; it is then blocked as a sector of half a turn. `patch.propose` uses the same rule on a bare STL and writes the cut face as the patch `symmetry` with the role symmetry; `proposal.sector` has `angle_deg` 180, `count` 2 and one patch name, and `proposal.next` says `The part looks like half of a body of revolution about the line through ... along ...`. The half bowl of recipe 203: 16 blocks, quality 0.78, proposed in 0.3 s; with a wall spacing of 0.01 it has 26,880 hexahedra, which FoehnCraft reads back with no inverted face, a largest non-orthogonality of 47° and a largest skewness of 0.20 (by hand). The STL a CAD system writes of a half, with no vertex on its axis, is blocked too. A part with one symmetry plane that is no half model is refused as before, and the message now names the sign it lacks (`... here 23 % of them are a surface of revolution about the best such line, and 50 % are needed`) and that a sector needs the role symmetry on both of its cut faces. Against the classical way to the axis, the principal axes of the cut face, the fit is exact where they are and 100 to 500 times closer when a bump lies in one half of the cut face; a square cut face has no principal axes. Not blocked yet: half a ring, a half whose walls are round for less than half (an axis given by hand is not built), a full body of revolution. Tool result: `patches` of `proposal.sector` has one or two names, `angle_deg` goes up to 180, and `sector` in `proposal.json` has `half_model` and `revolved` for a half. Requirements v1.23 (BS-24, BC-03); [recipe 203](docs/recipes/block.md#propose-half-model), [method and numbers](research/automatic-rough-blocking.md#step-1b-part-8-a-half-model-and-its-axis).
- **Rough blocking: a sector of a ring is blocked round its axis, with a square and with a round section.** A ring chamber, a gallery or a groove cut out between two planes through its axis (or half of it, cut by one) has sections that do not reach the axis: closed loops. Such a sector was refused where a station fell on a facet line, and with some vertex numberings everywhere: `the section at 45.0° does not have the corners of the first one in their order`. A slice starts a closed loop at the crossing of the facet edge with the lowest vertex numbers, so the loop's start depends on the file and on rounding, and the corners were counted from that start. They are now taken in their order round the loop, from the first of them, wherever the loop starts. A section off the axis without corners, a round one, had no layout; it now gets the four anchors of a round pipe (at 45° to the axis about its centroid) and with them the O-grid. A quarter of a ring with a square section: 2 blocks, quality 1.00; half of it, a half model whose axis is read from its walls: 4 blocks, 512 hexahedra, which FoehnCraft reads back with no inverted face and a largest non-orthogonality of 1.7° (by hand). A quarter of a torus: 10 blocks, 0.81 (the quality of the pipe template), 864 hexahedra, read back with 8.3° and a largest skewness of 0.16. Sections with fillets, a D, an L, an ellipse and a section that changes round the axis are blocked too. Two benchmarks are in the note: giving every loop a common start, the classical way, blocks 5 of 15 ring sectors against 14; and the same rings blocked as bent pipes with an inlet and an outlet have the same quality, take 2 to 12 times as long and more blocks, and two of the sections are blocked round the axis only. `patch.propose` still cannot tell the cut faces of a ring from the ends of a bent pipe: it names them openings or box sides, and you give them the role `symmetry` with `patch.set_role`. Not blocked: a round section drawn with fewer than 14 flat pieces. Requirements v1.24 (BS-24); [recipe 204](docs/recipes/block.md#propose-ring-sector), [method and benchmarks](research/automatic-rough-blocking.md#step-1b-part-9-sectors-of-a-ring).
- **Rough blocking: the axis of a half model can be named by hand.** A half model whose wall is bumps or pockets for more than half (a chamber whose bowl has eight bumps round it) was refused, because too little of its wall turns about the line KoflCraft finds for that line to count as the axis on its own (the 50 % rule of the half model stays). Name the axis in the settings, `"mesher": {"axis": {"point": [0, 0, 0], "direction": [0, 0, 1]}}`, or as the input `axis` of `block.propose`, and the part is blocked round that line whatever its walls say: the half bowls with bumps of 0.1, 0.25 and 0.4 get 16 blocks with quality 0.78, 0.77 and 0.76; the one with bumps of 0.25 grids into 224 hexahedra that FoehnCraft reads back with no inverted face, 20.9° and a skewness of 0.15 (by hand). The line must lie in the cut plane (within 1° and 1 % of the part's size it is laid into the plane) and the cut face must lie on both sides of it; otherwise it is refused with the numbers. The refusal of a half model now ends with the best line it found, in the form of the setting, to check and copy. The report and the picture say where the axis came from (`sector.axis_from`) and give the walls' best line beside a named one; when the blocking fails about a named axis, the reason says so. A part that is no half model (an inlet, no symmetry face, two symmetry planes) refuses the key instead of ignoring it, as do the polyhedral and auto meshers and a block topology. Requirements v1.25 (BS-24); [recipe 206](docs/recipes/block.md#propose-half-model-axis), [rules and numbers](research/automatic-rough-blocking.md#step-1b-part-10-the-axis-of-a-half-model-named-by-hand).
- **Rough blocking: half a dome under a flat head is blocked.** Where a sector or a half model meets its axis, its blocks there are split into a kite and two blocks over each pair of segments, and some corners of the kite were put on a chord of the wall instead of on it. Where the wall is flat along the axis (a flat head, a cone) that does no harm; on a dome the corner in the middle of the turn lay up to 8.7e-4 inside the curved wall, `block.check` refused every layout and no dome under a flat head was blocked. The kite's corners are now moved onto the wall like every other block corner: half a dome of depth 1 and half a ball under a flat head are 16 blocks with quality 0.81 and 0.80. [Rules and numbers](research/automatic-rough-blocking.md#step-1b-part-11-the-corners-of-the-blocks-at-the-axis-on-a-curved-wall).
- **Block check: a corner on a sharp rim of an STL wall is on the wall from either side.** `block.check` measured how far a block corner lies from an STL wall from the curved (Phong) surface of the flat triangle nearest the corner. At a sharp edge each side curves on its own (a flat head ends on the chords of its rim, a round liner bulges past them), and a corner on the rim lies on both sides' triangles, a tie that rounding decided: corners put on the one side were measured from the other and refused. So half a chamber with a bowl was blocked with 48 facets round and refused with 45, 47, 49 or 63. The check now measures from the nearest side (`TriSurface::distance`), and those half bowls are 16 blocks with quality 0.778. Only the measure changes: no grid that passed changes, and no topology that passed is refused now. [Rule and numbers](research/automatic-rough-blocking.md#step-1b-part-12-a-block-corner-on-a-sharp-rim-from-either-side).
- **Rough blocking: a whole part of revolution is blocked round its axis.** A part without openings and without symmetry faces that turns about an axis (a whole bowl, a tank, a dome under a flat head) was refused as a part without openings and without a loop to cut open. It is now blocked like a sector through a whole turn that closes on itself, with no ends: the whole bowl, the tank and the dome get 32, 44 and 32 blocks with quality 0.78, 0.73 and 0.81 in under 2 s. The axis is the line its walls turn about, found anywhere in space from the directions the walls face, under the rule of the half model (at least half of the walls that can tell turn about it); it is exact to rounding on parts of revolution and closer than the principal axis of inertia when a pocket sits on one side. The settings key `mesher.axis` (or the input `axis` of `block.propose`) names it instead, for a part whose walls do not say it: a ball, which turns about every line through its centre, deep bumps round a bowl, or a pocket on one side that pulls the walls' line off the part's own axis. A part that is no part of revolution is refused with the share of its walls that turns about the best line and that line in the form of the key. A section is now cut where it crosses the axis, so a flat head tessellated without a vertex on the axis (a fan, as CAD programs write it) is blocked too. A ring or a coil keeps the route of a closed tube and refuses the key. When a half model or a whole part is not blocked about the line its walls give, the reason gives that line and the key. Requirements v1.26 (BS-24); [recipe 209](docs/recipes/block.md#propose-whole-part), [method, benchmark and limits](research/automatic-rough-blocking.md#step-1b-part-13-a-whole-part-of-revolution).
- **Rough blocking: parts of revolution with sudden steps are blocked.** A pipe that steps out into a chamber and back into a pipe, two chambers in a row or three steps along the axis were not blocked: the line of the section's cross field along one pipe's wall crossed the chamber and ran on past the other step's corner, or passed it a little apart, and the layout had an edge with no patch beside it or a patch with three corners. A line of the field now ends at a sharp corner it reaches, and two lines that join the same corners within a mesh size of each other are one. Of seven stepped parts of revolution 3 were blocked before and all 7 now, at quality 0.78; every other proposal is unchanged. [Method and benchmark](research/automatic-rough-blocking.md#step-1b-part-14-sections-with-sudden-steps).
- **Rough blocking: the revolved stretch of a part with openings is cut off and blocked round its axis.** A pipe that steps out into a chamber and a wider collector and back into a pipe, with a bend at one end or both or a port on the axis, was blocked only in its bends (17 % to 25 % of the volume): the flow potential cut the chamber into a box and remainders, which have no block route. The part is now cut where its straight pipes end, at a ring of facet corners square to the axis, before the first facet that does not turn about the axis; the stretch between is blocked round its axis as a whole part, and the pieces beyond take the route of their pipes. On 14 stepped chambers of 20 to 64 facets round every part is blocked complete (the stretch 72 blocks at quality 0.80, each bend 20 or 25 blocks at 0.81) in 2.4 to 7 s, and FoehnCraft reads the grids back with no inverted face. The axis is fitted again to the walls between the first and the last step, since the bends pull the axis of all the walls 0.5° to 0.7° off. Each cut is two patches of the role `interface` (`cut_0_end` on the stretch's side, `cut_N_start` on the piece's), with the same number of cells round but not conformal. `plan/proposal.json` says under `revolved_stretch` where the part was cut and about which axis. Requirements v1.27 (BS-24); [recipe 211](docs/recipes/block.md#propose-revolved-stretch), [method, benchmark and limits](research/automatic-rough-blocking.md#step-1b-part-15-the-revolved-stretch-of-a-part-with-openings).
- **Rough blocking: the cuts of a revolved stretch are joined conformally.** The stretch cut off a part with openings and the pipes beyond it met at two interface patches per cut, with as many cells round but not the same points (60 block faces against 48), which a solver has to couple. The pipe that ends on a cut now takes the stretch's block faces on the cut as its section layout (`joined`) and is welded to the stretch there, so the grid is one piece and its boundaries are the walls, the inlet and the outlet. A sheet of block edges through a cut takes the larger of the two sides' cell counts. On 15 stepped chambers of 16 to 64 facets round every cut is joined and the whole passes the gate at quality 0.79 on one trial grid (4,152 to 4,236 cells with two bends, 2,136 to 2,472 with one, 3 to 7.7 s), and FoehnCraft reads the grids back as valid with no interface (8.8° and 0.21 at most). A cut stays two interface patches, with the reason in `revolved_stretch.ends[].join_reason`, when the piece beyond is not blocked or its pipe takes another layout (`mesher.layouts`). Beside a cut the stretch's cells along the axis are still about nine times as long as the pipe's; grading them is a next step. Requirements v1.28 (BS-24); [recipe 212](docs/recipes/block.md#propose-joined-cuts), [method, benchmark and limits](research/automatic-rough-blocking.md#step-1b-part-16-the-conformal-join-at-the-cuts).
- **Rough blocking: the cells of a revolved stretch are graded along its axis to the pipes' at the cuts.** After the conformal join, the stretch's cells along the axis were those of its meridional section: beside a cut 1.5 long where the pipe's were 0.13 to 0.17, a step of more than ten from one cell to the next. The stretch's edges along the axis now take one size that grows from the pipe's first cells at each cut, and from their own cells, by at most the proposal's largest growth (1.25) per cell: gradient limiting in closed form along the axis (`mesh_algorithms::block::grade`). Each line of block edges along the axis wholly in the stretch takes the cells that size asks, rounded to the nearest count and never fewer, and each edge a law with those end cells; a wall spacing and one-cell edges are kept. On 15 stepped chambers of 16 to 64 facets round every stretch is graded: the whole passes the gate at 0.79 as before, with 4,980 to 5,064 cells (two bends) or 2,304 to 2,940 (one bend), 8 to 22 % more than before; at 48 facets round the largest step along the axis falls from 11.5 to 1.6, the stretch's first cells at a cut are 0.94 to 1.01 times the pipe's, and FoehnCraft reads the grids back as valid (8.8° and 0.21 at most). `revolved_stretch.along_axis` reports the cells beside each cut and the lines graded. The largest volume ratio, 15, stays: it lies in the chamber where the thin cells at the pipe's radius meet the ring outside them, one cell across, not at the cut as the note of the join said (graded across the axis in the entry of PR 214). Requirements v1.29 (BS-24); [recipe 213](docs/recipes/block.md#propose-graded-stretch), [method, benchmark and limits](research/automatic-rough-blocking.md#step-1b-part-17-the-stretchs-cells-along-the-axis-graded-to-the-pipes).
- **Rough blocking: the cells of a revolved stretch are graded across its axis from the inner ones.** After the grading along the axis, the largest jump from one cell to the next lay in the chamber, across the axis: the ring at the pipe's radius has cells 0.07 to 0.125 thick, and the chamber's outer ring outside it was one cell 0.69 thick (the gate's largest growth 8.0 to 8.2, FoehnCraft's largest volume ratio 15). The stretch's cells across the axis now take the same gradient-limited size as along it, by their distance from the axis (`mesh_algorithms::block::grade::from_line`), grown from the own cells of every edge that runs away from the axis, the ring's included although its line of edges runs on into the pipes and keeps its cells. On 15 stepped chambers of 16 to 64 facets round both outer rings are graded (the chamber's five cells across in place of one, the collector's two): the whole passes the gate at 0.79 as before, its largest growth 1.67 to 1.69, with 5,604 to 5,688 cells (two bends) or 2,712 to 3,468 (one bend), 12 to 18 % more; at 48 facets round FoehnCraft reads the grids back as valid with a largest volume ratio of 1.9 in place of 15 (8.8° and 0.21 at most, as before). `revolved_stretch.across_axis` reports the lines graded. The notes of PRs 212 and 213 put that volume ratio where the kites at the axis meet the ring and gave the trial grid's non-orthogonality as its largest growth; both are corrected. Requirements v1.30 (BS-24); [recipe 214](docs/recipes/block.md#propose-graded-across), [method, benchmark and limits](research/automatic-rough-blocking.md#step-1b-part-18-the-stretchs-cells-across-the-axis-graded-from-the-inner-ones).
- **Rough blocking: the gate measures non-orthogonality as a finite-volume solver does.** The gate's largest non-orthogonality of an inner face was the angle between the face's normal and the line through the corner averages of its two cells; FoehnCraft's reader, like a solver, takes the centroids of the cells' volumes. Two long neighbours that taper opposite ways have their centroids shifted apart along the face they share, which the corner averages do not show (72° against 0° on two such cells). `mesh_algorithms::block::quality3d::measure` now takes the volume centroids, which the skewness has used since v1.20, so `gate.max_non_orthogonality_deg` of every proposal, the 3D trigger of a split and the check of an inserted piece read the solver's angle; no verdict reads it, so no proposal changes. On nine public parts the gate now gives FoehnCraft's figure over the inner faces of the same grid (8.77° on the stepped chambers, up to 1.5° higher than before on the bowls and half models). FoehnCraft's largest figure also takes the boundary faces, which the gate does not. Requirements v1.31 (BS-31); [method, benchmark and limits](research/automatic-rough-blocking.md#step-1b-part-19-the-gates-non-orthogonality-between-volume-centroids).
- **Rough blocking: the gate's non-orthogonality covers the boundary faces.** FoehnCraft's reader, like a finite-volume solver, also measures the angle at a boundary face, from the cell's centroid to the face's; on coarse sectors and half models these are the largest (22° to 42° against 10° to 18° between cells), and the gate measured inner faces only. `mesh_algorithms::block::quality3d::measure` now gives the boundary faces' largest angle too (`max_boundary_deg`), and `gate.max_non_orthogonality_deg` of every proposal is the largest over all faces, with the boundary's share in `gate.max_boundary_non_orthogonality_deg`. A face's centroid now weighs the triangles of its fan by their area along its normal, as FoehnCraft does, which moves the skewness of a warped face in the sixth digit. On nine public parts the gate gives FoehnCraft's figure to the four digits its report shows (33.16° on the sharp bowl sector, where the gate said 17.09°). No verdict reads it, so no proposal changes; the 3D trigger of a split still compares the inner faces. Requirements v1.32 (BS-31); [method, benchmark and limits](research/automatic-rough-blocking.md#step-1b-part-20-the-gates-angle-at-boundary-faces).
- Rough blocking: where a section has two steps of different radius (a
  pipe into a chamber and out into a narrower pipe), the line of the
  layout between the two step corners now runs from the one corner to the
  other, so the ring at the pipes' radius narrows evenly along the chamber
  (BS-25, requirements v1.33). Before, it kept the narrower pipe's radius
  and jumped in the first cells after the inlet step: a stepped chamber
  with the outlet pipe a fifth narrower was read at 39.7° and a skewness
  of 0.65, now 8.7° and 0.21, as with alike pipes. Design note step 1b
  part 21.
- Patch maps: the role `periodic` pairs two boundary patches (BC-04,
  requirements v1.34). `patch.set_role` with `"role": "periodic"` and a
  `partner` makes the two a pair, with the motion between them found from
  two plane patches (a translation between parallel planes that face
  apart, else the turn about the line the planes meet in) or given as a
  translation or a rotation. Every read of the map checks that the pair
  repeats under its motion and refuses it with what is off. A map with a
  pair is version 1.1; maps without one stay 1.0. Another role, a merge,
  a selection or a split that changes a paired patch ends the pair and
  lists the other side in `change.unpaired`. `bc.skeleton` writes the
  pair, with the motion on one side as FoehnCraft takes it (a
  translation as FoehnCraft reads it, a turn as a TODO line with the
  agreed `rotation_*` keys commented out, since FoehnCraft pairs
  translated faces only). `kofl mesh` and block
  grids refuse periodic patches until a mesher matches the two faces node
  for node (step 1c part 2). Design note step 1c part 1.
- Block grids with periodic pairs (BS-26, FC-13, requirements v1.35). A
  block topology carries a pair as two patches with the role `periodic`,
  each naming the other in `periodic` with the motion that carries it
  there (a translation or a turn); a topology with a pair has the
  version 1.1, and its check refuses a pair whose two sides do not
  repeat block for block, with what is off. The grid takes each node of
  the second side for the image of a node of the first, the variational
  smoother slides both in their planes, and every node of the second
  side is then set to the image of its node of the first (a node on both
  sides onto the axis of the turn). The written mesh is checked as
  FoehnCraft pairs it, face for face and node for node within 1e-6 of
  the face size, the two faces facing each other; the report gives each
  pair (`periodic`, `smoothing.periodic`). On seven public sectors and
  half models the two sides match to round-off, and measured as the
  inner faces they are, the cut faces of a 45° sector have no angle left
  (0.0001° to 0.03°, the 33° to 34° FoehnCraft reads at mirror planes is
  gone); FoehnCraft pairs a translated pair of a pipe, every face.
  `block.set_patch` keeps a pair through a rename and ends it with
  another role (`change.unpaired`). Proposals still give cut faces the
  role symmetry, and `kofl mesh` on a surface refuses periodic patches.
  Design note step 1c part 2.
- A sector with matching cut faces in one command (BS-26, BC-04,
  requirements v1.36). Pair the two cut faces in the patch map with
  `patch.set_role` (role `periodic`, `partner`); `kofl mesh PART PLAN
  --mesher block --plan` now writes the pair into `blocks.json` (role,
  partner and motion on both patches, version 1.1), its gate measures
  the pair's faces as inner faces (a 45° bowl sector 33.16° to 15.50°),
  and `kofl mesh PLAN/blocks.json MESH --confirm` writes the mesh with
  the second cut face the first one turned, node for node. The other
  meshers of a surface still refuse periodic patches, now with the block
  route as the fix. Design note step 1c part 3.
- The whole part from a periodic sector (BS-26, requirements v1.37).
  With `{"output": {"full_part": true}}` in the settings, `kofl mesh
  PLAN/blocks.json MESH --confirm` writes a sector whose cut faces are a
  periodic pair turned by 360°/n as the whole part: n turned copies of the
  sector's mesh, the second cut face of each welded node for node to the
  first of the next, so the cut faces become inner faces and every copy
  repeats exactly. The report gives `full_part` (copies, turn, axis,
  cells). A translated pair, a topology with no pair or several, a turn
  that does not divide the full turn, non-conformal interfaces and
  `output.gmsh` are refused with the reason, and so is the key on a
  surface. Design note step 1c part 4.
- The case skeleton writes a turned periodic pair with FoehnCraft's keys
  (FC-13, BC-05, requirements v1.38). FoehnCraft pairs turned faces since
  its PR 425, so `bc.skeleton` writes `rotation_origin`, `rotation_axis`
  and `rotation_angle` on the first side of the pair, every number to
  its last digit (FoehnCraft matches the turned faces within 1e-6 of
  their size), in place of the TODO note with the keys commented out.
  FoehnCraft pairs a turn for steady laminar flow and passive scalars so
  far; the skeleton says so. Checked with FoehnCraft: a 45° sector of the
  gap between turning cylinders matches the whole ring of turned copies
  to the solver tolerance; FoehnCraft refuses sectors that reach their
  axis (a cell there would be its own neighbour across the pair), which
  are meshed as the whole part instead. Design note step 1c part 5.
- A made-up vaned wheel passage joins the test ladder (BS-32,
  requirements v1.39): one passage of a wheel of eight vanes, between a
  hub and a shroud, cut out between two planes 45° apart, with one vane
  from hub to shroud. Nothing in it is blocked yet, and a test pins what
  the proposal reads and why it stops: `patch.propose` does not pair cut
  faces that do not meet on the axis (pick the second with
  `patch.select_plane` and pair them by hand); the proposal splits the
  passage into the runs before and after the vane, the split and the
  merge at its edges and the two channels beside it; the runs have no
  sweep stations while cut faces bound their sides, the channels wait for
  the O-grid round a body and the split and the merge for junction
  templates. Design note step 1c part 6.
- The algorithm that blocks a blade passage as a stack from hub to shroud
  (BS-24, BS-26, requirements v1.40): stations between hub and shroud
  read in their conformal plane, a ring round the vane's section and ten
  H blocks out to the inlet, the outlet and the two cut faces, which then
  match node for node when turned by the pitch; one block layer across
  the span. On the made-up vaned test passage, fed by hand: 16 blocks,
  2,112 cells, faces leaning at most 31°, scaled Jacobian at least 0.83.
  `--plan` does not use it yet. Design note step 1c part 7.
- `kofl mesh --mesher block --plan` blocks one passage of a vaned wheel
  whole (BS-24, BS-26, requirements v1.41): a part whose patch map pairs
  its two cut faces by a turn, with an inlet, an outlet and a vane from
  hub to shroud, is read as a blade passage (the turn gives the axis and
  the pitch, the walls along the first cut face the meridians of hub and
  shroud, the wall clear of both cut faces the vane) and stacked from hub
  to shroud with the algorithm of #226; the cut faces keep the pair. The
  made-up vaned wheel passage from its bare surface: 16 blocks, 2,464
  cells, gate good, faces leaning at most 22.8°; `--confirm` grids it and
  FoehnCraft's reader reads it with the same angle. Design note step 1c
  part 8.
- `patch.propose` pairs the cut faces of one passage of a vaned wheel by
  itself (BC-03, BC-04, requirements v1.42): two plane faces that do not
  meet (the hub between them) are told from the ends of a bent duct by a
  wall inside the part that touches neither and joins two of the faces
  that end on both (the vane, from hub to shroud), and are proposed as
  `periodic_1` and `periodic_2`, a periodic pair turned about the axis;
  `proposal.sector.paired` and the note in `next` say so. From the bare
  surface of the made-up vaned wheel passage only the inlet and the
  outlet are left to the engineer: `--plan` blocks it, `--confirm` writes
  the passage (2,464 cells) or, with `output.full_part`, the wheel of
  eight (19,712 cells), and FoehnCraft solves both, steady and laminar
  with an inflow that turns about the axis, to the same flow within
  5e-8. Design note step 1c part 9.
- `--plan` blocks a passage of a vaned wheel whose vane is cambered and
  staggered (BS-24, BS-26, BS-32, requirements v1.43): the ring's corners
  are found from the nose's direction, the wall's mean normal round the
  leading edge, and the lines from the ring leave it as round a vane in
  line with the passage turned with its nose and bend into the inlet, the
  outlet and the cut lines. The variational smoother moves the two cut
  faces of a periodic pair as one (each node of the second side as its
  twin on the first, turned by the pair's motion; the report's
  `smoothing.periodic_nodes` counts them), which also lifts the straight
  vane's passage from 22.8° and scaled Jacobian 0.68 to 16.3° and 0.76.
  The made-up passage with a vane of camber 40° (new test part
  `ducts::cambered_vaned_sector`): 16 blocks, 2,724 cells, gate good,
  scaled Jacobian 0.62; `--confirm` writes it and the wheel of eight
  (21,792 cells), and FoehnCraft gives both the same flow within 1.1e-7.
  A camber of 50° passes the gate with poor cells (growth 21), 60° is not
  blocked. Design note step 1c part 10.
- Test kit for the rough blocking: `python3 tools/checks/rough_blocking.py`
  builds `kofl`, blocks five public test parts from their bare STL files
  (bent pipe, stepped chamber, bowl sector, two wheel passages) through
  `patch.propose`, `patch.set_role`, `--plan` and `--confirm`, and prints
  one PASS or FAIL line per step; `--part FILE` with `--role PATCH=ROLE`
  does the same for your own STL file. The new example
  `rough_blocking_parts` of mesh-engine writes the test parts. Guide:
  docs/rough-blocking-test.md. No change to the meshing.
- `--plan` blocks a passage of a radial wheel, its hub and shroud curved
  from along the axis to outward and its outlet on the rim (BS-24, BS-26,
  BS-32). `patch.propose` offers the rim, a piece of a cylinder that the
  vane does not stand on, as the opening `opening_1` beside the inlet, so
  from the bare surface only the inlet and the outlet are named. The
  stack reads the vane's sections at the hub and at the shroud just
  inside the vane's rims (a faceted curved wall lies off the meridian the
  span share is measured from), and the proposal moves the points of the
  wall faces' curved edges onto the wall with their vertices. The ring's
  corners beside the nose and the tail now stand 45° from the nose's
  direction exactly, which also lifts the straight vane's passage from
  scaled Jacobian 0.77 to 0.83 (16.3° to 14.6°) and the cambered vane's
  from 0.62 to 0.64. The made-up radial passage (new test part
  `ducts::radial_vaned_sector`, the sixth part of the rough-blocking test
  kit): 16 blocks, 768 cells, gate good, scaled Jacobian 0.62; `--confirm`
  writes it and the wheel of eight (6,144 cells), and FoehnCraft gives
  both the same flow within 1.3e-8. The cut faces must be planes through
  the axis: a wheel with swept-back vanes is not read yet. Design note
  step 1c part 11.

#### Block grids, the block file and MurmelCraft's blocking editor

- **One block code for KoflCraft and MurmelCraft: the new crate `mesh-blocking`.** The block topology file (`koflcraft.block-topology`), its check, the templates, the edits and the triangle, tetrahedron and prism splits move out of `mesh-engine` into a crate of their own, as they are. MurmelCraft's blocking editor will use the same crate, pinned by its commit, so the window and `kofl` cannot drift apart. The crate reads and writes no file and stays free of the engine's exact pins (`toml`, `sha2`, `cap-std`); `cargo xtask layering` fails when a shared crate reaches a package outside its list (new requirement SW-21). Nothing changes for a user: every `block.*` tool and `kofl mesh` answer as before (25 calls of the old and the new `kofl` compared, 58 files the same byte for byte), and `mesh-engine` re-exports the old paths. For code that uses the crates: `PatchRole` now lives in `mesh-core` (`mesh_io::handoff::PatchRole` is a re-export), and `TopologyFile::load_meshes` is the function `mesh_engine::block::load_meshes`. New check: `python3 tools/checks/shared_blocking_crate.py`.
- **Block grids: the wall spacing holds on every grid line, not only on the block edges.** A spacing that the edge laws (geometric, two-sided) set at a wall or another boundary face is now the first cell of every grid line that leaves that face between those edges. Before, the interpolation took the edges' first cell as a share of each line's length, so where a block is thicker between its edges than at them the wall cells were taller: for 0.005 asked, 0.0061 on the pipe template, up to 0.0098 under the arc of a half-round duct and 0.0162 along the flat sides of a slot. Now they are 0.0047 to 0.0051 on the scripted ducts of the proposals, with every layout's quality within 0.005 of before (the slot's O-grid, which is not recommended there, drops from 0.65 to 0.61). Read back by FoehnCraft, the largest non-orthogonality of the confirmed grids drops from 59.5° to 28.8° (half round), 74.8° to 61.1° (slot) and 45.5° to 11.2° (pipe). Each such line keeps the spacing the interpolation gave it, mapped smoothly so that its cell at the boundary is the edges' one while its cell at the other end stays, and its nodes stay on the curve through them. Clustering along a wall (an airfoil's leading and trailing edge) and toward faces between blocks is as before, and airfoil grids do not change. Every block grid with a wall spacing changes a little; `kofl mesh` with `--mesher block` and `block.propose` use it. Design note: research/automatic-rough-blocking.md, step 1a part 5, with `cargo run --release -p mesh-engine --example wall_spacing_benchmark`.
- **Block grids: the two-sided edge law makes its end cells as long as asked.** `tanh` edges (Vinokur's two-sided stretching) took their two spacings as the slopes of the stretching function, so on strongly stretched edges the first and last cells came out 12 % to 90 % longer than asked (0.0064 for 0.005 on 16 cells over 0.5). The slopes are now corrected until the cells fit, to 1e-12. Every grid with the law changes a little: the channel template's wall cell is 0.0020 for 0.002 (was 0.0024), the airfoil C-grid's blocks keep their quality within 0.013, and proposals with edges from wall to wall (the L-shaped duct) get wall cells of 0.0050 for 0.005 (median; was 0.0056). The multi-element airfoil template, whose spacings were chosen on the old law and whose flap gap folds with exact cells, asks for the cells that law made: its grids before the layout optimisation are as before. A block split gives its cut the end cells it measures. Design note: research/automatic-rough-blocking.md, step 1a part 6.
- **Block topology file 1.3: the recipes of MurmelCraft's blocking editor.** A block topology can now hold, each optional, the tie of each corner (fixed at a corner of kept lines or of the STL's triangles, sliding on a line, sliding on the wall), how each edge finds its way on the geometry (the default rule, along a line, shortest path, plane cut, nearest, straight, or the mean bend of four other edges for the inner edge of an O-grid) with its must-pass points, and a name per block (BS-42). New tools `block.set_tie`, `block.set_edge_way` and `block.set_block_name`; `block.list` shows the entries, and every other edit keeps them whole (a split keeps an edge's way on both halves and ties the new corner). The grid reads none of them: a 1.3 file meshes to the same mesh as the file without them. A file without recipes is written at the version it needs, byte for byte as before. New check: `python3 tools/checks/blocking_recipes.py`.
- **Edits that warn, and the weld, for MurmelCraft's blocking editor.** The shared crate's edits can run with the blocking editor's gate, which asks only that a topology is sound and leaves what the whole check finds to the editor's live check, so an empty file takes its first corner and a folded block can be moved back (BS-38). `kofl`'s tools keep the whole check. New edit and tool `block.weld_vertices`: the first vertex of each pair is put onto the second, so two blocks are joined at a face in one edit. New check: `python3 tools/checks/editor_edits.py`.
- **One wall for MurmelCraft's blocking editor.** The shared crate `mesh-blocking` now answers the editor's questions on an STL or STEP surface, on the same curved wall the grid uses (BS-39): where a corner snaps and which tie it gets (line corner, line, triangle corner when asked for, wall), the first hit of the pointer's ray, the wall normal (also averaged on one side of a crease, for an inset), where a tied corner goes when it is dragged, the loops a plane cuts, a section squared to its duct, and the march of a section along a duct that stops where the duct ends or branches. Every query walks the triangle tree: on a pipe of a million triangles a ray takes about 0.01 ms and a section under 2 ms. `block.check` now checks each tied corner against its line, line corner or wall and warns under `ties` (it does not refuse) when one is off, names a line the surface does not have, or names a surface not read. New check: `python3 tools/checks/one_wall.py`.
- **Building blocks for MurmelCraft's blocking editor.** The shared crate `mesh-blocking` has a new module `build` with the editor's four ways of building blocks (BS-40): a block from eight corners clicked in any order around each face (ordered, paired and turned right-handed), a face pulled off the wall, a section swept along its duct until the duct ends or branches, outside faces extruded together (with the front of a face), a chain split at its nearest cell border with new wall corners kept on the wall, and blocks removed together (the editor may remove the last one). A new block takes its counts from its neighbours, and its outside faces are sorted: faces on a wall go to the patch named as the surface, the rest to `open`. New edit and tool `block.set_faces` puts boundary faces on a patch and a surface. New check: `python3 tools/checks/blocking_build_edits.py`.
- **Connecting blocks for MurmelCraft's blocking editor.** The shared crate's module `build` connects blocks the ways of the editor's Connect tool (BS-41): a bridge between two outside faces apart (the corners paired with the least twist), a block in the corner between two faces that share an edge (its far corners settle on a corner of the blocking, a line or the wall), one block in a gap whose twelve edges are all block edges, and the weld of one face onto another as one `WeldVertices` edit. New check: `python3 tools/checks/blocking_connect_edits.py`.
- **Shared crate `block-smoother` (BV0)**: plane block topologies with two-sided spacing laws, their TFI at moving vertices, and the fold-free variational smoother (Garanzha et al. 2021) with sliding walls, held lines and a warm start, without dependencies so that FoehnCraft can pin it by a tag for its moving relief valve grid. The hexahedral block smoother now runs the crate's corner energy and L-BFGS loop and gives bitwise the same grids.
- **Relief valve section in `block-smoother` (BV1)**: the block topology of FoehnCraft's container relief valve (20 blocks, 9,672 cells) with 0.5 mm cells at the four gap corners, rows that fan out away from the valve, sliding roof top, vent walls and plate underside and held seal lines; the plane smoother converges in 0.6 to 1.8 s per warm start from the seat to a lift of 15 cm without a fold (smallest corner sine 0.50 to 0.53).
- **Two more edge laws for block topologies** (BS-06): `growth` gives each
  end its own first cell and growth ratio, with an optional largest cell
  and even cells between; where these cannot fill the edge, the ratios are
  lowered (or raised, and the largest cell exceeded) and the block report
  names it in the edge's new `note`. `tabulated` takes the node positions
  as fractions 0 to 1 of the edge length, for grids taken over from other
  meshers (an ICEM CFD blocking, for example). Editing a block grid keeps a
  tabulated edge's nodes exactly. Existing laws and grids are unchanged.
- **The shared block crate `mesh-blocking` is on `main`.** The crate behind MurmelCraft's blocking editor, with the block file, its check, the templates, the edits, the wall queries and the build and connect functions, was finished on the retired `integration` branch and now joins everything `main` has gained since: `growth` and `tabulated` edge laws, periodic pairs, zones with kind and material, and the finned pipe template all work through the shared crate. The new `block.*` tools of the editor (`block.weld_vertices`, `block.set_faces`, `block.set_tie`, `block.set_edge_way`, `block.set_block_name`) come with it. The editor's recipes are format version 1.3, because `main` uses 1.1 for periodic pairs and 1.2 for zones; files that the editor's first builds wrote as 1.1 are still read, and are written as 1.3 from then on. `block.set_faces` refuses to make or end a periodic pair, which takes both patches (`block.set_patch` ends one). For code that uses the crates: `Motion`, `Pairing`, `ZoneKind` and `ZoneTag` now live in `mesh-core` beside `PatchRole`, `PatchFile` has the field `periodic` and `TopologyFile` the field `zones`.

#### Meshes from other programs

- **Take over an ICEM CFD blocking** (BS-37): the new tool `icem.import`
  reads an ICEM CFD text blocking (`.blk`), with its geometry file (`.tin`)
  for the patch names, into a block topology: vertices, live blocks, node
  counts, edge spacings as `growth` laws and one patch per family. Edges
  stay straight (no projection onto the geometry yet) and spline bunching
  is read as a growth law and reported. The file layout was inferred from
  sample files; `research/icem-blk-format.md` gives the rules and evidence.
- **ICEM import reads more blockings** (BS-37): more sample files import (negative surface entities, split blocks with a second list, intervals
  read by count, "not set" spacings of 1e10); vertices a split block lists without a position
  are placed by a trilinear fit and counted; edges tied to a curve in `EDGE_CURVES` follow it
  (`bspline` and `unstruct_curve` of the `.tin`) as spline edges. The topology is written even
  when `block.check` fails, and the result says so.
- **Connect ready-made part meshes** (MD-28): `mesh.connect` reads Fluent `.msh` files (ASCII and binary, names and roles as MurmelCraft reads them),
  copies a passage round its axis and welds the copies along the file's periodic face pairs,
  keeps one cell zone per part with `[[mrf]]` tables for rotating parts, and writes the surfaces
  where parts meet as checked pairs of interface patches. Large part meshes
  connect into one mesh. New reader `mesh_io::fluent`, new
  `HandoffMesh::from_faces` for meshes that already list their faces.
- **Imprinted and sliding interfaces in `mesh.connect`** (MD-28): an interface can now be
  imprinted (`"join": "imprint"`: both sides put onto one cylinder, cone or disc about the axis
  and cut into each other, so the cells share faces: one conformal mesh for FoehnCraft's
  `[[mrf]]`) or written as FoehnCraft's `[[sliding]]` pair (`"join": "sliding"`:
  `<rotor>_rotor_interface` and `<rotor>_stator_interface`). Boundary zones can be renamed and
  merged by name or `*` pattern (`"rename"`), and the tables carry `[[mrf]]` or `[[sliding]]`
  by the joins chosen. All interfaces of a machine can be imprinted into one mesh of closed
  cells. Method note `research/imprint-interfaces.md`.

#### Feature lines, small features and heal

- Feature lines: a thin gap narrower than one cell that ends blind (a clearance groove, a blind slot) is listed with the action `cap`, and `kofl mesh` closes it with a flat wall across its mouth before meshing (`capped_gaps` in the report). A gap open at both ends is never capped. The shared crate `mesh-features` has the new step `cap_gaps`/`apply_caps`.
- **Feature edges: requirements and the shared crate.** New requirements FE-01 to FE-16 (section 4d): the mesh follows only feature lines marked `keep` and goes over every other line, in four steps (detect, keep or relax, small features, mesh), stored in MurmelCraft's surface file 1.1. The new crate `mesh-features`, which MurmelCraft will share, finds the feature lines of a triangulated surface (chains with corners and loose ends, continued along weaker edges), proposes keep or relax for each with a reason, and lists short lines, narrow faces, thin gaps and thin walls with an action. `kofl mesh` does not use it yet.
- **Heal checks** in the shared crate `mesh-features` (HEAL-01, HEAL-02): `heal::check` lists what is broken in a triangle soup as read from a file (near-equal points, duplicate triangles, zero-area and needle triangles, winding, inward shells, holes and open borders, non-manifold edges, fins, loose pieces, self-intersections, almost planar patches), each item with its place, triangles, default repair, whether it stops the mesh and a stable code with its numbers. Made-up broken boxes come with the crate and as STL files (`crates/mesh-features/fixtures/heal/`).
- **`kofl mesh` takes sizes from the prepared surface file** (HEAL-09): the file's smallest gap cell (the smaller of it and `advanced.thickness.min_size` is used, and the report names both), its zones with smaller cells, and a cell size set by hand on a thin gap or wall with the new `feature.small` inputs `resolve` and `cell_size` (the gap no longer stops the run and its walls get that size).
- **Repair self-intersections** (`repair_intersections`, maintainer's card "cut first, fill if the cut fails"): crossing triangles are cut exactly along the crossing and the parts inside the solid dropped (winding numbers, as in Zhou et al. 2016); a place the cut cannot resolve is removed and filled, and each place reports `cut`, `filled` or `left` with the reason. Coplanar triangles that share a point are no longer reported as crossing.
- **Heal repairs** in `mesh-features` (HEAL-03, HEAL-04): `weld`, `remove`, `flip`, `orient_outward`, `opening` and `fill_hole` (flat cap or a smooth patch that continues the walls), `split_non_manifold`, `remove_fin`, `remove_pieces` and `flatten`, each returning the new soup with maps from new to old points and triangles so patches and marks follow.
- **Faster heal calls on 1 M triangles** (HEAL-11): checks 1.10 → 0.9 s, weld 0.62 → 0.37 s (near points looked for only across the cell walls they are near), smooth hole fill 0.51 → 0.21 s (thin-plate energy solved by preconditioned conjugate gradients), gap width 2.26 → 2.05 s (nearer box first).
- **Per-zone min size** (`SizeZone`, a ball or box with its own smallest cell, in `SmallOptions` and `FeatureSettings`) and **the stored JSON types in `mesh-features`** (`FeatureSettings`, `StoredSmall` with `cap` / `not_capped`, `HealLog`), shared by MurmelCraft and KoflCraft; `mesh-engine` now stores its feature settings and small features with them, and older files still read (HEAL-07, HEAL-08).
- **Gap width per triangle** (`GapWidth`, the shape diameter function on the fluid side, the same code the gap caps use, with `update` after points moved), **triangles of every small feature**, **funnels** beside caps and resolved rings, **the wall each cap closes** (`Cap::wall`, which `kofl mesh` now takes for the cap's patch) and stable codes for why a gap is not capped (`NotCapped::code`, `CAP01` to `CAP06`).
- **Cells merged across poor faces.** The new setting `advanced.merge_cells_above` (an angle in degrees, off by default) makes the polyhedral mesher merge the two cells of every interior face more non-orthogonal than the angle into one polyhedron, worst face first, where the merged cell passes the solver rules and the faces around it get better; a neighbour that blocks a merge may join it, up to four cells. No point moves. The report lists the merges, the faces above the angle before and after, and the worst faces left with their place (`merged_cells`). The median dual and hex cores only (CORE-11).
- **`kofl mesh` can follow only the kept feature lines.** New setting `advanced.feature_lines` (off by default): the wall remesh takes its feature lines from the keep or relax proposal of `mesh-features` instead of every edge over the feature angle, sizes thin gaps with three cells across, and stops before meshing with the gap's number, size and resolving cell size when a gap is thinner than three of the smallest cells. The report lists kept and relaxed lines and the small features under `scaffold.build.feature_lines`. For every build: a wall point where more than three wall directions meet, or where the mitered direction hardly leaves one of its facets, now gets the direction all its facets see best instead of an error; an opening a hair out of plane (single-precision STL) is laid flat; the "off-plane port vertex" and "no common inward wall direction" errors name the place. `mesh-features` takes cell sizes per point (`CellSize`).
- **Keeping the second line of a narrow ring by hand keeps both.** The proposal relaxes the weaker of the two lines beside a face narrower than a cell. When a person kept that line by hand, the proposal relaxed the other one in exchange; now a narrow face with a line kept by hand is left alone, so the mesh resolves the ring.
- **Narrow rings are resolved.** A face narrower than a cell between sharp lines (a chamfer, a valve seat, a small step) that is at least as wide as the smallest cell and at least four cells long keeps all its lines. `edge.propose` and `feature.small` list it as a narrow face with the action `resolve` and its width; `kofl mesh` gives the wall there cells of that width and the wall layers at most half of it (`resolved_ring_edges`, `narrowest_resolved_ring`, `layers_limited_at_rings` in the report). Slivers still give up their weakest line. Where a sliver runs out on a kept line the layer direction no longer travels sideways (the layer fronts collided there).
- **Run report of `kofl mesh`** (FE-10, FE-11, HEAL-10): every polyhedral run writes a TOML report, `foehncraft.report.toml` beside the mesh or `OUT.report.toml` beside the output when it fails: the surface's BLAKE3, per small feature (by the surface file's number) what was done, the cell size reached, the wall layers and the cells and worst faces near it, the places with poor faces away from every feature, whether the wall follows each kept line and how far it passes each relaxed one, and on failure the code, message, last stage and the nearest small feature and line.
- **Shells with a free edge no longer lose a boundary face in the hand-off.** Where the boundary pieces on the front and the back of a zero-thickness shell would merge into the same polygon (their inner points are doubled, the free edge is not), both sides now keep their pieces instead of one face being listed twice. This error ("a boundary face is listed twice") now names the face's position and its two patches.
- **Feature lines in the surface file, and tools to prepare them.** KoflCraft reads and writes surface file 1.1: the feature lines as VTK line cells with class (keep, relax), origin (automatic, by hand) and reason, and the small features with their actions; 1.0 files still open, and ParaView and VTK open what KoflCraft writes (the HDF5 writer now writes variable-length strings). New tools `edge.detect`, `edge.propose`, `edge.set`, `edge.list` and `feature.small` prepare a surface step by step; marks by hand always win and survive a new proposal or detection. `kofl mesh` given a prepared file follows exactly its kept lines, with no setting, and a thin gap a person let go no longer stops the run. New page docs/feature-lines.md. In stored small features the resolving size is now `cell_size`.
- `kofl mesh`: wall layers on a resolved narrow ring now taper to 5 percent of its width at the ring's lines (was half), so they no longer fan into the corner of a small step such as a 0.5 mm step at a cylinder top.

#### Porous structures

- **Porous structures, stage 1** (PS-01 to PS-56, new section 4f): the shared crate `mesh-porous` (also used by MurmelCraft) describes TPMS lattices (gyroid, Schwarz P and D, I-WP, Neovius, Fischer–Koch S, F-RD, Lidinoid, Split P and your own periodic formula; sheet, network or surface) and straight-channel honeycombs (square, rectangle, hexagon, triangle; cpsi or pitch, wall in mm or mil, channel fillets) as solid fields, read from the new file `koflcraft.porous` 1.0 (TOML). `kofl porous new|inspect|cell` (tools `porous.new`, `porous.inspect`, `porous.cell`) write a starter file, check a file and make a zone's periodic unit cell as a closed STL with a report: solid fraction, wetted area, hydraulic diameter, a sheet's measured wall, a honeycomb's open frontal area and hydraulic diameter beside the closed forms. New codes POR001 and POR002. No grading, housing or mesh yet.
- **Porous structures: the preview's WGSL** (PS-39): `mesh_porous::wgsl` generates the GPU code of a zone's solid field for MurmelCraft's live preview from the same formulas as the CPU field (a test checks they agree to 1e-12, and naga validates the WGSL of every type, a typed formula and a honeycomb); every number goes into one uniform, so a slider needs no new shader. `parse` and `write` read and write a `koflcraft.porous` file without and with the checks, for an editor.
- **Porous structures in a housing** (PS-12, PS-13, PS-28 to PS-34, PS-41, PS-55): `porous.house` puts a TPMS or honeycomb structure into a housing from an STL (in mm unless told otherwise) or STEP file. It says whether the file is the metal or the space inside it, finds the openings and makes them ports, and gives the structure the usual join: a fillet and walls that grow thicker towards the housing for a TPMS, a skin and filled rim channels for a honeycomb. `porous.body` writes housing and structure as one closed solid (STL) with a report: separate parts, trapped pockets, which ports each passage reaches, whether two fluids meet, porosity and wetted area. A port can keep a space free (`clear`) or feed one of the two passages only (`passage`, `seal`), which also plugs a honeycomb by turns. The file `koflcraft.porous` is 1.1 with a housing; files without one stay 1.0. `mesh_porous::wgsl` draws the joined field for MurmelCraft's preview.
- **Grading of porous structures** (PS-07, PS-10, PS-23, PS-24, PS-27, PS-56): walls and cells change in size across the part. `porous.grade` (`kofl porous grade`) sets profiles along x, y, z and the distance r from the lattice axis (constant, linear, power, smooth or a table) and formulas of x, y, z, r and the distances to the housing, a port or a datum, as factors or as lengths added. Cell sizes along their own axis are met exactly; sizes by formula come from the phases that fit the wish best (least squares, solved by cosine transforms), and the report says where they miss it. `frame.cylindrical` puts a whole number of cells round an axis, and `[zone.grade.blend]` turns one TPMS type into another. Walls keep the thickness asked for through all of it. `porous.inspect`, `porous.cell` and `porous.body` report the thinnest and thickest wall and the smallest and largest cell with their places; a wall that vanishes or fills its cell is said, never changed. The file `koflcraft.porous` is 1.2 with a grading; other files keep their version. `mesh_porous::Lattice` holds a zone with its phases, and `mesh_porous::wgsl` draws it.

#### Polyhedral meshing

- **Flat walls: the wall recovery ends where it used to split without end.** Two flat plates across a box (as `shells`, or as the contacts of `domains`) could stop `kofl mesh` with "the wall could not be recovered in the volume mesh" after 41,431 points, depending on where the plates were. The recovery split a wall edge that was not Delaunay in its plane, and then split the edges that split had left, again and again. It now flips those edges in the plane instead. The wall keeps its shape exactly, and a wall that needed no recovery point gives the same mesh as before; the one-tube furnace needs 23 recovery points instead of 48.
- Fixed: tiny cells where interior points of the tetrahedral scaffold
  piled up beside an obtuse surface triangle, from both sides of a contact
  between two regions (1,192 cells down to 2e-17 m3 in one spot of the
  heat exchanger). The refinement now refuses a circumcentre inside the
  smallest sphere through a surface triangle (Shewchuk's encroachment
  rule). Heat exchanger at 5.5 mm: smallest cell 7e-12 m3, faces above 70
  degrees non-orthogonality 5,095 to 2,732, faces with skewness above 0.9
  740 to 301, build 116 s to 100 s. Other meshes change by a few cells
  (the test elbow: one more split cell). `report.json` counts the refused
  points as `scaffold.build.encroached_points`.
- Fixed: a tetrahedron of no volume on two triangles of an inner surface
  (a shell, a contact between regions) is removed also where the
  tetrahedra on its side leave no room for the edge removal: the surface
  takes the other diagonal of the quadrilateral and the old one is
  removed on the far side. Four corners of a contact face on one circle
  with the points below lined up under them (the side of a swept plate,
  a tube end) left such tetrahedra, and the mesh was refused with cells
  of no volume (`MESH006`). The scaffold report counts
  `turned_inner_diagonals`.
- Changed: the hand-off joins the boundary faces one cell has on one
  patch into one polygon per flat side. Before, they were joined only
  when all of them lie in one plane, so a cell at an edge of the wall
  kept every small piece, and FoehnCraft measures each piece against the
  cell centre. On the duct assembly of the fixtures the faces over 70
  degrees that FoehnCraft counts go from 15 to 1. Cells, volumes and
  patch areas do not change; curved wall pieces stay as they are.
- Fixed: a face of a split polyhedral cell could be wound inwards (CORE-04).
  The quadrilateral of a corner piece on a face of its tetrahedron took
  its winding from the middles of the edges, and a middle that the wall
  corners moved onto the exact STEP face can lie on the other side of a
  flat tetrahedron. The part of a split cell with that face was then not
  closed, and one such cell sent the whole mesh back to flat wall faces
  (the heat exchanger with swept tube walls: 2 of 356,672 cells, 583,746
  cells instead of 407,729). The winding is now read from the corners of
  the tetrahedron.

#### Motion transfer

- **The overlap transfer reads SU2 meshes.** `kofl motion transfer` and the `motion.transfer` tool take 2D and 3D ASCII SU2 files; a 2D file is extruded by `--thickness` as the solver extrudes it, so a FoehnCraft run on one SU2 mesh can start another mesh of the same domain (`[initial.from]`). `--closure` sets the largest share of a cell the other mesh may leave uncovered.
- **Moments about the cell centroid.** The closure of the first moments is now measured about each cell's own centroid, so a partly covered cell no longer depends on the origin (0.95 before, 2.8·10⁻³ now on a plume mesh of 381 500 cells).

#### Patches, limits, documentation and release files

- Release files: the Windows build of the Executables workflow gives rustc's threads 64 MiB of stack (`RUST_MIN_STACK`), because thin LTO of the STEP reader's `step-io` crate overflowed the default stack and the 0.6.0 release got no downloads at first.
- **READMEs use neutral hardware names.** CPU and GPU instead of vendor brand names; vendor names remain only in build flags, crate names, macOS signing steps and other places where an instruction needs them.
- **MCP input limits are soft and much higher.** The server now reads files up to 1 GiB (was 8 MiB), STLs up to 5,000,000 facets (was 100,000 for duct builds, 200,000 for patch tools) and builds up to 5,000,000 cells and 8 GiB of output (was 500,000 and 1 GiB). A file over the size limit no longer fails with an I/O error: like every other limit it asks the person to allow it once. The command line still has no limits.
- **Meshing tools guide.** `docs/meshing-guide.md` shows which mesher and tool fits which geometry, how to call each one, and which of them combine, with two combination matrices, typical tool chains and the combinations that do not work yet. The README and the recipes link to it, and AGENTS.md now asks every feature PR to keep it up to date.
- **Kraxn files once, without the version in the name.** The release attaches Kraxn as `kraxn-macos-universal.dmg`, `kraxn-windows-x86_64.exe`, `kraxn-linux-x86_64.tar.gz` and `kraxn-linux-aarch64.tar.gz` only, no longer also as identical `kraxn-<v>-…` copies. The download links (`releases/latest/download/…`) stay the same.
- **STL reader: a solid may end with `end solid`.** Some exporters end an ASCII solid with `end solid` in two words instead of `endsolid`; the reader refused such a file at its last line. It now reads it like `endsolid`, with the solid's name or without; a different name is still refused (BS-35, tolerant reader).
- **Status exchange with MurmelCraft.** New `docs/exchange.md`: one file where the KoflCraft and MurmelCraft coordinators record their running threads, merged PRs, what they wait on and open questions.
- **`patch.propose`: the `neighbours` of a region are ids.** The result lists for every region the regions across its rim. They were documented as ids (a region's `id` is its lowest facet) but written as positions in the list, so on a box the side `xmin` named the opposite side `xmax` among its neighbours, and two regions that do not exist. They are ids now, in increasing order. No proposal changes: patches, names and roles are as before.
- **No names of third-party test data in the repository**: the ICEM import docs, comments, research note and changelog no longer name the test case whose blocking files the layout was read from (the maintainer does not know its licence); they say "sample files". No code changes.
- **Bills of materials with every release.** `tools/sbom.sh` writes a
  CycloneDX 1.6 file for each program and release target; Executables
  attaches them to the release and lists them in `SHA256SUMS.txt`.
- **Known vulnerabilities stop a release.** `tools/vulncheck.sh` checks the
  lock file against the RustSec advisories, in CI on every push and pull
  request, once a day, and before each release.
- **Updated dependencies:** `serde_json` 1.0.157 (RUSTSEC-2026-0649, -0650,
  -0659: deeply nested JSON could end the MCP server) and `serde` 1.0.230
  (1.0.229 was withdrawn).
- **Release files: an Intel Mac can build the Mac programs.** Run by hand, the Executables workflow takes the kind of Mac (`mac_runner`), for days when GitHub has no Mac with Apple silicon free; both kinds build the same universal programs.
- The code passes the checks of Rust 1.101 (a new Clippy rule); nothing changes in what the programs do.

## 0.6.0 (2026-12-08) – block grids on CAD, an engine head template, rotor zones

**In one paragraph.** KoflCraft 0.6.0 makes the block-structured path the
one to watch. Block topologies get a fold-free variational grid by default,
whose boundary nodes slide on the walls they lie on: analytic cylinders and
tori, STL walls and the exact trimmed faces of a STEP file, along creases
and CAD edges that the engineer keeps or relaxes. A hand-made template of a
4-valve pent-roof engine head, ports and stem collars included, meshes on
the head's STEP faces with all hexahedra, its valve grids held rotationally
symmetric, and its smoother runs 3.5 times faster than when it was first
built. The polyhedral mesher splits tangled cells, so every written mesh is
free of them, and meshes walls of surfaces of revolution at every valve
lift. Motion bundles are now built from mesh files and from an STL with an
epoch planner, and the fluid can be split into a rotor and a stator zone
for FoehnCraft's moving reference frame or a sliding mesh.

### Highlights

- **Variational block grid (B1), the new default for block topologies**:
  the lowest worst-cell non-orthogonality of all block grid algorithms on a
  ten-case benchmark (B0).
- **Block grids on the geometry (B2)**: nodes slide on cylinders, tori,
  STL walls and exact STEP faces, along creases and kept CAD edges;
  `step.inspect`, `block.set_surface`, `block.set_edges`.
- **Engine head block template (B3)**: 1,920 blocks, 365,996 hexahedra on
  the STEP faces of a scripted 4-valve head; Mac check
  `python3 tools/checks/block_head.py` in about 12 minutes.
- **No tangled cells (CORE-09)** and **walls of surfaces of revolution at
  every position (CORE-10)**.
- **Motion bundles from mesh files and from an STL (KE2)**, with node
  weights and an epoch planner.
- **Rotor and stator zones (MD-01, MD-02, MD-05)**, the stirred tank as
  application.

### Upgrading from 0.5

- A block topology meshed by `kofl mesh` now gets the variational grid;
  `"mesher": {"block": {"kind": "elliptic", "wall_sliding": true}}` gives
  the 0.5 default. Block meshes therefore differ from 0.5.
- Polyhedral meshes split tangled cells: cell counts rise by 0.2 to about
  6 % (the gallery pages carry the new counts); a mesh that keeps a tangled
  cell is refused with `MESH006`. `mesh-evidence.json` is format 1.2
  (`summary.tangled_cells`).
- Meshes of surfaces of revolution (engine chamber) change: fewer cells
  where the boundary recovery flipped ties.
- Swept pipes of `--mesher auto` raise their cells around until they keep
  `advanced.max_wall_deviation` (Manifold coarse: 32 around, 56,278 cells).
- Motion bundles and transfer files are format 0.3 (a pair volume can be
  negative); 0.2 files are still read. A `crank_slider` with a pin offset
  and `tdc` now starts from true top dead centre.

### Known limits

- The engine head template is written by a script, not by `block.*` tools,
  and is not mapped onto other heads (parked, no second head at hand); the
  head check stops after 1,000 smoother steps (minimum scaled Jacobian
  0.046 at the intake stem collars).
- No automatic blocking yet (B4); no viewer for edge classes or revolutions.
- Motion bundles: no valve closure (KE3); `kofl mesh` still fails on the
  flat chamber at fine sizes over part of the cycle.
- Measured on Linux x86_64 and on the maintainer's Mac only where a check
  names it.

### All changes

### Block-structured meshing

- **Block-structured plan:** research note `research/block-structured-gridpro-gap.md` compares the block path with GridPro-class blocking (public material only) and sets out stages B0 to B7, starting with a fold-free variational smoother.
- **Block plan flagship:** the engine chamber fixture is the flagship target of rough blocking (B2) and geometry attachment (B3) in `research/block-structured-gridpro-gap.md`.
- **Variational block smoother (B1).** `mesher.block` takes `{"kind": "variational"}`: after TFI every node off the boundary, block corners and edges included, moves to minimise one fold-free energy that wants orthogonal cells with the TFI spacing (Garanzha et al. 2021), with orthogonality and first-spacing terms at walls; nodes on flat boundary pieces slide in their plane. It runs on all CPU threads. On a new ten-case benchmark it has the lowest worst-cell non-orthogonality of all block grid algorithms (pipe 30.4° → 13.7°, NACA 2412 C-grid 60.6° → 32.9°, round T-junction 66.7° → 54.2°). It is now the default grid of `kofl mesh` for block topologies (maintainer card); `{"kind": "elliptic", "wall_sliding": true}` gives the former default, and a topology with T-junctions now gets a smoothed grid instead of TFI.
- **Block smoother benchmark (B0).** `cargo run --release -p mesh-engine --example block_smoother_benchmark` grids ten topologies with TFI, elliptic and variational smoothing and prints one table (research/block-smoother-benchmark.md); three new topologies in `test-fixtures/block-bench/` (round T-junction, square-to-round duct, cylinder in a duct).
- **Block grid nodes slide on their walls (B2, part 1).** The variational block grid (the default of `kofl mesh`) now moves boundary nodes along the geometry they lie on: on the topology's cylinders and tori, on curved faces made by edge curves (airfoil sections, faces between curved edges, followed on a four times finer copy built from the edge curves), in the plane of flat pieces, along the curve where two of them cross (a pipe rim, a T-junction's intersection curve), and fixed where three meet or on a sharp crease such as a closed trailing edge. On the ten-case benchmark the worst non-orthogonality drops on the round T-junction from 54.2° to 38.2° and on the NACA 2412 C-grid from 32.9° to 27.5°, with wall nodes exactly on cylinders and within 0.0005 first spacings of the airfoil section. `"wall_sliding": false` in `mesher.block` keeps curved walls where TFI puts them. The acceptance run now also checks the variational grid with FoehnCraft.
- **Block faces on STL walls (B2, part 2).** A block topology's `surfaces` entry can now name an STL: `{"kind": "stl", "file": "port.stl", "patches": ["port_wall"]}` (optional `patch_map`), read relative to the topology file, next to the analytic cylinder and torus. The STL need not be closed; one wall patch is enough. TFI projects the face grids onto the facets (smoothed by Phong tessellation, sharp edges kept) and the variational grid slides the wall nodes on them: a pipe on a 64-facet STL grids exactly like the analytic cylinder (11.09° max non-orthogonality both). The new tool `block.set_surface` puts a block patch's faces on an STL, cylinder or torus. `block.check` names a block vertex that is off the STL and how far, and a patch name the STL lacks together with the ones it has.
- **Block grid nodes slide along creases (B2, part 3).** A sharp crease inside one STL surface or one curved wall (facets meeting at more than 30°, such as a pent roof's ridge) is now a feature curve: the variational grid slides the nodes on it along it instead of holding them, and a straight block edge whose ends lie on the crease follows it from the start, its nodes spaced along the crease with the edge's law (other straight edges on an STL are put on the STL). On a chamber under an STL pent roof whose ridge bows 0.08 above its block edge, the worst non-orthogonality drops from 27.5° to 18.1° and the ridge nodes sit on the roof instead of ten first spacings off it. The mesh report gives `surface_deviation` per surface (how far the grid's nodes are from the STL's facets and from the smooth surface, or from a cylinder or torus) and counts `on_creases` and `held_on_creases`; an edge put on a crease is marked `follows: stl_crease`. New bench case `pent_roof`; Mac check `python3 tools/checks/block_creases.py`.
- **Progress while the block smoother runs.** `kofl mesh` of a block topology prints a line on standard error every 30 seconds once the variational smoother runs longer than half a minute: the step of at most `max_iterations`, the time so far, at most how long to go, and whether a corner is still folded; a last line says when it is done. Short runs print nothing; the MCP server prints nothing. `2> progress.log` and `tail -f progress.log` follow a long mesh.
- **The engine head check shows where it is.** `python3 tools/checks/block_head.py` writes each step's log as it comes (`tail -f target/block-head-check/09-kofl-mesh-template-variational.log` follows the variational mesh) and shows the step's latest line, cargo's or kofl's progress, on its status line. Piped to `tee`, it prints the progress lines as lines.
- **Plan: the mapping of the engine head template onto other heads is parked.** No second head is at hand, so B3 ends with the hand-made template, the faster smoother and the head check; the block-structured plan goes on with B4, automatic rough blocking (research/block-structured-gridpro-gap.md, section 9).

- **Gallery.** Two new block entries with pictures: 143, the round T-junction with TFI against the variational grid, and 154, the barrel chamber on the faces of its STEP file (inputs in `examples/gallery/block/tee/` and `barrel/`). The NACA C-grid (44b) is drawn again with the new default grid, and the block gallery page and recipe name the variational grid as the default.

### Block grids on CAD (STEP)

- **STEP files are read (step 1 of block grids on exact CAD surfaces).** KoflCraft now reads STEP files into its own B-rep: bodies with their names and assembly placements, faces on their exact surfaces (planes, cylinders, cones, spheres, tori; anything else as a rational B-spline), edges on their exact curves, all in metres from the file's unit. Exact closest points on every one of these surfaces and curves are the base for putting block grid nodes on the CAD model itself (next step). The heat exchanger STEP reads with its 13 bodies and 117 faces. The reader is the `step-io` crate (MIT OR Apache-2.0), pinned and wrapped.
- **Block grids on exact STEP faces (B2, block grids on CAD, step 2).** A block topology's `surfaces` entry can now be the exact faces of a STEP file: `{"kind": "step", "file": "elbow.step", "bodies": [...], "faces": [...]}` (bodies and face numbers optional; `block.set_surface` writes it). Grid nodes go to the nearest point inside the faces' boundary loops (trimmed faces, classified in each surface's parameter plane, including seamless cylinder bands, sphere caps, torus segments and closed B-spline fillets). Edges between two of the faces sharper than 30° are creases exactly as the CAD has them: straight block edges with both ends on one follow it (`follows: cad_edge` in the report), and the variational grid slides the nodes on it along it. New tool `step.inspect` lists a STEP file's bodies and numbered faces with kind, size, a point and box. The benchmark's elbow on its STEP faces grids exactly like the analytic elbow (13.6°, wall nodes 1e-16 m off the faces); a chamber under a STEP barrel roof goes from 28.6° (TFI) to 13.1° with its nodes sliding along the curved roof edges. The mesh report gives `surface_deviation` of kind `step`. New bench cases `elbow_step` and `barrel_chamber`, fixtures written by `test-fixtures/block-bench/make_step_cases.py`; Mac check `python3 tools/checks/block_step.py`.
- **Keep or relax edges of block surfaces (virtual topology, B2 step 3 of block grids on CAD).** Every edge where two faces of an STL or STEP block surface meet now has a class: **keep** (exact: block edges on it follow it and their nodes slide only along it, also on tangent edges) or **relax** (its faces act as one surface and the grid crosses it). `block.check` proposes the classes under `surface_edges`, each with its reason: split lines, tangent edges and edges up to 30° are relaxed, sharp edges kept unless shorter than a grid cell (sliver) or beside a face narrower than one; it warns about kept edges no block edge runs along. New tool `block.set_edges` confirms or flips classes by edge number or face group (`keep`, `relax`, `auto`), stored in the surface's `edges` entry. Arcs and splines lying on a kept edge now keep their nodes on it. The mesh report's `surface_deviation.grid_faces` gives how far the grid's faces are from the surface beside each relaxed edge. New fixture `split_chamber.step` (split roof and floor, 10 mm chamfer): 14 edges kept, 7 relaxed; keeping the chamfer's top edge lets 31 more nodes slide along it. Mac check `python3 tools/checks/block_edges.py`.
- **Closest points next to the seam of a closed CAD curve or surface.** Grid nodes on STEP faces within one sample of the seam of a full circle, a swept circle (B-spline tube) or a revolved profile were projected onto the seam: Newton was clamped at the end of the parameter domain, and the loops of a trimmed face took a seam point at the domain's end for a pole, cutting a sliver one sample wide (3.75°) off the face. The mesh report then showed false deviations (2.8 mm on a 43 mm cylinder liner, 0.6 to 1.0 mm on valves, seats and ports of the engine head fixture of B3), and sliding nodes there were pulled onto the seam. Newton now goes on through the seam, and a pole is a point that moves neither way; on the engine head every node is within 0.07 mm of its faces after TFI (the chord of the edge curves). The heat exchanger, elbow, barrel and split chamber STEP cases are unchanged.

### Engine head template (B3)

- **Block template of a 4-valve pent-roof engine head, with rotationally symmetric valve and seat grids (B3, part 1).** New fixture `test-fixtures/engine-head/`: a scripted head of round numbers (bore 86 mm, two intake and two exhaust valves in a pent roof, seat recesses, spark plug pocket) as STEP and STL with 76 named faces, and `make_template.py`, which writes its block template (617 blocks, 97,552 cells at 3 mm cells) on the exact STEP faces. A topology can now name blocks under `revolutions` (a point and an axis each): the variational grid keeps their nodes in their meridian planes, and the nodes of one ring move together, so the valve and seat grids stay the same all round. The mesh report gives, per revolution, how far the rings spread and how far nodes are from their planes. On the head the minimum scaled Jacobian goes from 0.20 (TFI) to 0.47, every ring stays within 0.3 µm and the grid takes 6.6 minutes on 4 cores. Block edits keep the revolutions; splits into triangles or tets of a held block are refused. Mac check `python3 tools/checks/block_head.py`.
- **Engine head: intake recesses notched into the liner top (B3).** The intake valves of `test-fixtures/engine-head/` sit at x -19, y ±21 mm, so their recesses cut 0.47 to 0.91 mm into the liner (78 named faces). The block template follows the notch exactly with a pocket block on the crescent floor and strip blocks beside the two tips, outside the held valve rings (857 blocks, 144,904 cells at 3 mm). Minimum scaled Jacobian 0.112, set by the three walls that meet at each tip; every block away from the tips reaches 0.37, rings stay within 2.4 µm. The descent stalls just above its stopping rule, so the Mac check `python3 tools/checks/block_head.py` caps it at 4,000 steps (38 minutes on 4 cores).
- **Engine head: ports reshaped for their blocks (B3).** In `test-fixtures/engine-head/` each port branch now turns D-shaped before the trunk, so the two branch ends and a flat 2 mm nose fill the trunk start with square corners instead of four zero-angle cusps, and each stem boss ends 2 mm below the lowest point where it meets the port wall, so its flat end is a full ring (102 named faces). The bend is gentler (trunk start at x = ±58, z = 48, bend radius at least 1.6 port radii, where it was 0.9 and the inner wall folded slightly). Each branch is one loft from inside the seat stack to the trunk, with a circle every millimetre along the throat, which keeps the throat within 1 µm of its cylinder. The block template is unchanged (857 blocks, 144,904 cells) and meshes the new fixture as before; the port blocks come next.
- **Engine head: the ports are blocked, with a collar round each stem (B3).** The block template of `test-fixtures/engine-head/` now reaches the inlet and outlet (1,920 blocks, 365,996 cells at 3 mm): each port branch is a swept O-grid from the throat to the trunk, a held column of blocks runs round each valve stem up to its boss, an O-grid wraps the stem and the boss inside the port, and the trunk takes both D-shaped branch ends and the 2 mm nose. All hexahedra. After 4,000 smoother steps the minimum scaled Jacobian is 0.099 (intake stem collars; the notch tips stay at 0.112), the worst wall angle 71.4° (TFI 84.7°), every wall node within 0.3 µm of the STEP faces, no tangled cells. The Mac check `python3 tools/checks/block_head.py` takes about 90 minutes on 4 cores.
- **Faster closest points on STEP faces.** Grid nodes sliding on trimmed CAD faces skip faces and boundary curves that cannot be nearer, and B-spline evaluation no longer allocates memory: a smoother step on the ported head takes 2.2 s instead of about 9, with the same points.
- **Narrow wedges between CAD faces.** Where two exact faces meet at a sharp edge (29° where a stem boss leaves the port wall), the smoother no longer takes them for a smooth seam; nodes on the edge stay on both faces (they were up to 23 µm off one of them). The mesh report's `from_exact_faces` now also gives `at`, the node farthest off.
- **Engine head check in about 30 minutes.** `python3 tools/checks/block_head.py` now runs the variational grid of the ported head for 1,000 steps instead of 4,000 (28 min on 4 cores instead of 89). It asks for a minimum scaled Jacobian above 0.04 (0.046 measured at the intake stem collars; TFI 0.036) and 0.28 past the 60 lowest blocks (0.30 measured), a worst wall angle below TFI's (75.8° against 84.7°), every wall node within 1 µm of the STEP faces, no tangled cells. For the 4,000-step numbers set `mesher.block.max_iterations` to 4000.
- **The block smoother projects wall nodes about 3.5 times faster on STEP faces.** Each sliding node keeps a hint at every rebase: the face its closest point lies on (or the few faces near a node on a face edge) and how near any other face comes. A projection then searches only those faces whenever no other face can be nearer, and the trim test of a face reads only the loop segments its ray can meet. The ported engine head takes 7.9 minutes for 1,000 smoother steps on 4 cores instead of 28, and the mesh file is the same to the bit. `python3 tools/checks/block_head.py` now runs in about 12 minutes after the build.

### Polyhedral and swept meshing

- **No tangled cells (CORE-09).** A polyhedral cell could be closed, have a positive volume and no inverted face and still have two faces passing through each other, so that it covered a piece of space twice: the solver takes a face as triangles from its node average and all pieces between two cells as one face, and where two pieces met at a sharp angle (on top of the wall layers at a convex wall edge) the fan of the merged face cut through a neighbouring face. An engine chamber mesh had 79 such cells in 33,652, the fine elbow 11 in 14,771, the coarse Manifold 57 in 59,012; the overlap of two such meshes (`kofl motion transfer`, polyhedral events of a motion bundle) had negative pairs and did not add up.
- **The check.** Every mesh that is written is checked cell by cell: the fan triangles of a cell are tested pair by pair with exact side decisions on the mesh points, after a cheap sieve, with an allowance for rounding so that flat faces and faces that only touch do not count. It names the same cells as the overlap of the mesh with itself (79 of 79 on the chamber) in 0.7 s instead of 46 s. `mesh-evidence.json` is format 1.2 with the added key `summary.tangled_cells`; a mesh with a tangled cell is not written (`MESH006`, with the count and a place).
- **The mesher.** In `kofl mesh` (polyhedral) a tangle is one of the solver rules: a cell that would be tangled is split into parts until none is, like a cell that breaks another rule. Cell counts rise by 0.2 to 1.2 % on most meshes (chamber 34,050, elbow fine 14,797, Manifold coarse 59,580, seven-tube furnace 223,340, heat exchanger shell side 179,946; the elbow at the default level 5,319 instead of 5,307), by 2.8 % on the one-tube furnace and by about 6 % on the two gallery meshes with the most tangled cells (pipe with baffle and plate 36,311, hex-core furnace 18,930); the largest non-orthogonality of the chamber, elbow and Manifold is unchanged, and each of those overlaps itself exactly. The gallery pages carry the new counts. The Gmsh file fans a part of a split cell from the cell's own corner where no other point sees the whole part, instead of from a new point at the same place.
- `cargo run --release -p mesh-engine --example tangle_benchmark -- MESH.vtkhdf` compares the check with the classical star-shaped rule and with the self-overlap on any mesh file; `python3 tools/checks/tangled_cells.py` is the one-command check of this change.
- **Walls of surfaces of revolution mesh at every position (CORE-10).** `kofl mesh` failed on the engine chamber with a 45 degree seat at 19 of 61 valve lifts between 2 and 8 mm, and on the flat valve with `size.max` 0.005. Every planar facet of a CAD surface of revolution has its four corners on one circle, so both of its diagonals are Delaunay, and the wall and the tetrahedralization picked different ones. The boundary recovery split such edges without end at the valve stem (down to 10⁻⁸ m, or until its budget), and tetrahedra of no volume on a wall facet or across the valve–seat gap gave cells with a negative pyramid. The recovery now flips the wall to the tetrahedralization's diagonal where the choice is such a tie (the wall keeps its exact shape). A flat tetrahedron on two wall triangles of one plane is left outside. A flat tetrahedron across a gap gets a point at its centre. All 61 lifts mesh, with 13.5 % fewer cells and a smaller largest non-orthogonality (88.6 against 89.9 degrees over the scan); the chamber of the motion gallery has 29,297 cells at 8 mm instead of 34,050. The elbow, the Manifold, the furnace, the cylinder and the T-junction give the same meshes as before. The scaffold report counts `recovery_flips` and `flat_wall_tetrahedra`. Note: research/flat-wall-recovery.md.
- The region proposal keeps its scaffold as it was (`ScaffoldOptions::flat_walls` off there), so sweep cuts and the remainder behind them do not change.
- **Hand-over of tangled moved cells: moments.** A pair of the overlap with a negative piece (a moved cell that passes through itself, kept since format 0.3) can have its centroid outside both cells. Its centroid was clamped into the boxes of the two cells, as for a rounded sliver, which moved the moment it hands over: two seat chamber meshes (lift 2.6 and 2.2 mm) did not hand over (moments 2e-9, limit 1e-10). Only a pair of positive pieces is clamped now; that hand-over closes to 1.6e-12.
- `python3 tools/checks/seat_chamber.py` is the one-command check of this change.
- **Wall offset of the polyhedral scaffold no longer turns slivers over on another machine.** An interior scaffold node near a box edge next to a cap could move with the full wall layers a few tetrahedra away while the layers next to it had yielded, and turn a thin tetrahedron over that no squeeze of the walls repaired ("inverted scaffold tetrahedron ... after wall offset"). Whether it happened hung on the last bits of the scaffold, so `square_tee_and_fork_join` failed on macOS only. Such a node now takes the longest share of its offset (1/2, 1/4, ... or none) that keeps every tetrahedron around it valid; everywhere else the offset is unchanged. The fork shifted by a few centimetres, which failed at 3 of 16 shifts on Linux too, now joins at all of them (test `shifted_fork_keeps_its_scaffold_valid`).
- **Swept pipes keep to the wall deviation, so `--mesher auto` leaves no gap at the coarse level.** At 16 cells around, a round pipe's section polygon cut up to r(1 - cos 11.25°) off the wall (0.48 mm on the Manifold's 50 mm pipes, against `advanced.max_wall_deviation` 0.15 mm of the polyhedral wall), and 0.57 % of the Manifold stayed unmeshed, which failed the full acceptance run. Each sweep now raises its cells around (a multiple of 4, at the same axial spacing) until the chord sag of its sections is within `advanced.max_wall_deviation`. Manifold coarse: 32 around, sag 0.12 mm, unmeshed 0.09 %, faces over 70° 3,868 → 2,412, 56,278 cells (was 39,530). The report gives `cells_around_requested` and `max_wall_sag` per sweep.

### Rotor and stator zones

- **Rotor and stator zones (MD-01, MD-02, MD-05).** The new settings key `zones` splits the fluid into a rotor zone, a region of revolution given by a meridian profile about an axis, and a stator zone. The interface is meshed as a surface of revolution at the local size and built into the tetrahedral scaffold as an inner surface, so both zones share every interface face; wall layers grow on the walls of both zones. `"interface": "internal"` (default) welds the two sides into interior faces for FoehnCraft's moving reference frame (`[[mrf]] zone = "rotor"`); `"patches"` keeps them as the boundaries `stator_to_rotor` and `rotor_to_stator` (role `interface`) for a sliding mesh. The report's `zones` section gives the cells per zone, the interface area of each side and `frame_flux`, how far the faces are from a surface of revolution (what FoehnCraft's MRF003 measures). Gallery: the 12 L stirred tank of Lugo-Hinojosa et al. (2025) with flat and tubular baffles; check: `python3 tools/checks/rotor_zones.py`.
- The median-dual core splits a failing cell so that its pieces on a welded interface stay single faces, and its quality check judges the interface as the hand-off joins it; slip pieces of a layer front are split where they fold round a corner, and the fold error names a point and the remedy.
- **A shaft through the top of a rotor zone.** A rotor profile closed on the axis may now be crossed by a wall, such as a shaft leaving the zone through its top: where the profile's last piece meets a patch edge round the axis, the end moves out to it and the interface stops at the wall. The stirred tank (application A4) uses it: its rotor zone ends at C + 22 mm, the shaft split there into `shaft_wall` and `shaft_upper_wall`, instead of a 12 mm column up to the liquid surface, which FoehnCraft found unstable where the interface met the surface. The tank's shaft now has 48 facets round it.

### Motion bundles

- **Motion bundles from mesh files of any geometry (KE2a).** `motion.build` takes `"case": "mesh"`: one or more mesh files (as `kofl mesh` writes them), each stored at the angle `rest` where its bodies stand, and the bodies by their patches, sliding patches, axis and motion law. Every node gets a weight per body (the point array `weight_<body>`), every mesh is moved through its range and certified, and the events between the meshes are found by the polyhedral overlap of KE1; an event that does not close is refused (requirements MOT-18 to MOT-20, [docs/motion-bundle.md](docs/motion-bundle.md), section 8).
- **Five weight methods, RBF by default.** `weights.method` is `rbf` (Wendland C2 radial basis functions on farthest-point wall centres, the default), `harmonic` (polygon Laplacian on the cells), `graded` (diffusivity 1/d^n), `biharmonic` or `idw` (wall nodes by their area share). The Laplace-type solves use conjugate gradients with a smoothed aggregation multigrid. On an engine chamber with a piston and an offset valve RBF gave the longest life of a mesh at 0.2 to 4 s; benchmark and literature (graphics first: Botsch and Kobbelt, Bunge et al., Sawhney and Crane, the Inria Nancy group) in [research/motion-node-weights.md](research/motion-node-weights.md).
- **Limits as good as the stored mesh.** A mesh of any geometry is held to the larger of `limits` and its own worst value at rest (non-orthogonality plus 2 degrees, aspect ratio times 1.25): `kofl mesh` meshes have faces of 80 to 88 degrees at rest at convex edges. The report keeps the asked and the raised limits and names the worst face of each epoch with its position; a mesh that breaks its limits is refused with the epoch, the angle and the place.
- New test geometry `test-fixtures/engine-chamber/` (generated by `make_chamber.py`: bore 86 mm, piston, offset valve with a 45 degree seat and rounds at the stem), the benchmark `cargo run --release -p mesh-engine --example weights_benchmark`, and one command that checks the stage on a machine, including a hand-over between two meshes of the chamber from `kofl mesh`, `python3 tools/checks/motion_weights.py`.
- Not in this stage: the epoch planner (which angles, moving the STL and remeshing; KE2b). Two meshes of the engine chamber from `kofl mesh` (valve lift 8 and 7.6 mm) hand over to 1e-14 since the mesher splits tangled cells (CORE-09).
- **The epoch planner (KE2b): motion bundles from an STL.** `motion.build` takes `"case": "stl"`: one closed STL with its patch map, the `kofl mesh` settings and the bodies. KoflCraft moves the STL to an angle (facets of a body rigid, facets of a sliding wall stretched along the axis, so the moved STL bounds the same domain as the moved mesh), meshes it with `kofl mesh`, gives the nodes their weights and moves the mesh through the cycle until a limit breaks; the next mesh is made there. The bundle is certified and handed over as with mesh files, and its index holds the plan, so the same configuration builds the same epochs again (requirements MOT-21 to MOT-23, [docs/motion-bundle.md](docs/motion-bundle.md), section 8).
- **Meshes stored ahead serve both ways.** By default (`plan.placement` = `both_ways`) a mesh is stored ahead of the start of its epoch by what the last mesh lived backwards, so it also serves the angles before it. On the flat-valve chamber (valve 8 → 2 → 8 mm) that gives 7 epochs from 12 meshes, against 9 epochs from 10 meshes for the classic sequence (`start`, Lucchini et al. 2014), in the same time; benchmark and literature in [research/motion-epoch-planner.md](research/motion-epoch-planner.md).
- **Planning around the mesher.** Where `kofl mesh` cannot mesh the moved STL, or the new mesh breaks a limit before its epoch starts, the earlier epoch ends a step sooner, back through that whole epoch. Every mesh made, kept or not, stays in `<bundle>-plan/` (or `--work DIR`) with its moved STL and `plan.json`.
- **Sliding walls no longer slide out over the edge of a wall at rest.** A sliding wall that a body does not reach (it touches neither the body nor a sliding wall that does) now stays for that body: a valve does not slide the liner, a piston not the valve stem. Before, the valve's weights slid liner nodes next to the head out past it, every limit held, and the next hand-over did not close. A moved mesh where a face of a sliding wall folds over now breaks the limits (from mesh files too); the certificate is unchanged. Lesson in [docs/pitfalls.md](docs/pitfalls.md).
- **Motion bundle format 0.3: hand-overs of tangled moved cells close.** A moved mesh tangles a few cells near steep wall faces from the first steps on; such a cell counts a sliver of space negatively and a neighbour counts it twice. The overlap operator dropped the resulting negative pairs as rounding, and a flat valve hand-over on a Mac failed by 8.3e-7. Negative pairs above rounding are now kept, so it closes to 1.1e-14, and transfer files are version 0.3, where a pair volume can be negative. KoflCraft still reads 0.2 bundles and transfer files; a reader of 0.2 refuses 0.3 by its version ([docs/motion-bundle.md](docs/motion-bundle.md), section 6; lesson in [docs/pitfalls.md](docs/pitfalls.md)).
- **Exact orientation determinants without heap allocations.** On a 16-thread Mac the overlap of a hand-over ran into an abort of the macOS allocator (SIGABRT, no message), from the hundreds of small allocations of every exact 3 × 3 determinant. They are now computed on the stack with the same steps, bit for bit the same, about four times faster. The planner check names a signal that stops `kofl` and keeps the macOS crash report beside its log ([docs/pitfalls.md](docs/pitfalls.md)).
- `plan.json` is written also when a build stops, with what the plan found and the configuration of the epochs found so far.
- `kofl motion build CONFIG BUNDLE --work DIR`; `mesh.estimate` names the work directory among the files and says that its count is one mesh of the STL. The input schema of `motion.build` now lists the `mesh` and `stl` cases.
- New fixture `test-fixtures/engine-chamber/flat.stl` (the flat valve), gallery entry and recipe 144, and one command that checks the stage on a machine, `python3 tools/checks/motion_planner.py`.
- Not in this stage: valve closure (KE3). `kofl mesh` fails on the seat chamber at many valve lifts, and on the flat chamber with `size.max` 0.005 from 58 degrees of the piston cycle on; the planner cannot step around a range that wide and says where it stopped.
- **Crankshaft and piston pin offset for the piston.** A `crank_slider` in a configuration of `motion.build` takes `crank_offset` (the crankshaft's distance from the cylinder axis) next to `pin_offset`, and its `tdc` is now true top dead centre, where the piston is highest. For the motion along the axis the two act as one offset, pin less crank; `motion.json` holds that offset and the angle where the crank is parallel to the axis, so the format and its readers are unchanged. With 13 mm of offset (stroke 90 mm, rod 150 mm) top dead centre is 3.8° after the parallel crank, bottom dead centre 183.3° after top dead centre, and the travel 90.37 mm. The generated cylinder has its clearance at true top dead centre and the compression ratio of the true travel. A configuration with a pin offset and `tdc` written before this now moves the piston from true top dead centre, a shift of asin(e / (rod + r)); without an offset nothing changes (requirement MOT-24, [docs/motion-bundle.md](docs/motion-bundle.md), section 5).

## 0.5.0 (2026-12-05) – motion bundles for engine meshes, signed Mac programs

**In one paragraph.** KoflCraft 0.5.0 prepares the meshes of a flow with a
moving piston or valve. `kofl motion build` writes a directory with one
mesh per epoch of a cycle for a body on a prescribed periodic path (a
crank-slider, a lift table), keeps the cell layers near a wanted thickness
and renews the mesh when a layer gets too thin or too thick, and certifies
every mesh; `kofl motion check` replays such a bundle from its files alone.
`kofl motion transfer` computes the exact overlap volumes between two
general polyhedral meshes of the same domain, so a field can be handed over
without loss, and `motion.build` can use it for every event. Besides, the
cell layers at the rim of a cut no longer squeeze when a nearby wall offset
retracts layers. The Mac programs and the `.dmg` files are signed with an
Apple Developer ID and notarized by Apple, so macOS starts them with a
normal double click. No change to the mesh files of `kofl mesh`.

### Highlights

- **Motion bundles (`motion.build`, `motion.check`)**: the meshes of one
  cycle, a weight per node, a certificate per mesh.
- **Exact hand-over between two polyhedral meshes (`motion.transfer`)**,
  refused with `MOT004` when the meshes do not bound the same domain.
- **Signed and notarized Mac programs.**

### Known limits

- The motion tools are graded `partial`: their tests pass on two generated
  geometries (`cylinder_piston`, `valve_in_pipe`) and no flow has run on a
  bundle yet; valve closure (a lift of zero) and real engine geometry
  follow.
- Releases up to 0.4.0 stay unsigned (System Settings ▸ Privacy & Security
  ▸ Open Anyway); Windows SmartScreen still asks once.

### All changes

- Install docs: the Linux start command for Kraxn now matches the version-free download file, the Linux ARM wording is no longer "from the next release", and `docs/install.md` points to the Kraxn quick install.
- `--mesher auto`: the polyhedral region behind a cut no longer squeezes the layers at the cut's rim when the wall offset or a dual retry must retract layers nearby; the rim's free wall neighbours give way instead (the sweep placed the cut's layer rows already). A squeezed rim node sat off its sweep node and the join left a hexahedron open, so auto fell back to polyhedra everywhere (the heat exchanger's shell side from a 2 mm STL with 4 layers now joins: 1,840 hexahedra, 0 inverted faces, 43.8° at the cuts). The rims of STL openings and of patches without layers still yield as before.
- **Motion bundles (KE0): the meshes of one cycle for a body on a prescribed periodic path.** The new tool `motion.build` (`kofl motion build CONFIG.json NEW_OUTPUT_DIR`) writes a directory that FoehnCraft reads for a flow with a moving piston or valve: one mesh file per epoch with a weight per node (`x = x0 + sum of w_b (s_b(theta) - s_b(rest)) a_b`), the index `motion.json` with the motion laws (crank-slider, harmonic, periodic table with linear, periodic cubic or monotone cubic interpolation), and `mesh-evidence.json`. The format is `koflcraft.motion-bundle` 0.2, on a page of its own ([docs/motion-bundle.md](docs/motion-bundle.md), requirements MOT-01 to MOT-13).
- **Mesh changes with exact hand-over.** With `layers` in the configuration the cell layers between head and piston, or seat and valve head, stay near a wanted thickness: an event renews the mesh when a layer gets too thin or too thick, and a transfer file holds the exact overlap volumes and centroids between the cells of the two meshes. Cells that did not change are marked as the same cell and store nothing. Every transfer is measured four ways (rows, columns, first moments, identity cells); on the gallery cases all four close to 1e-14 or better.
- **A certificate for every mesh.** `motion.build` moves each mesh through its range without flow and writes the smallest volume ratio, the largest non-orthogonality and aspect ratio, the smallest clearance between body and walls and the largest boundary deviation at every checked angle; a build that breaks a limit fails with `MOT001` and writes nothing.
- **`motion.check` replays a bundle from its files alone** (`kofl motion check BUNDLE_DIR`): digests, laws against their check values, weights against the patch lists, every certificate number, the expected volumes and the closure of every transfer. A bundle that cannot be read fails with `MOT002`, one that fails a check with `MOT003` and the full report.
- **Two generated test geometries** from the block mesher, as rings about the x axis: `cylinder_piston` (a closed cylinder with a piston on a crank-slider) and `valve_in_pipe` (a pipe with a port, a stem and a flat valve head on a lift table). `mesh.estimate` gives the exact cell count of a bundle before it is built. Gallery page [Motion bundles](docs/gallery/motion.md) with two pictures, recipes in [docs/recipes/motion.md](docs/recipes/motion.md), configurations in `examples/gallery/motion/`.
- The blocked VTKHDF writer can add point arrays (`write_blocked_vtkhdf_with`); files without them are written as before.
- Not in this stage: valve closure (a lift of zero, seals, regions), transfer of boundary faces, general polyhedral overlaps (stage KE1), real engine geometry. The feature is graded `partial`: its tests pass on the two generated geometries, and no flow has run on a bundle yet.
- The crank-slider law is exactly 0 at top dead centre and a flat part of a `monotone_cubic` table is flat to the last bit (a lift of exactly 0 stays 0); the format page gives both evaluation orders (section 5, Rounding).
- Docs: for the first start on macOS the README now gives System Settings ▸ Privacy & Security ▸ Security ▸ **Open Anyway** (the way Apple describes it) as the first option and the `xattr` command in the Terminal as the second.
- **Hand-over between two general polyhedral meshes (KE1).** The new tool `motion.transfer` (`kofl motion transfer OLD_MESH.vtkhdf NEW_MESH.vtkhdf NEW_OUTPUT_DIR [--back]`) writes, for two meshes of the same domain, the overlap volume and centroid of every pair of an old and a new cell into the transfer file of the motion bundle (`koflcraft.motion-transfer` 0.2, unchanged), with a report of how it closes; `--back` adds the way back, made of the same overlaps bit for bit. `kofl --check motion transfer …` gives the exact number of rows before anything is computed (requirements MOT-14 to MOT-17).
- **Exact where two meshes touch.** Cells are taken as the signed tetrahedra the solver computes their volume with, so cells that are not convex and warped faces are handed over exactly for that geometry. Every side decision of the clipping is an exact predicate on points of the input, so faces of the two meshes that lie in one plane (shared walls, layers at the same height) need no tolerance. On two polyhedral meshes of the elbow with wall layers (5,307 and 8,903 cells) the operator closes to 3.7e-15 (rows), 2.9e-15 (columns) and 2.8e-13 (moments); the same clipping with floating-point decisions leaves cells open and closes to 1.6e-3 at best (benchmark and literature in [research/motion-polyhedral-overlap.md](research/motion-polyhedral-overlap.md)).
- **Refused, not repaired.** Two meshes that do not bound the same domain to the limit `closure` (1e-10) fail with the new diagnostic `MOT004` and nothing is written: for example two triangulations of a curved wall, or a swept mesh that cuts a sharp corner edge of the wall against a mesh that keeps it.
- **Polyhedral events in a motion bundle.** `motion.build` takes `"transfer": "polyhedral"` (the overlaps of every event by the general operator; `events[].kind` is then `polyhedral`) and `"alternate": {"radial_cells": …, "core_fraction": …}`, which gives every second mesh of the cycle another cross-section between the same walls, so the two meshes of an event share no cell. `motion.check` knows both kinds. A bundle built without these keys is the same byte for byte.
- Two gallery entries with pictures (136 and 136b on [Meshes that move](docs/gallery/motion.md): an event of the cylinder between two different meshes, and the elbow hand-over, each with a field carried across by the transfer file alone), two recipes (136 and 136b in [docs/recipes/motion.md](docs/recipes/motion.md)), the configuration `examples/gallery/motion/cylinder-alternate/`, the benchmark `cargo run --release -p mesh-engine --example overlap_benchmark`, and one command that checks the whole feature on a machine with one PASS or FAIL line per step, `python3 tools/checks/motion_overlap.py`.
- Not in this stage: boundary faces (`/faces` stays reserved; it needs a new format version), valve closure, speed (about 1,400 to 5,000 new cells per second on four threads). The feature is graded `partial`: no solver has applied a polyhedral transfer yet.
- Release files: the Mac programs are now signed with an Apple Developer ID and notarized by Apple, so they start without **Open Anyway** and without the `xattr` command. The Executables workflow signs them with the hardened runtime and sends them to Apple's notary service; without the repository secrets (a fork) they stay ad hoc signed.

## 0.4.0 (2026-12-01) – one meshing command, `kofl mesh`

**In one paragraph.** KoflCraft 0.4.0 replaces the separate build commands by one meshing command. `kofl mesh GEOMETRY OUT` (tool `mesh.build`) builds the solver mesh from a single settings file in which every key is optional: from an STL or from MurmelCraft's surface file with its picked patches and roles (several inlets, outlets and symmetry planes, layers that run flush into every opening), from a block topology, with polyhedra, with hexahedra swept into the pipes (`--mesher auto`, joined conformally to the polyhedra), and with a plan you can look at and change before it runs. A coarse wall that misses the STL is remeshed tighter instead of failing. The old commands and the code behind them (duct, STL, sweep and channel builds, the Gmsh scaffold reader) are gone. The shared Linux install goes to `/opt/foehncraft/KoflCraft` and sets who may read it.

### Highlights

- **`kofl mesh` for every geometry**: STL, MurmelCraft's surface file or a block topology, one settings file, one output (`foehncraft.vtkhdf`, `report.json`, `mesh-evidence.json`, `settings.json`).
- **Hexahedra where a pipe fits** (`--mesher auto`) with a plan (`--plan`) to see and change.
- **Several inlets and outlets, symmetry planes and opening layers.**
- **Five recorded example chats** on the new command, the fifth the heat exchanger's shell side.

### Upgrading from 0.3

- The commands `generate-duct`, `generate-stl`, `generate-sweep`, `generate-channel`, `regions.fill`, `block.grid` and `mesh.setup_duct` (and the MCP tools of the same names) are removed; use `kofl mesh` and `mesh.build`. Partition files no longer take `regions`, `volume_scaffold.file` or `volume_scaffold.sha256`, and a policy file that sets a removed MCP limit is refused with the key named.
- `grading.*` and `shell.*` are version 2 and edit a `settings.json`.
- Meshes of the same geometry and settings are unchanged.
- The shared install script now defaults to `/opt/foehncraft/KoflCraft`; installs below `/opt/KoflCraft` keep working with `--prefix /opt/KoflCraft`.

### All changes

### The meshing command

- **One meshing command, `kofl mesh`** (tool `mesh.build`, AG-22): `kofl mesh GEOMETRY.stl OUT` builds the mesh from one settings file (`koflcraft.mesh-settings`, [docs/mesh.md](docs/mesh.md)) in which every key is optional: `size` (`level` coarse, medium or fine, `min`, `max`, `sources`), `layers` (`count`, `first_height`, `growth`, `none_on`, `yield_on`), `mesher` (`default` polyhedral, `core`), `shells`, `output` and `advanced`; `--level`, `--min-size`, `--max-size` override it. The patch map is found beside the STL by its digest, or taken from the STL solid names. First step of five: the polyhedral mesher on a closed STL; at `--level fine` it builds exactly the mesh of `mesh.setup_duct` plus `generate-duct … polyhedral`.
- **The output is the solver mesh**: `kofl mesh` writes `foehncraft.vtkhdf`, `report.json`, `mesh-evidence.json` and `settings.json`, the settings with every choice written out, so editing it and running again with `--settings` changes one thing and keeps the rest. The ParaView files and the Gmsh `mesh.msh` come with `--paraview` and `--gmsh`.
- **A closed domain without openings** is sized from the domain itself (3 V / A, the radius of a sphere, half the side of a cube) in `kofl mesh` and `mesh.setup_duct`; before, setup refused a map without an inlet or outlet.
- **Hexahedra where a pipe fits, in the same command**: `kofl mesh --mesher auto` (`"mesher": {"default": "auto"}`) sweeps the pipes of a domain with hexahedra, meshes the rest with polyhedra and joins both into one conformal mesh, from the same settings file: one layer stack from `layers`, 16, 24 or 32 cells around a section by level (`mesher.sweep.cells_around`), the polyhedra sized from `size` and `advanced`. When no sweep fits or the join fails, the whole domain is meshed polyhedral and the result says why, so the solver never gets a part of a mesh.
- **Viewer files of swept meshes**: `--paraview` and `--gmsh` also write the ParaView files and `mesh.msh` of swept and joined meshes; hexahedra stay hexahedra in `mesh.msh`.
- **See and change where hexahedra go**: every `kofl mesh --mesher auto` run writes its plan beside the mesh, and `kofl mesh GEOMETRY OUT --plan` writes only the plan: `plan.svg`, a light picture of the domain from four sides with each region numbered (blue: hexahedra, orange: polyhedra), `plan.json`, and `settings.json` with `mesher.regions`. Set a pipe region to `polyhedral` there and run again with `--settings` to change the mesh; `--paraview` adds `plan.vtu` for MurmelCraft or ParaView.
- **Block topologies in `kofl mesh`**: `kofl mesh TOPOLOGY.json OUT` meshes a block topology (`block.template` writes one) with the block mesher, the same command as for an STL. The default grid is elliptic with orthogonal walls and wall nodes sliding along curved walls; `mesher.block` in the settings picks another algorithm (`{"kind": "tfi"}`). Where the default elliptic grid cannot be built (T-junctions, no convergence), the grid is TFI and the result says why. The bundle holds the solver mesh and the JSON files, `--paraview` and `--gmsh` add `volume.vtu` and `mesh.msh`, and `settings.json` rebuilds the same mesh. Cell counts, spacings and patches stay in the topology (`block.set_count`, `block.set_distribution`, `block.set_patch`), so `--level`, the size flags, a patch map and `--plan` are refused for a topology.
- **A coarse wall that misses the STL is remeshed tighter**: when the remeshed wall misses the STL's volume or a patch area by more than the geometry error limit (0.2 %), `kofl mesh` remeshes it with the chord tolerance divided by √2, at most twice, before building the volume, instead of failing. `size_basis.wall_tolerance` says why, and the written `settings.json` keeps the tolerance used. The round pipe of the gallery now meshes at the default level `coarse` (it missed by 0.234 %); every case of the regression ladder is unchanged. The geometry check's error names `--level` and `advanced.tolerance`.
- **MurmelCraft's surface file as input.** `kofl mesh PART.vtkhdf OUT` and every `patch.*` tool take MurmelCraft's surface file (`.vtkhdf`, the STL with the patches and roles picked in MurmelCraft) in place of an STL and a patch map. KoflCraft reads it with its own HDF5 reader, written from the HDF5 specification, and checks it against a file MurmelCraft wrote (`test-fixtures/tjunction`). The geometry keeps the STL's SHA-256 as its name, so a patch map stays valid when the patches are edited in MurmelCraft. A damaged, truncated or foreign file is refused with a message that says how to save it again.
- **Several inlets and outlets, and symmetry planes.** A mesh takes any number of inlets and outlets and patches of role `symmetry`; each keeps its name and role in the report, the Gmsh groups and the FoehnCraft hand-off. With a symmetry plane or more than one inlet or outlet, the wall layers run flush into every opening and symmetry plane (settings.json lists the openings under `layers.none_on`); where two such planes meet, the vertices on their common line slide along it, so every plane keeps its area. A half opening on a symmetry plane is sized as the whole one.
- **Opening layers.** Those openings get layers along the flow (`layers.openings`: `count` default 3, 0 off, `first_height` default the opening's cell size, `growth` default 1): one harmonic potential per opening, the domain cut at the slab level, the wall layers sliding on the cut, and the slab extruded back along the potential's field lines. The report lists each slab under `opening_slabs`. T-junction half model: 41,606 cells in about 47 s, slab thickness uniform to 0.3 %.
- **Remesh: corners on stubs of feature lines are released.** A corner closer to the next corner along its feature line than a quarter of the target, whose removal moves the line by less than the tolerance, is released (`released_corners` in the report). The T-junction's 2.4e-4 stub on the junction curve kept a sliver edge on which the first layer shrank to a tenth; now it holds its height. The shell baffle's smallest angle goes from 15 to 33 degrees.

### Retired commands and clean-up

- **One meshing command**: the old build commands are gone. `generate-duct`, `generate-stl`, `generate-sweep`, `generate-channel`, `regions.fill`, `block.grid` and `mesh.setup_duct` (with the MCP tools `mesh.generate_duct`, `mesh.generate_stl`, `mesh.generate_sweep`, `mesh.generate_channel`, `mesh.setup_duct`, `domain.inspect_stl`, `regions.fill` and `block.grid`) are replaced by `kofl mesh` and `mesh.build`; the M1 box (`kofl generate`) stays as the acceptance reference. The bulk and layered duct meshes and the Gmsh scaffold went with `generate-duct`.
- **Grading and shell tools edit settings**: `grading.add`, `grading.remove`, `grading.list`, `shell.add`, `shell.remove` and `shell.list` (version 2) read a `settings.json` (`add` also none) and write a new one for `kofl mesh --settings`, instead of a partition. `shell.list` takes the STL as `geometry` to show the default shell sizes.
- **A block topology without walls** gets the elliptic grid without the wall terms instead of a refusal, and the result says why.
- A recorded `kofl mesh` call replays identically: every `…_seconds` timing is left out of the replay digest.
- **Duct engine clean-up**: the engine code of the bulk and layered duct meshes, the convex-region builds behind them and the Gmsh scaffold reader is removed, as its commands were. A partition always has a `volume_scaffold` with a `build`; `regions`, `volume_scaffold.file` and `volume_scaffold.sha256` are no longer accepted, and the report has no `mode` and `regions` keys. Meshes are unchanged: every case of the regression ladder builds the same cells. The elbow fixture keeps only its STL and patch map.
- The MCP limits of the removed channel, sweep and region builds (`max_channel_layers`, `max_channel_axial_cells`, `max_sweep_cells`, `max_duct_regions`) are gone; a policy file that sets one is refused with the key named.
- The pipe and furnace example chats were recorded again for the new report (same calls, answers and meshes; the furnace build took 142 s instead of 148 s); the pipe journal replays with 9 of 9 calls the same.
- **Sweep and channel prototypes removed**: the code of the analytic block and pipe sweeps and of the straight channel (their commands `generate-sweep` and `generate-channel` went earlier), their fixtures (`test-fixtures/analytic`, `straight-channel.json`) and the channel's Gmsh regression are gone. A pipe or channel is meshed by `kofl mesh`: polyhedral, swept with `--mesher auto`, or as a block topology. The box's ParaView file is unchanged.
- **Convex STL mesher removed**: the code of the convex STL mesher (its commands `generate-stl` and `inspect-stl` went earlier) is gone with its seeded centroidal Voronoi placement and its size sources derived from the STL (`curvature`, `gap`, `feature_edges`), their fixtures (`stl-sites.json`, `stl-size-field.json`) and the MCP limit `max_surface_facets`. `size.sources` takes datum objects and coordinate regions as before; a settings file that names one of the removed kinds is refused, naming `datum` and `region`. `kofl mesh` reads every STL with the same import and meshes it polyhedral or swept, and the box meshes, their artifacts and digests are unchanged.

### Galleries and example chats

- **Galleries on `kofl mesh`**: every gallery entry but the M1 box (block, polyhedral, applications, README tour) is built by `kofl mesh` with a settings file; the block grids take their algorithm from `mesher.block`, the furnace variants and the seven-tube furnace their layers and core from the settings. The polyhedral page has two new entries for the removed routes: M2, a box STL with a probe point and a diagonal band of local sizes, and M3, the elbow polyhedral and with `--mesher auto`. The pictures and numbers are from a new run.
- **Example chats on `kofl mesh`**: the four recorded chats (pipe with a baffle, NACA 2412 C-grid, Manifold with hexahedra in the pipes, seven-tube furnace over the MCP limits) are recorded again with `mesh.build`, with new journals, pictures and numbers; the pipe chat's journal replays with every call the same.
- **Example chat 5: the heat exchanger's shell side.** `docs/chats.md` has a fifth recorded chat: hexahedra where possible, four layers and a slice picture on the air side of the shell-and-tube heat exchanger (`test-fixtures/heat-exchanger/shell_side.stl`, 259,086 facets). The plan finds one sweep in each nozzle; the mesh has 227,796 cells (2,112 hexahedra, 225,684 polyhedra), joined at the cuts with 48.9 degrees at most. With a coarser 2 mm STL and four layers the join fails and auto falls back to polyhedra everywhere; the chat notes that open gap.

### Install

- Shared install on Linux (`tools/install-shared.sh`): the default folder is the suite folder `/opt/foehncraft/<Title>` (earlier installs below `/opt/<Title>` stay usable with `--prefix`), and the script sets who may read the install itself, whatever the umask of the one who runs it: every user (folders 755, files 644, the default), one group (`--group`, 750/640) or your own octal modes (`--dir-mode`, `--file-mode`). Modes any user could write are refused.

## 0.3.2 (2026-11-28) – Kraxn on the release, quick install

**In one paragraph.** KoflCraft 0.3.2 is a patch on 0.3.1 of the same day.
Its release carries Kraxn, the installer of KoflCraft, MurmelCraft and
FoehnCraft, which needs nothing else on the computer, and the README's
Install section starts with "Quick install with Kraxn". Releases now also
carry KoflCraft for 64-bit ARM Linux. It also brings the mesher changes
merged since 0.3.1: wall layers that retract where their top layer folds,
port caps meshed in their own plane (the bare elbow STL now meshes in
about 3 s), a bounded scaffold build, and a regression ladder in CI. No
file format or tool input changes.

### Highlights

- **Quick install with Kraxn**: download one file for your system, start
  it, choose the programs; Kraxn also sets up the examples, the AI
  assistants and, if you want, the build environment.
- **Linux ARM** downloads (`koflcraft-0.3.2-linux-aarch64.tar.gz`).
- **Ports meshed in their own plane**: the bare elbow STL meshes in about
  3 s instead of running out of memory.

### All changes

### Install and documents

- **Quick install with Kraxn in the README.** The Install section starts
  with downloading and starting Kraxn (with the macOS and Windows
  first-start steps for unsigned programs) and choosing what to install.
- **Linux ARM and Kraxn in the downloads.** Releases now carry
  `koflcraft-<v>-linux-aarch64.tar.gz` for 64-bit ARM Linux, and Kraxn, the
  installer of KoflCraft, MurmelCraft and FoehnCraft, taken from
  MurmelCraft's latest release ([docs/release.md](docs/release.md)).
- **Shared Linux install: ARM archives and a safer PATH switch.** `tools/install-shared.sh` now downloads the archive that matches the machine: `linux-x86_64`, or `linux-aarch64` on 64-bit ARM. The `env.sh` it writes takes the other versions off PATH with a loop over PATH's parts, as Kraxn's does. Before, it used a glob, which zsh stopped at when there was nothing to match, and it read a PATH folder with `*`, `?` or `[` in its name as a pattern.

### Mesher

- **Wall layers retract locally where their top layer folds** (polyhedral
  mesher, `regions.fill`). A layer cell that still fails the solver rules
  when nothing is left to split (the top of the stack in a concave
  corner, as where a tube passes through a tube plate) no longer fails
  the mesh: the layers under it are squeezed at its wall vertices and the
  mesh is built again, up to three times, keeping the full layer height
  everywhere else. The shell side of the heat exchanger now meshes with
  its five layers (before: folded layer cells at the tube plates).
- **A sweep whose cuts leave less than half a cell is skipped** (`regions.fill`):
  its region goes to the polyhedra behind the cuts instead of giving
  cells of no volume, and a sweep whose cells fold is listed under
  `not_swept`. A cell the handoff check refuses is named with the cell
  ranges of the sweeps.
- **Regression ladder.** `cargo xtask ladder` runs the flagship meshes
  (bare elbow STL, Manifold, 7-tube furnace, heat exchanger shell side,
  three-element airfoil, wedge split) from `tests/ladder/ladder.toml`, each
  with a time and a peak-memory budget and an expected cell band. Every pull
  request runs it in its own CI job; the table of results is on the job's
  summary page.
- **Ports meshed in their own plane.** Planar port caps get a constrained
  Delaunay mesh at the rim size before the wall remesh, with the wall split
  along the rim to match. The bare elbow STL, whose square ports are two
  triangles each, now meshes automatically in about 3 s (14,771 valid cells)
  instead of running out of memory after 12 minutes. Caps whose rims already fit
  (tube ends) stay as they were.
- **Bounded scaffold build.** The volume scaffold no longer grows without
  limit when the wall cannot be recovered: the boundary recovery stops at a
  point budget (four times the surface points, at least 50,000) or when the
  edges it splits fall below 1e-7 of the model size, and a remeshed wall
  with such edges stops before the scaffold. The message names the place and
  what to check, instead of the run being killed for memory.

## 0.3.1 (2026-11-28) – tubes between headers, non-conformal tet split

**In one paragraph.** KoflCraft 0.3.1 carries the changes that were merged
after 0.3.0 was tagged. Parallel tubes and reducers are now swept, so the
heat exchanger's tube side joins its seven tubes to both bonnets, and tubes
into box headers join on coarse STLs too, and square cuts are zipped
corner to corner. The block mesher gets a face
overlay kernel and uses it for a non-conformal tet split that falls back
automatically when a prism column is not possible. The README says how to
connect an AI assistant to `kofl mcp`. 0.3.0 was published at 09:11 Vienna
from the commit before these changes; its notes are unchanged below.

### Highlights

- **Tubes between headers** (`regions.propose`, `regions.fill`): parallel
  tubes and reducers are sweeps, every closed shell behind the cuts is
  meshed on its own, and the cut strip never folds inward.
- **Non-conformal tet split** (`block.split_tet`, BS-16): a face overlay
  with exact predicates writes one conformal mesh with polyhedra at the
  interface, read by FoehnCraft as it is.

### Known limits

- The solids of the heat exchanger and the fluid-solid coupling still need
  the multi-domain mesher (MD-06 to MD-18), and there is no STEP reader yet.
- Otherwise as in 0.3.0.

### All changes

#### Region proposal and sweep fill

- **Parallel tubes and reducers are swept** (`regions.propose`,
  `regions.fill`). A run whose level sets meet the wall in one closed loop
  is a sweep, also between two headers; a second loop (a body inside, as
  in the furnace) makes it an obstacle. Boxes are found by section area
  instead of volume, so the wide pipe of a reducer is no longer a box. The
  fill sweeps tubes cut at both ends and meshes every closed shell behind
  the cuts on its own: the heat exchanger's tube side now joins its seven
  tubes to both bonnets. A sweep's cuts stay
  in one unbroken run of one-loop level sets, so a tube never ends in a
  cut across a box.
- **Tubes into box headers join on coarse STLs** (`regions.fill`). The
  strip that stitches a cut's rim to the STL never folds a triangle
  inward any more, so five round tubes between two box headers mesh end
  to end (before: "no common inward wall direction").
- **Square cuts join at their corners** (`regions.fill`). The strip that
  stitches a square cut's rim to the STL is zipped side by side, corner
  to corner, so no triangle cuts a duct edge off. The square tee with a
  round branch and square tubes between two headers now join (before:
  a layer front collision at a cut corner).

#### Block mesher

- **Face overlay for non-conformal block joins** (BS-16, step 3a). A new
  kernel overlays the two grids that the two sides of a block face put on
  it, in the face's own parameters, with exact predicates and a 2 % snap
  against sliver faces. Each overlap polygon becomes one face between its
  two cells, so the flux through the interface is conserved to round-off.
  The block mesher uses it in the next step.
- **Non-conformal tet split** (`block.split_tet`, BS-16, step 3b). When a
  block on one of the tet's triangles cannot be split into a prism column,
  the split now leaves it whole and makes the shared face a non-conformal
  interface (`join` `auto`, the default; `conformal_only` refuses as
  before). KoflCraft overlays the two grids on that face and writes one
  conformal mesh whose cells at the interface are polyhedra; FoehnCraft
  reads it as it is. The tet takes the coarsest count that keeps its cells
  at a scaled Jacobian of 0.4 or more. `block.optimize_layout` uses the
  same fallback.

#### Documents

- **Connect an AI assistant in the README.** How to connect Claude Code,
  Claude Desktop, ChatGPT (through Codex), Gemini CLI and other MCP hosts
  to `kofl mcp` with its read and write roots, what happens with large
  builds, and two example prompts from the recorded chats.

## 0.3.0 (2026-11-28) – block-dominant meshing: regions, sweep fill and 3D block splits

**In one paragraph.** KoflCraft 0.3.0 takes the first steps towards
block-dominant meshing of real ducts. From a closed STL and its patch map,
`regions.propose` finds the duct's skeleton and marks each region as sweep,
junction, obstacle, box or remainder, and `regions.fill` meshes the sweep
regions with swept O-grids of hexahedra and joins them conformally to a
polyhedral mesh of the rest (MD-25): the elbow is hexahedra from port to
port, the Manifold one valid mesh of hexahedra in the pipes and polyhedra in
the box, and FoehnCraft reads both back in the acceptance run. The block
mesher gains T-junctions with an integer count solve, triangle and tet
splits that work in 3D, and a 3D trigger that keeps a split only when the
measured grid gets better. Rectangular ducts get an H-grid, so the
square T and fork join too. Releases now carry ready-to-run programs for
macOS, Linux (glibc 2.28 or newer) and Windows, with a script for a shared
install under `/opt`, and four recorded chats show an assistant meshing
through `kofl mcp`.

### Highlights

- **Region proposal** (`regions.propose`). Wall distance by the heat method,
  the inlet-to-outlet potential, the skeleton with its end and branch
  points, regions marked sweep, junction, obstacle, box or remainder, and a
  second pass along each box's own long axis.
- **Sweep fill and join** (`regions.fill`). Swept O-grids along the flow
  potential with blended stations at mitre corners (elbow worst
  non-orthogonality 66.1° to 59.1°), the box behind the cuts meshed as
  polyhedra and joined node for node (Manifold: 132,520 cells, no inverted
  face, volume within 0.2 % of the STL), and more than two openings behind
  the cuts (a box with three round pipes: 105,638 cells, valid in
  FoehnCraft).
- **Block mesher in 3D.** T-junctions (BS-21) with an exact integer count
  solve, `block.split_triangle` on any topology, `block.split_tet` into four
  hexahedra, and a 3D trigger in `block.optimize_layout` that measures each
  candidate split.
- **Release downloads.** `kofl` and `mesh-mcp` for macOS (universal),
  Linux x86-64 and Windows x86-64 with `SHA256SUMS.txt`, attached to the
  release.

### Known limits

- `regions.propose` only proposes; `regions.fill` meshes the sweep regions
  and the box behind them, while junction and obstacle regions are left to
  the polyhedral mesher.
- The tube side and the solids of the heat exchanger still need the
  multi-domain mesher (MD-06 to MD-18), and there is no STEP reader yet.
- The Mac programs are signed ad hoc only, so macOS asks once before the
  first start.

### All changes

#### Region proposal and sweep fill

- **Region proposal for block-dominant meshing** (`regions.propose`). From a
  closed STL and its patch map, KoflCraft builds a tet scaffold, solves the
  wall distance (heat method) and the inlet-to-outlet potential, finds the
  skeleton with its end and branch points, and marks each region as sweep,
  junction, obstacle, box or remainder (left to the polyhedral mesher). A
  second pass tries each box and remainder region again along its own long
  axis. Writes a report, the fields (VTU) and a picture (SVG); nothing is
  meshed yet.
- **Sweep regions meshed with hexahedra** (`regions.fill`). The sweep
  regions of the region proposal are filled with swept O-grids: the
  stations are level sets of the inlet-to-outlet potential (the meridian
  planes in a bend, the mitre plane at a mitre corner), each section is the
  pipe template's O-grid with the first rows at the layer heights, and a
  sweep ends at its port or at a calm, exactly planar cut in front of the
  next region. The elbow is swept from port to port (17,472 hexahedra,
  volume within 0.003 %); in the Manifold both pipes are swept and the box
  is left for the polyhedral mesher. Writes the validated FoehnCraft VTU,
  a report and the mesh evidence.
- **Box joined to the swept pipes** (`regions.fill`, MD-25). The region
  behind the cuts of the sweeps is now meshed as polyhedra (median dual
  with the sweeps' wall layers) and joined conformally to the hexahedra:
  each cut gives the polyhedral mesher a planar cap, the pipe's last
  section takes the positions the mesher gives that cap, and every hex
  face at a cut is split into the polyhedral faces it holds. The Manifold
  is one valid mesh of 132,520 cells (69,632 hexahedra in the pipes,
  62,888 polyhedra in the box), with no inverted face and its volume
  within 0.2 % of the STL. `join: false` meshes only the sweeps, as
  before.
- **Polyhedral wall layers at box corners.** Where the wall offset kept a
  scaffold tetrahedron turned over at a corner of three walls, the layers
  of the third wall now yield too, so thick layer stacks no longer stop
  the mesh there.
- **Sweep fill in the acceptance run** (`regions.fill`, FC-06). The full
  CI run now meshes the elbow (hexahedra port to port) and the joined
  Manifold (swept pipes and the polyhedral box) and has FoehnCraft read
  both back: same cells, faces, patches and volume, no inverted face, no
  cut left as a patch. Each case's non-orthogonality on both measures is
  saved in `fill/quality.json`.
- **`regions.fill` names what it wrote.** The joined Manifold was told
  that its box was not meshed, and the elbow that it held polyhedra; the
  next step now says which of the three meshes the file is.
- **Gmsh file of the polyhedral Manifold readable again.** Four core
  cells had a corner as their kernel point, so their tetrahedral fan in
  `mesh.msh` held tetrahedra of zero volume and FoehnCraft refused the
  file. Those cells now get a kernel point strictly inside.
- **Blended stations at mitre corners** (`regions.fill`). Next to a mitre
  plane the sweep's stations are now planes that turn step by step from
  the leg's section to the mitre plane, the classical structured mitre,
  instead of level sets that crowd at the inner corner. On the elbow the
  worst non-orthogonality drops from 66.1° to 59.1° (FoehnCraft's measure
  from 81.9° to 59.1°) and the smallest scaled Jacobian rises from 0.26
  to 0.37. The report counts the blended stations.
- **More than two openings behind the cuts** (`regions.fill` with join).
  The polyhedral mesher now gives each connected cap of a port id its own
  layer similarity, so several cuts can share one id, and the join tells
  them apart by their planes. A box with three round pipes joins into one
  closed, valid mesh of 105,638 cells, and FoehnCraft reads it as valid.
  A cut that lies next to a ring of STL nodes no longer leaves a strip of
  needles that the scaffold could not recover. Square sections (the T)
  still fail at the cut.

- **H-grid for rectangular ducts** (`regions.fill`). A section with four
  sharp corners is now meshed as the wall layers around a tensor core
  that is clustered to all four walls, in place of the O-grid whose
  columns fan towards a smaller core. On the elbow the worst
  non-orthogonality drops from 59.1° to 49.5° (at the mitre) and from 45°
  to 26.6° in the straight legs, and the smallest scaled Jacobian rises
  from 0.37 to 0.49, for about twice the cells. Round pipes keep the
  O-grid. The cut caps of a square duct are now Delaunay, and the polyhedral
  mesher's wall layers next to a cap take the cap's sideways shift, fading
  out, so the square T and fork join to the box mesh at the default five
  layers. Round ports and pipes do not change.

#### Block mesher

- **Triangle split in 3D.** `block.split_triangle` now works on any block
  topology, not only extruded ones. The flat corner is a block edge (new
  input `along`, or the flattest edge at `vertex`): every block stacked
  along that edge becomes three blocks around a centre line, and the new
  cell count runs as a sheet through the neighbouring blocks to the
  boundary, so all faces stay point-matched. Blocks in any local frame and
  any direction in space are handled.
- **T-junctions in block topologies.** A block corner may now sit inside an
  edge of a bigger block (`junctions` in the topology file, BS-21). The big
  block's face is gridded first and the smaller blocks take its nodes, so the
  hexahedra still meet node for node. `block.check` lists the junction edges
  and the faces they split.
- **Count solve.** One integer per chain of opposite edges, with the sum rule
  at every T-junction, fitted to target counts by an exact integer lattice
  search (`block::counts::fit`).
- **Triangle split that stops at the neighbours.** `block.split_triangle`
  takes `"stop": "t_junction"`: the neighbouring blocks stay whole with a
  T-junction on their edges and carry the new cells in their counts, instead
  of being cut in two all the way to the boundary. On the two-layer wedge:
  8 blocks and 126 cells against 10 blocks and 150 cells for the sheet split.
- **3D trigger of the prism split.** `block.optimize_layout` on a topology
  that is not extruded along z (or has T-junctions) now finds prism-shaped
  blocks by geometry, tries the split with the T-junction stop and with the
  sheet, measures the 3D grid (non-orthogonality, growth, scaled Jacobian)
  and keeps a split only when its blocks get at least 2° better with a worst
  scaled Jacobian of 0.4 or more, while the whole grid gets no worse and
  grows by at most 10 %. The report (`mode: 3d`) names every split kept and
  every candidate left, with the reason.
- **Tet split of a block.** `block.split_tet` splits a block shaped like a
  tetrahedron into the four hexahedra of the tetrahedron. A block on one of
  the three split triangles is split into three with it (a prism column), so
  the cells still meet node for node, and the new cells run on as one row,
  cut as a sheet or stopped with T-junctions. The 3D trigger of
  `block.optimize_layout` tries tet-shaped blocks too and keeps a split only
  when it measurably helps (on the test tet: worst scaled Jacobian 0.04 to
  0.49, worst angle 82° to 51°).
- The triangle split now puts its centre at the mean of the three points on
  the triangle's sides, which keeps its three quadrilaterals convex.

#### Requirements

- **Requirements v1.2.** MD-25 (block next to poly) now gives the
  polyhedral scaffold each interface quad split along its Delaunay
  diagonal instead of about its centre, as the sweep join builds it: the
  centre split stalls the scaffold's boundary recovery at thin wall rows.

#### Releases and documents

- **Shared install on Linux**: `tools/install-shared.sh` installs a release (or, with `--build`, a source build, optionally with a system-wide Rust under `/opt/KoflCraft/rust` and `--native`) once for all users under `/opt/KoflCraft/<version>/`, with `env.sh`/`env.csh`, a module file for Environment Modules and Lmod, and the `current` default. Several versions stay side by side: users switch with `koflcraft-use <version>` or `module load`, the administrator moves the default with `--activate`. The install guide has the new section "Shared install on Linux".
- **Linux release programs on older systems**: the Linux release build runs in the manylinux_2_28 container and checks the glibc floor, so the programs run on glibc 2.28 or newer (RHEL, Rocky and Alma 8 and 9, Debian 11 to 13, Ubuntu 20.04 and newer).
- **Example chats**: `docs/chats.md` shows four chats recorded through `kofl mcp`, each from one sentence of an engineer to a mesh: a bare pipe STL with a baffle to a FoehnCraft case, a NACA 2412 C-grid for y+ about 1, the Manifold with hexahedra in its pipes, and the seven-tube furnace over the server's limits with the engineer's approval. Each lists its calls and results, slips included; the journals are in `examples/agent/`, the recording host is `tools/agent/mcp_host.py`, and the README has a short section with the pipe chat.
- **Release downloads**: the new workflow Executables builds `kofl` and
  `mesh-mcp` for macOS (one universal build for Apple silicon and Intel),
  Linux x86-64 and Windows x86-64 and attaches them with `SHA256SUMS.txt`
  to the release; the Release workflow starts it after each release, and it
  can be run by hand for an existing one (docs/release.md). The README's
  "Download a release" says which file to take and how to start the
  unsigned Mac programs the first time.
- **README hero pictures.** Six square pictures on white, like FoehnCraft's
  hero row, each linked to its gallery or application entry: prism layers
  around a furnace tube, the NACA 2412 C-grid, the Manifold bend in
  non-orthogonality, the exploded elbow blocks, the heat exchanger shell side
  and the three-element airfoil blocks. They replace the Manifold slideshow,
  which stays on the tour page. `tools/readme-hero/make_heroes.py` renders
  them again with MurmelCraft from the gallery runs' meshes.

## 0.2.0 (2026-11-27) – example gallery, application gallery and install guide

**In one paragraph.** KoflCraft 0.2.0 shows what the mesher does and how to
run it. The new [example gallery](docs/gallery.md) has eight block-mesher
and eleven polyhedral entries, the [recipes](docs/recipes.md) the steps
behind them and the [application gallery](docs/applications.md) three
engineering cases (the shell side of a shell-and-tube heat exchanger from
its STEP file, the seven-tube furnace of FoehnCraft's gallery and a
three-element airfoil). Every entry carries the exact commands that made it,
its checked numbers and a picture made headless by MurmelCraft, and a script
in `tools/gallery/` makes every entry again. The README has an install
section and [docs/install.md](docs/install.md) a step-by-step guide for
macOS, Linux and Windows. The mesher itself, its file formats and its tools
are unchanged from 0.1.0.

### Highlights

- **Example gallery and recipes.** Block meshes (channel, pipe O-grid and
  split, elbow, NACA C-grid, multi-element airfoil, triangle splits) shown
  with their blocks coloured and exploded; polyhedral meshes from a box to
  the Manifold, the furnace and a pipe with a baffle, a plate and a probe.
- **Application gallery.** Heat exchanger shell side (177,994 cells),
  seven-tube furnace (222,715 cells) and three-element airfoil, each
  stopping at the checked mesh.
- **Install guide.** Prerequisites and commands per system; Gmsh is
  optional.

### Corrections

- The 0.1.0 notes give the seven-tube furnace as 1.9 million cells. Since
  the polygon-prism layers of BL-11 (#69, part of 0.1.0) it builds with
  222,715 cells; the README now says so.

### Known limits

- Unchanged from 0.1.0. The tube side and the solids of the heat exchanger
  need the multi-domain mesher (MD-06 to MD-18), which is not built; the
  STEP file is read through Gmsh in the gallery script, since KoflCraft has
  no STEP reader yet.
- No prebuilt binaries yet: build from source.

### All changes

#### Documents

- **Install section in the README.** How to build KoflCraft from source
  (prerequisites, clone, build, the three programs in `target/release/`,
  `cargo install`, update), with a placeholder for release downloads. The
  minimum Rust is corrected from 1.85 to 1.88 (`sha2` 0.11 needs 1.88).
- **Install guide for macOS, Linux and Windows.** `docs/install.md` lists
  the tools with the install commands per system (Xcode tools; apt and dnf;
  winget and Chocolatey), makes clear that Gmsh is optional (only the
  `gmsh -check` of `cargo m1 --require-gmsh`; KoflCraft writes `.msh` files
  itself) with the Gmsh install per system, and how to point the
  acceptance run at Foehncraft. The README's install section gives the
  short version per system.

#### Galleries and recipes

- **Example gallery, recipes and application gallery.** `docs/gallery.md`
  with a page per topic (first: eight block-mesher entries, each with its
  `kofl call` commands, checked numbers and a MurmelCraft picture of the
  blocks coloured and exploded), `docs/recipes.md` with the matching
  recipes, `docs/applications.md` (entries to come), linked from a bar at
  the top of the README. `tools/gallery/block_gallery.py` makes every
  entry and picture again; the README slideshow stills moved to
  `docs/gallery/readme-tour.md`.
- **Polyhedral gallery.** `docs/gallery/polyhedral.md` with eleven
  entries (a box, a layered channel, analytic sweeps, a convex STL with a
  size field, an elbow in three modes, the Manifold by hand and from a
  bare STL, the furnace with one and seven tubes, yielding layers and a
  hex core, and a pipe with a baffle, a plate and a probe made tool by
  tool), each with its commands, checked numbers and a MurmelCraft
  picture; `docs/recipes/polyhedral.md` with six recipes;
  `tools/gallery/poly_gallery.py` makes them again.
- **Application gallery.** `docs/applications.md` with three entries, each
  with its commands, checks and a MurmelCraft picture: the shell side of the
  shell-and-tube heat exchanger from its STEP file (the fluid prepared with
  Gmsh as a separate process, then ports, setup and the polyhedral duct in
  KoflCraft: 177,994 cells), the seven-tube furnace of FoehnCraft's gallery
  259 (222,715 cells) and the three-element airfoil. Every entry stops at
  the mesh. `tools/gallery/app_gallery.py` makes them again.
- **README.** The status block points to the galleries, the furnace cell
  count is corrected, the build commands use `kofl`, Leif Kobbelt is named
  with the graphics principle and the install guide is in the
  documentation table.

## 0.1.0 (2026-11-26) – first release: polyhedral and block-structured meshes for FoehnCraft

**In one paragraph.** KoflCraft 0.1.0 is the first tagged release of the
mesher. Milestone M1 is done and verified: clipped Voronoi polyhedra in a
box, validated cell by cell, exported to VTU, Gmsh MSH 4.1, OpenFOAM and
FoehnCraft's own hand-off, and driven from the same engine by the command
line and an MCP server. Beyond M1 the release carries working prototypes of
the later milestones, each with its grade and its gaps on the
[status page](docs/status.md): convex STL meshing with size control (M2),
nonconvex ducts with prism layers carried out to the ports (M3 to M5) and a
second, block-structured mesher (MB1). No result is presented as more than
it is: 9 features are graded verified, 24 partial, 1 unverified.

### Highlights

- **Polyhedral core.** Voronoi cells clipped by their nearest sites with a
  security-radius completeness test (about 25 times faster than all pairs at
  16,000 sites, the same cells), exact side predicates and symbolic vertices
  so neighbouring cells always agree, size fields from datum objects and
  coordinate regions with density-weighted CVT seeding, and sizes derived
  from wall curvature, gaps between walls and feature edges.
- **Nonconvex ducts.** A Rust volume scaffold (wall remesh to a chord
  tolerance, Delaunay tetrahedralization with exact predicates and boundary
  recovery) replaces Gmsh on the Manifold duct; a Voronoi or median-dual
  core with prism layers that follow the core cells and end on the port
  planes; named wall patches and flush openings, walls without layers and
  walls whose layers yield, zero-thickness baffles and plates, polygon-prism
  layers (BL-11), grading on the duct path and an opt-in hex core.
  Validity follows the rules of production finite-volume codes (closed
  shell, positive volume and face pyramids, non-orthogonality below 90°).
- **Boundary patches from a bare STL.** Ten `patch.*` tools, port detection,
  patch proposals (planes, cylinders, spheres, openings, box sides) and a
  FoehnCraft boundary-condition skeleton with the type of every role.
- **Block-structured mesher (MB1).** Topology file with checks, edge laws,
  transfinite interpolation, Thompson–Thames–Mastin elliptic smoothing with
  wall orthogonality and sliding wall nodes, templates for the pipe, the
  elbow, the airfoil C-grid and the multi-element airfoil, edit tools,
  triangle splits and a layout optimiser that cuts the worst
  non-orthogonality of the test layouts from 76°–89° to well below.
- **Hand-off.** `foehncraft.vtkhdf` (blocked VTKHDF agreed with FoehnCraft
  and MurmelCraft) is the default, `foehncraft.vtu` on request, with
  `mesh-evidence.json` and BLAKE3 hashes of every file, streamed to disk as
  written. `cargo m1 --require-foehn` has FoehnCraft read every acceptance
  mesh back in CI.
- **Agent-ready.** One tool registry (dotted ids, JSON Schemas, diagnostic
  codes) behind `kofl` and the MCP server with read and write roots,
  journal and replay, exact estimates before a build, approvals for large
  builds and a generated status page of verification grades.

### Known limits

- Nonconvex ducts are prototypes: the scaffold keeps the ports as they come,
  some CAD-like parts still leave a few cells that fail the final checks
  (the Voronoi core hardening is paused, see `research/voronoi-symbolic.md`),
  and the flow accuracy of the duct meshes is not yet tested.
- Several regions in one mesh (multi-domain, MD-01 to MD-27), STEP input and
  sliding interfaces are decided but not built.
- No prebuilt binaries: build from source with `cargo build --release`.
- Every gap of every feature is listed on the [status page](docs/status.md).

### All changes

### Polyhedral core: Voronoi cells, sizes and exact geometry

- Voronoi cells are clipped by their nearest sites only (ALG-04): a k-d tree gives the neighbours in order of distance, and a security-radius test (Ray, Sokolov, Lefebvre & Lévy 2018) proves each cell complete before it stops (ALG-13). Shared simple vertices are recomputed from the sites and planes that define them, so neighbouring cells agree to the last bit. The all-pairs clipper stays as the reference (`Strategy::AllPairs`) and a test compares both. About 25× faster at 16,000 sites; 256,000 cells build in about a minute (`research/alg-04-neighbour-clipping.md`, `examples/clipping_benchmark.rs`). Algorithm ids are now `..._v2`. Size fields may ask for 200,000 seeds (was 20,000) and the MCP site limit is 20,000 (was 256); inline site lists over MCP are still bounded by the 256 KiB request size.
- Size control for convex STL meshing (ALG-05, GRD-01 to GRD-03, GRD-05, GRD-08): an STL config can give a `size_field` instead of `sites`. Datum objects (point, segment, plane, box, slab, sphere, cylinder, cone) and coordinate regions (box, slab, cylinder in named frames) set sizes; the field is a closed-form, gradation-limited minimum. Seeds follow it by density-weighted CVT, chosen over DistMesh springs in `research/m2-size-control.md`. Results and artifacts carry the achieved sizes per source; `mesh.estimate` counts the seeds exactly; new diagnostic MESH007 `invalid_size_field`.
- Geometry-derived size sources (GRD-04): `curvature` (one cell spans at most `angle` of the wall normal's turn; normal-cycle curvature tensor, Cohen-Steiner & Morvan 2003), `gap` (at least `cells_across` cells between opposite walls; medial-ball thickness, exact for convex domains) and `feature_edges` (a size along edges sharper than `feature_angle`). They keep the closed-form gradation limit as weighted surface primitives in a pruned hierarchy. The `sizing` evidence adds per derived source the method, the pieces held at `min_size` and, for gaps, the cells counted across along the wall normals of the built mesh; shortfalls are listed as limitations. Benchmark against cotangent and normal-deviation curvature and the ray-cast thickness in `research/grd-04-geometry-sizing.md` (`examples/geometry_sizing_benchmark.rs`).
- Polyhedral duct core (`volume_clipped_voronoi_cvt_v1`, now the default): a Voronoi diagram restricted to the scaffold tetrahedra, relaxed by ten density-weighted Lloyd iterations (Yan, Wang, Lévy & Liu). Elbow 1,355 cells instead of 7,005, Manifold 92,058 instead of 417,457. Both stay valid in `foehn mesh`. Max non-orthogonality is 85.9° and 87.7° (was 87.0° and 89.6°). Manifold faces above 70° drop from 3,038 to 605. Core sphericity p05 rises to 0.78 (elbow) and 0.81 (Manifold). At reentrant wall edges, sites are split into mirrored pairs and the diagram is rebuilt. A repaired cell keeps one face per neighbour, slivers are merged, and a layout FoehnCraft would reject is rebuilt with one more Lloyd iteration (`retries`). `"core": "median_dual"` in `volume_scaffold` keeps the old core. `lloyd_iterations` sets the relaxation, at most 200. The hand-off now merges the boundary faces one cell has on one patch, and the Gmsh export splits polygons with more than four nodes. `mesh.estimate` counts the Voronoi core, and `cells_basis` notes the cells added at reentrant edges. Note: `research/m4-voronoi-core.md`.
- Voronoi core, consistent cuts (ALG-16): in the final diagram every vertex of a cell piece is named by the scaffold nodes and sites that define it, and its coordinates and its side of a further bisector follow from the name, so two neighbouring scaffold tetrahedra can no longer disagree about a thin piece. This was the cause of "piece of site S in tetrahedron T has no continuation" on thin CAD-like parts. All points are welded once, globally and independent of order. A film left by the weld joins its largest neighbour, a needle wall polygon joins the cell's other polygon on that wall triangle, and a pinched ring is cut instead of dropped. The report's `voronoi_core` gains `welded_vertices`, `merged_films`, `merged_wall_rings` and `turned_wall_rings`. Manifold stays valid with 95,938 polyhedra (95,666 before). Jacket-like parts now pass the core but still stop in the checks of the wall columns. [Note](research/voronoi-symbolic.md)
- Voronoi core, exact sides (ALG-16): the side of a named vertex of a cell piece relative to a further bisector is now the exact sign of a quotient of two determinants of squared distances (floating-point filter, then expansion arithmetic), after the side predicates of Lévy's PCK. Both cells of a face and every tetrahedron take the same decision, with no tolerance. Wall seeds on the ball of one wall vertex share a stand-in distance from that vertex, so their designed ties are exact zeros. The security radius uses a safe upper bound of each vertex's distance instead of its rounded coordinates. Elbow and Manifold are unchanged in their counts. On a jacket-like part the open cells are gone (3 pairs before); the run still stops in the last checks (two faces with a fan triangle seen from behind by a rounding amount, three wall columns with an inverted sub-wedge, one volume mismatch). [Note](research/voronoi-symbolic.md)
- Voronoi core hardening paused: the research note records the 56 cells of a jacket-like part that still fail the final checks (18 by far more than rounding), the cause traced for the wall columns (exact names, rounded coordinates, true edges shorter than the rounding) and the open options. Earlier counts of 2, 3 and 6 cells were too low. No code change. [Note](research/voronoi-symbolic.md)

### Nonconvex ducts: Rust scaffold, wall layers and solver rules

- Rust volume scaffold (OPEN-07, M4): `volume_scaffold.build` in a duct partition remeshes the STL wall to a chord tolerance (Botsch–Kobbelt loop with the Dunyach curvature target, features and ports kept) and tetrahedralizes it in Rust (Bowyer–Watson with exact predicates, conforming boundary recovery, Delaunay refinement, sliver removal by edge removal). The Manifold duct no longer needs Gmsh; its polyhedral wall lies within 0.050 of the STL (Gmsh scaffold: 0.543). The report names the scaffold source and the measured wall deviation.
- Scaffold boundary recovery converges on regular CAD walls: the wall remesher ends with Delaunay flips between nearly coplanar facets (within the chord tolerance), and recovery splits edges at an input vertex on concentric shells. On the synthetic cooling jacket the recovery diverged and now converges in 12 passes; Manifold needs no recovery points (229,343 cells, smallest 5.6e-3). Tilted port caps from single-precision STL are accepted (port planarity to 1e-6 of the extent). Layer front collisions name their location.
- Gmsh export of polyhedral ducts: when two faces of a cell share more than one edge, one of them is fanned about its centre (in both cells that hold it), so no two subdivision elements share two faces; FoehnCraft refused the Manifold MSH otherwise.
- Thin gaps and thin walls (GRD-04, wall remesh, layers): the wall remesher takes a local-thickness size source for surfaces of any shape (`volume_scaffold.build.thickness`: shrinking-ball medial thickness on the fluid and the solid side, one edge across by default), runs until no edge is far below its target, and keeps a clear zone around sharp edges. `mesh.setup_duct` turns the thickness source on and never asks for a chord tolerance below the STL's own facet error. Prism layers are squeezed locally, with the same layer count, where they would fill more than 30% of a gap, where fronts collide, or where the wall offset would turn a scaffold tetrahedron over. `KOFL_TRACE=1` prints progress lines (counts and lengths, no coordinates). New fixture `cooling-jacket-thin.stl` (0.5 mm gap and 0.5 mm rib). The Voronoi core does not yet complete on the jackets.
- Polyhedral duct core (`volume_median_dual_v2`): median-dual cells of wall vertices on reentrant wall edges are split along scaffold faces into one part per wall plane, so no face between a wall prism and the core has S·d ≤ 0. FoehnCraft's `foehn mesh` now accepts the polyhedral elbow (10 inverted faces before) and Manifold (18 before). `cargo m1 --require-foehn` also reads the Manifold ducts back and fails on any export FoehnCraft calls invalid. `mesh.estimate` labels polyhedral duct counts in `cells_basis`, since the split adds a few cells after the estimate. Note: `research/m4-reentrant-dual-split.md`.
- Polyhedral ducts: the wall layers now follow the Voronoi core cells (wall columns, `research/m4-wall-columns.md`). Each core cell's wall polygon in a wall triangle is extruded through the layers at fixed barycentric coordinates, and the polygons of one core cell over coplanar wall triangles merge into one column. Over curved walls no layer cell spans two triangles, because FoehnCraft fans a bent face about its node average. FoehnCraft reads both fixtures as valid with exact volumes and no inverted faces. Max non-orthogonality is 80.1° on the elbow (was 85.9°, faces above 70° 44 → 2) and 82.8° on Manifold (was 87.7°, 605 → 67). Manifold has 162,435 cells instead of 92,058, and sliver layer cells remain on its curved walls (smallest cell about 5e-11). `"wall_join": "split_cap"` in `volume_scaffold` keeps the earlier join. The hand-off merges a cell's boundary faces on one patch only when the result is flat. `mesh.estimate` counts two layer cells per wall triangle and layer for columns and labels `cells_basis` approximate. The Gmsh export writes each wall column as its native prisms. A Clippy lint of the current stable toolchain in `mesh-acceptance` is fixed.
- Polyhedral ducts: the columns wall join now builds a valid Manifold mesh on the Rust scaffold (0 inverted faces in FoehnCraft, exact volume). A merged wall column whose footprint is nonconvex is split back into its units when FoehnCraft's test (S·d) between it and a neighbour fails or comes within 5° of failing on any layer. Before, every layout was rejected. Core faces merge only when every vertex of every merged ring lies in the plane, not only the outer loop, and only to the tolerance of the shell check. A tent of rings with a flat rim was flattened, and the core cell lost volume (MESH006 on the third layout). The hand-off's merge of boundary faces has the same all-vertex test. Manifold keeps `"wall_join": "split_cap"` for now, because columns there still have sliver cells (volume ratio about 1e13).
- Polyhedral ducts: the wall columns no longer leave sliver cells on curved walls. Wall triangles at edges where columns end (curved walls and reentrant edges, not sharp convex corners) each get a fixed Voronoi site on the balls of their three corners (conforming wall seeds, after VoroCrust; `research/m4-wall-columns.md`), so the core cell over such a triangle meets the wall in exactly that triangle. The other sites keep 1.5 ball radii away, wall-vertex sites without a ball stay on their march line, and a column below 5% of its wall triangle joins a neighbour in its plane. Two cells that met in two polygons round a reentrant wall edge are split. FoehnCraft on Manifold with columns: 239,347 cells (before 505,937), 0 inverted faces, exact volume, maximum non-orthogonality 74.5° (87.9°), 3 faces above 70° (412), skewness 1.44 (2.59), volume ratio 1,882 (1e13), smallest cell 1.1e-3 (9e-13), valid at the first layout in 130 s. Elbow: 1,004 cells, 56.6° (80.1°), volume ratio 77 (727). The Manifold fixture now uses the columns join (split cap: 89.1°, 1,931 faces above 70°, volume ratio 285); `"wall_join": "split_cap"` stays available. The core cells at seeded walls are lower: core sphericity on Manifold is 0.74 at the median (0.85), on the elbow 0.62 at the minimum (0.73).
- Mesh check: a long thin planar polyhedron face far from the origin is no longer rejected as nonplanar. The face normal is summed about the face's first vertex, and offsets are measured from the least-squares plane. The report gains `wall_seeds`, `seed_flips`, `unseeded_wall_triangles`, `torn_contacts`, `absorbed_columns` and `collapsed_pieces` under `voronoi_core`.
- Wall columns, nonconvex wall polygons: a wall polygon of a core cell is triangulated by ear clipping instead of a fan from its first corner, with straight corners put back by an edge split, so a polygon with a notch or a speck no longer gives inverted layer sub-wedges. The patch area check uses the vector area of a boundary face, which is the true area of a planar face that is not convex. On a jacket-like part all layer cells now pass (23 sub-wedges were inverted); the run still stops in the last check on a few core cells (fan triangles seen from behind by a rounding amount, three missing faces between cells). The checker's planarity limit for polyhedron faces goes from 1e-10 to 1e-7 of the face size (maintainer's choice): the core welds points up to 1e-10 of the model size apart, and a face within the limit is fanned from its vertex mean as FoehnCraft does. Elbow and Manifold counts are unchanged. [Note](research/voronoi-symbolic.md)
- **Solver rules decide duct validity** (decision 2026-11-25): a duct mesh is valid when every cell has a closed shell, positive volume, positive face pyramids on its centroid and faces at less than 90° non-orthogonality, as in production finite-volume codes. Flat faces are no longer required (`maximum_warping` reports the largest warping angle). Patch areas and volume against the STL, face pairing and winding are still checked.
- **Median dual is the default polyhedral core**, as the dual of a tet mesh in production polyhedral meshers. A dual cell that breaks the solver rules is split into valid parts: its convex tet-corner pieces, regrown while the rules hold and each face shared with a neighbouring cell stays one polygon. Elbow: 7,011 cells (5 split), 0 invalid. Standard cooling jacket at size factor 2: 1,194,032 cells, 0 invalid (it failed with 58 cells on the Voronoi core).
- The Voronoi core (`"core": "voronoi"`) is on hold: its wall-join cells can break the solver rules (3 on the elbow with columns, 1 with split caps), and the build rejects them.

The solver rules now judge the mesh as it is exported: the faces between two
cells merged into one polygon and the cell centroid taken exactly from the
fan-triangulated shell, as the hand-off and FoehnCraft take them. Cells are
split against that same view. The elbow median dual splits one cell
(238 polyhedra); the Voronoi columns join passes there again.

Cells that still fail on the exported mesh (against a neighbour) are split
again into halves by volume until the mesh passes. The cooling jacket
(1.19 million cells) now builds with 0 failing cells and the export finds 0
faces turned away. When layer cells fail, the message says that the wall
layers collide or fold.
- Solver-rule count beside the strict duct checks: every duct mesh is also counted against the validity rules of production finite-volume codes (closed shell, positive volume, positive face pyramids, faces at less than 90° non-orthogonality, warped faces allowed, geometry from the vertex-mean triangle fan). `Measurements::solver_rules` holds the counts and `KOFL_TRACE=1` prints them. Report only; the strict checks still decide.
- **Named wall patches and flush openings** in the polyhedral duct: a patch map may name any number of wall patches. Each one keeps its name and role in the report, the Gmsh physical groups and the FoehnCraft hand-off. An inlet or outlet that sits flush with its wall grows wall layers instead of contracting in its plane. New fixture: the box furnace from FoehnCraft gallery 259.
- **Wall patches without layers** (`no_layers` in the partition): the layers of the walls around run straight into a planar patch that grows none, so on the furnace the tube layers end on the side walls as rings around each tube. The patch's own facets slide in its plane to make room. The furnace fixture names its side walls `sides`.
- **Walls whose layers yield** (`layers_yield` in the partition): a planar wall keeps its layers, and the walls that cross it run their own layers straight through them down to it, with no mitre. On the furnace, `"layers_yield": ["sides"]` keeps the side walls' layers and lets the tube layers win at the junction: a ring of (tube layer x side layer) hexahedra around each tube.
- **Rim vertices of a tube keep its polygon**: every vertex of a source feature line is now kept as a corner of the wall remesh, so the rim of a tube (or any polygonal opening) follows the STL's segments and no long chord cuts across the hole. On the furnace the layer rings at the side walls sat up to 4.5 mm inside the tube circle; they now stay on the polygon.
- **Polygon-prism wall layers** (BL-11): with the median dual core, the six sub-wedges per wall prism and layer are merged into one polygon prism per wall vertex sector and layer, as in production dual meshers; the sub-wedges stay the cell's exact prism decomposition (the Gmsh file still writes them as prisms). Columns on curved walls whose merged cell would fail the solver rules start as corner prisms, and any cell that fails as exported is split back. The standard cooling jacket has 186,716 cells instead of 1,187,199 (all pass the solver rules) and builds in 53 s instead of 57 s; Manifold has about 138,000 instead of 1.08 million. The report gains `layer_polyhedra`, the normal thickness ranges now include prism polyhedra (they were empty for those layers), and the cell estimate counts the polygon prisms. The Gmsh writer, the hand-off, the re-check after splits and the face pairing of the final check are faster.
- Zero-thickness shells in the scaffold (SHL-01 to SHL-03): `shells: [{name, polygon}]` in a duct partition puts each baffle or plate into the tet scaffold of the median-dual core. The wall is cut along the shell before the remesh, the shell is meshed at the local size and the scaffold is split into two sides, so each shell comes out as the wall patches `<name>` and `<name>_back` with one owner cell per face; free edges inside the fluid stay closed and the wall layers run into the shell. The build report lists each shell with its areas, faces and free-edge length. The Voronoi core keeps the exact cut of its convex cells. A shell over a port cap or touching another shell is refused with its name for now.
- Shell tools and shell sizes (SHL-01): `shell.add`, `shell.list` and `shell.remove` edit the shells of a duct partition by name (a repeated name, a nonconvex polygon and a shell touching another are refused; with the STL, `shell.list` shows the default sizes). Each shell has its own cell `size` (default: an eighth of its narrow width, capped by the build's `max_size`) and `edge_size` on its free edges (default: half the size), both in the build's size field, so the wall line and the tetrahedra around the shell are refined too. The shell is graded from its wall-line edges and splits encroached boundary edges (Ruppert), wall-line edges once with their wall triangles: on the pipe test the plate goes from 12 to 390 triangles and the baffle's smallest angle from 4.5 to 15.4 degrees. The report gives each shell's sizes, where they came from and the achieved edge lengths.
- Grading on the duct path (GRD-02, GRD-03, GRD-08): `volume_scaffold.build.grading` refines the wall and the core with datum objects and coordinate regions, the report gives each source's achieved cell sizes, and `grading.add`, `grading.list` and `grading.remove` edit the sources of a partition by name.
- Hex core with layers (prototype, opt-in): `"core": "hex_core"` in `volume_scaffold` fills the bulk of a duct with the cubes of a 2:1 balanced octree and the gap to the wall layers with the median dual, joined face to face (hanging-node faces at size jumps). On the furnace at an interior size of 0.0625 it builds in 26 s instead of 42 s with 7% fewer faces but 3% more cells, so it stays out of the region menu for now ([note](research/hex-core.md)).
- **Faster duct build with the median dual core**: the repeated split of cells that fail the solver rules on the exported mesh no longer checks the whole mesh after every round. The face table is kept up to date and only the cells within two face neighbours of a split are checked again, with the same verdicts as a full check. The full check itself runs on all cores with no allocation per face. The standard cooling jacket at size factor 2 builds in 64 s instead of 271 s (4 cores) and its files are byte-identical to before (1,187,199 cells, 0 failing).
- **Faster duct export and final check**: the volume, Gmsh, patch and report files are written side by side while the FoehnCraft hand-off mesh is built, and the element quality measures of the final check run on all cores. The standard cooling jacket at size factor 2 builds in 56 s instead of 64 s; every mesh file is byte-identical. `KOFL_TRACE=1` now also prints the wall-clock seconds of each stage.

### Boundary patches

- Boundary patch tools (BC-01, BC-02): ten registry tools `patch.init`, `patch.list`, `patch.select_plane`, `patch.select_box`, `patch.select_normal`, `patch.grow` (feature-angle region growing), `patch.split`, `patch.merge`, `patch.rename` and `patch.set_role` define the boundary of a closed STL (convex or not) step by step. Each reads a `koflcraft.patch-map` and writes a new one; every read checks that the map belongs to the STL and gives every facet exactly one patch (BC-06), and `patch.list` reports area, mean normal, bounds, regions and neighbours per patch. `generate-stl` and `inspect-stl` take `--patches MAP` (tools: `patches`): the map's names, which are FoehnCraft boundary names, name the faces in MSH 4.1, the FoehnCraft VTU and OpenFOAM, and its roles are saved with the artifact (BC-04). New codes PATCH001 to PATCH004, new MCP limit `max_patch_facets` (200,000). `cargo m1 --require-foehn` reads a patched box in all three formats with `foehn mesh`. Method and checks: `research/m2-patch-tools.md`.
- Bare STL to duct mesh (BC-03, ports): `patch.detect_ports` finds the planar end caps of a closed STL's pipes and writes a patch map with `walls`, `inlet` and `outlet`, with the ranked candidates as evidence; `mesh.setup_duct` writes a polyhedral partition sized from the port radius (`size_factor`); `generate-duct` and `mesh.generate_duct` read a `koflcraft.patch-map` in place of a port file, so the ports need not be contiguous facet ranges. New synthetic fixture `test-fixtures/cooling-jacket`.
- Patch proposals and boundary-condition skeleton (BC-03, BC-05): `patch.propose` splits a bare closed STL at feature edges into planes, cylinders, spheres and freeform faces, marks openings and bounding-box sides and writes a patch map to rename and give roles; `bc.skeleton` writes a FoehnCraft case with the type of every role and TODO comments in place of physical values.

### Block-structured mesher (MB1)

- Concept and requirements for a block-structured mesher variant: `research/block-structured-concept.md`, requirements v1.0 section 4c (BS-01 to BS-19), OBJ-21 and milestone MB1.
- Block-structured mesher, first step MB1a (OBJ-21, BS-01..BS-14 in part):
  the block topology file `koflcraft.block-topology` 1.0, a check of
  indices, handedness, edge curves and laws, count chains, faces and
  patches; uniform, geometric and two-sided tanh edge laws; lines and arcs;
  transfinite interpolation of faces and blocks; point-matched hexahedra
  built without welding; validation with corner Jacobians and conservation;
  VTU, MSH 4.1, FoehnCraft VTU and evidence with block ranges; templates
  `channel` and `pipe_ogrid`; tools `block.template`, `block.check`,
  `block.grid` and the diagnostic BLOCK001.
- MB1 runs as a parallel track next to M5 (requirements section 4c).
- Block mesher MB1b: `block.grid` takes `algorithm: {"kind": "elliptic"}` for Thompson–Thames–Mastin smoothing of every node off the boundary, across block faces, with wall orthogonality and first-spacing control at wall patches (BS-09); wall orthogonality without a wall patch is refused (BS-12). The report gives the wall angles before and after.
- Block mesher MB1c: `block.template` writes an `elbow` (pipe O-grid swept through a bend with optional straight legs) and an extruded `airfoil_cgrid` (NACA 4-digit or a Selig/Lednicer coordinate file, blunt trailing edges closed). The topology file gains spline edges and `surfaces` (cylinder, torus) that boundary faces are projected onto (BS-07); the handedness check follows curve tangents.
- Block mesher MB1d: the elliptic smoother freezes the TFI residual so only the wall controls move nodes, moves interior block vertices, lets nodes on planar `symmetry` patches slide in their plane (an extruded airfoil with one span cell is now smoothed), and solves grid lines with line Gauss–Seidel. The elbow no longer gets a worse cell than TFI (FoehnCraft max non-orthogonality 23.45° against 23.7°). The default iteration cap is 10,000 and the `block.grid` report gains `moved_vertex_nodes`, `sliding_patches` and `moved_sliding_nodes`.
- Block mesher MB1e: edit tools for a block topology (BS-04). `block.list` shows vertices, blocks, edges, patches and chains. `block.set_count`, `block.set_distribution`, `block.set_edge_curve`, `block.move_vertex`, `block.set_patch`, `block.add_vertex`, `block.remove_vertex`, `block.add_block`, `block.remove_block` and `block.split_block` each write a new checked topology or refuse the edit with nothing written. A split carries through the chain of opposite edges and keeps the grid nodes on block edges; the steps replay from the journal.
- Acceptance (FC-06 for block meshes): `cargo m1 --require-foehn` builds the pipe, elbow and airfoil C-grid block templates with TFI and elliptic smoothing, plus a pipe split by `block.split_block`, has FoehnCraft read each `foehncraft.vtu` and `mesh.msh` back against KoflCraft's evidence, and fails if elliptic smoothing raises FoehnCraft's max non-orthogonality above the TFI grid's.
- Block mesher (MB1f): `block.grid` with `{"kind": "elliptic", "wall_sliding": true}` lets wall nodes slide along curved walls toward orthogonal grid lines, block vertices included. Sharp corners such as trailing edges stay fixed.
  - **Extruded sections:** nodes slide along the section contour. On the NACA 2412 C-grid, FoehnCraft's max non-orthogonality drops from 47.0° to 44.7°.
  - **Cylinder and torus walls:** the block-edge nodes slide on the surface and the face nodes follow. The pipe and the elbow stay at their quality.
- Block mesher: `block.template` with `multi_element_airfoil` writes an extruded H-grid around a main element with an optional slat and flap. Each element is a NACA 4-digit section or a Selig/Lednicer file, placed by chord, deflection, gap and overlap; trailing edges are blunt (0.5 % of the chord by default).
  - The layout needs a negative overlap (the slat's trailing edge ahead of the main element's nose, the flap's nose behind the main trailing edge). Other layouts are refused with a message that names the gap to change; a slot topology for overlapping elements is not built yet.
  - Elliptic smoothing on this template uses a faster control decay and up to 40,000 sweeps, and wall nodes whose spacing control sits at its bound (the blunt trailing-edge faces) no longer keep the smoother from converging.
- Multi-element airfoil template (MB1g): each element sits in a wall ring of six blocks, with a cove where a flap's nose sits under the main element, and a new layout optimiser (`block::layout`, after Sauer & Morsbach 2023) moves the corners, edge shapes and end spacings of the other blocks toward orthogonal cells. On nine test layouts the largest non-orthogonality falls from 76°–89° (up to 240 cells over 70°, two layouts refused) to 47°–68° with no cell over 70°; elliptic smoothing converges in 1,310 sweeps instead of 40,000. `block.template` reports the optimisation under `layout`. Design note: `research/block-layout-optimisation.md`.
- Triangle split for block topologies (MB1h): `block.split_triangle` turns a block with a flat corner into three blocks around a centre (the tri-center map). The new cells run as a row through the neighbouring blocks to the boundary. `block.optimize_layout` optimises any extruded topology and tries every corner of 150° or more as a split. It keeps a split only when the worst angle of the split blocks drops by 2° or more and the whole grid gets no worse in angle, cells over 70°, folds or cell growth. On a triangle beside a quadrilateral, the worst angle falls from 62° to 26°. The multi-element airfoil runs the same trigger, but its layout has no triangle blocks, so nothing changes there. New templates `triangle` (three hexahedra) and `tetrahedron` (four hexahedra) are building blocks for 3D templates. Design note: `research/block-triangle-split.md`.

### Hand-off to FoehnCraft and file formats

- Gmsh export writes MSH 4.1 ASCII by default, the version FoehnCraft reads (FC-01, OPEN-11). `gmsh-2.2` keeps the old version. Box, STL, channel, sweep and duct meshes share one element model, so both versions carry the same elements. The M1 acceptance runner reads 4.1 independently.
- Every mesh type writes `foehncraft.vtu`, a single VTU with polyhedral cells, boundary faces, region numbers and patch and zone names that FoehnCraft reads (FC-02), and `mesh-evidence.json` with the summary FoehnCraft must reproduce and the SHA-256 of each file (FC-05). Box and STL meshes export `foehncraft` and `openfoam` (`polyMesh`, FC-03). Patch names become TOML bare keys with a role (FC-04, `docs/foehncraft.md`). Cell pairs that share several faces get one merged face, as FoehnCraft requires.
- `cargo m1 --require-foehn` reads every acceptance mesh exported for FoehnCraft with `foehn mesh` and compares counts, volume, patch areas, closure and inverted faces with KoflCraft's summary (FC-06). CI builds FoehnCraft and runs it.
- Streamed output (CORE-06, FC-05): every file of the sweep, channel and duct bundles and of `export` (VTU, Gmsh, FoehnCraft VTU, OpenFOAM) now goes to disk as it is written, hashed with SHA-256 on a second thread on the way, and `mesh-evidence.json` and the `mesh.export` result take their digests from that stream. Files are byte for byte unchanged. A 2.5 million cell sweep peaks at 3.5 GB instead of 6.5 GB and runs in 29 s instead of 35 s. A failed file still removes the whole bundle. [Pitfall](docs/pitfalls.md#whole-files-in-memory)
- Blocked VTKHDF hand-off (FC-02, FC-05): `--handoff vtkhdf` on `generate-sweep`, `generate-channel` and `generate-duct` (tool input `"handoff": "vtkhdf"`) writes `foehncraft.vtkhdf` in place of `foehncraft.vtu`, and `export ARTIFACT foehncraft-vtkhdf OUT` writes it for box and STL meshes. The file is layout 1 of the blocked VTKHDF agreed with MurmelCraft and FoehnCraft: VTKHDF 2.4, cells in Hilbert order cut into partitions of 65,536 with one ghost layer, global ids, block bounds, and one PolyData block per patch with its owner cells and role, so a viewer can read only the blocks it needs. KoflCraft writes the HDF5 itself (`mesh_io::hdf5`, from the HDF5 File Format Specification), streamed and hashed like every other file. The default stays `foehncraft.vtu`. [Format](docs/foehncraft.md#blocked-vtkhdf)
- The blocked binary `foehncraft.vtkhdf` is now the default FoehnCraft file of the sweep, channel and duct bundles, as the maintainer chose once FoehnCraft could read it (FoehnCraft PR #252); `--handoff vtu` (tool input `"handoff": "vtu"`) writes `foehncraft.vtu` as before. The FoehnCraft round trip of the full CI run now reads the VTKHDF bundles and exports too. The block mesher still writes `foehncraft.vtu`. [Format](docs/foehncraft.md#blocked-vtkhdf)
- Every file KoflCraft writes is hashed with BLAKE3 instead of SHA-256 (the maintainer's choice, 2026-11-24): `mesh-evidence.json` is format 1.1 with `file_hash: "blake3"` (1.0 meant SHA-256 and stays checkable in MurmelCraft), and the `files` of tool results carry the key `blake3` instead of `sha256`. Provenance digests of small inputs (`source_sha256`, `config_sha256`, artifact and journal digests) stay SHA-256.

### Agents: tool registry, MCP, journal and verification grades

- New crate `mesh-tools`: the tool registry (AG-12) with 13 dotted tool ids, input and output JSON Schemas, action kinds and the result envelope `koflcraft.tool-result`, and the registry of diagnostic codes (AG-18, `diag.codes`). New binary `kofl` with `kofl commands [--markdown]`, `kofl call ID --input FILE`, `kofl diag codes`, `kofl info`; `docs/tools.md` is generated from the registry. `mesh-cli` runs every command through the registry; error objects gain the registered `diagnostic` code. `generate-duct` now prints `{schema_version, output, report}` like the MCP tool did.
- Journal and replay (AG-13): `kofl --journal FILE` or `KOFL_JOURNAL` records every tool call in a `koflcraft.journal` file; `kofl run --script FILE [--keep-going]` (tool `journal.replay`) runs it again and reports each call whose status, exit code or result digest differs (TOOL005). `mesh.export` results now name the format and the SHA-256 of every written file.
- The MCP server runs through the tool registry (AG-12, AG-14): `kofl mcp --read-root DIR --write-root DIR [--journal FILE]` (and `mesh-mcp` with the same arguments) refuses to start without both roots, reads only below read roots and writes only below write roots. `tools/list` names every tool by its dotted id with annotations and an envelope output schema; `tools/call` returns the `koflcraft.tool-result` envelope as structured content and still accepts the old tool names. `mesh-mcp --output-dir DIR` is kept as short for one root of both kinds. Calls can be journaled with `via: mcp`.
- `cargo xtask layering` (SW-19) checks the crate layers of requirements section 6 and that the front ends reach the engine only through `mesh-tools`. CI gains a `checks` job: format, layering, clippy with `-D warnings` and the test suite. Requirements section 1a and the M1b status are updated.
- Verification grades (AG-17): `docs/features.toml` holds each feature's grade (verified, partial, unverified, open), how it was checked, its tests and gaps; `cargo xtask status` generates `docs/status.md`, and `cargo xtask status --check` (in CI and as a test) fails when the page is out of date, a cited test does not exist, or a requirement id is unknown. Requirements section 1a now points to the page. New dependency `toml` in `xtask` only.
- `mesh.report` version 2 (AG-16): over MCP it returns a summary (counts and extremes of the cell and face metrics) with one page of rows and a `next_cursor`; pages hold at most 500 rows (`page_size`). The command line keeps the full report. The acceptance runner follows the cursors and compares the reassembled rows with the CLI report.
- `mesh.estimate` and `kofl --check COMMAND` (AG-15): the exact cell count of every build tool's input before it runs, with rough memory and output bytes and the files it would write. The engine gains `channel::cell_count`, `sweep::cell_count` (2D section only) and `duct::cell_count` (from the surface, partition or scaffold); a test compares each estimate with the cells then built.
- MCP approvals (AG-15): before a build runs over MCP, the server estimates it. Builds within `max_build_cells` and `max_output_bytes` run; larger ones (or ones over an input limit) ask the user through MCP elicitation and run once on approval, with a limitation in the result. New codes TOOL009 (approval needed but the client cannot ask), TOOL010 (declined) and TOOL011 (refused by policy). `kofl mcp --policy FILE` reads a TOML policy (allow, ask or refuse per action kind, and the limits); the file must lie outside the write roots.

### Documents, colour maps and CI

- Multi-region meshing strategy decided on decision cards: `research/multi-region-strategy.md`, requirements v1.1 MD-20 to MD-27 (one scaffold for all polyhedral regions, region mesher menu and defaults, thin swept prisms, conformal block–poly joining, proposal table, hex-core track); MD-05 sliding after M5b.
- README slideshow: three pictures of the Manifold mesh (patches, cell types under a clip plane, non-orthogonality) made by MurmelCraft's headless `export.image`, an animated WebP near the top of the README with alt text, the stills with captions in [docs/gallery.md](docs/gallery.md), and the recipe in [tools/readme-tour](tools/readme-tour/README.md).
- Colour maps shared with FoehnCraft and MurmelCraft: `docs/colour-maps.md` sets Rainbow Desaturated (ParaView's eight control points) as the map of every picture, Inferno as the second, and holds the shared table that `tests/colour_maps.rs` checks.
- `docs/colour-maps.md` names Rainbow Uniform (Colin Ware) as the map of signed values centred on zero, as in MurmelCraft and FoehnCraft.
- **Faster CI**: the tests run with cargo-nextest, which runs the test binaries side by side instead of one after the other. Locally the fast suite went from 97 s to 48 s.

