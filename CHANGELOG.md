# Changelog

## Unreleased

Nothing yet.

## Summary

| Version | Milestone | Highlights |
|---|---|---|
| 0.6.0 (2026-12-08) | Block-dominant meshing, block grids on CAD | Variational block grid as default (B0, B1), block nodes sliding on cylinders, STL walls and exact STEP faces with kept or relaxed edges (B2, `step.inspect`), a hand-made all-hexahedra template of a 4-valve engine head with ports (B3) and a 3.5x faster smoother; no tangled cells (CORE-09), walls of surfaces of revolution at every position (CORE-10); motion bundles from mesh files and STLs with an epoch planner (KE2), crank offset; rotor and stator zones (MD-01, MD-02, MD-05). |
| 0.5.0 (2026-12-05) | Block-dominant meshing, engine meshes | Motion bundles for FoehnCraft's moving piston and valve flows: `kofl motion build` writes the meshes of one cycle for a body on a prescribed periodic path with a certificate per mesh, `kofl motion check` replays a bundle from its files, and `kofl motion transfer` hands a field over between two general polyhedral meshes with exact overlap volumes (KE0, KE1); the cell layers at the rim of a cut keep their thickness; the Mac programs are signed with an Apple Developer ID and notarized by Apple, so they start without Open Anyway. |
| 0.4.0 (2026-12-01) | Block-dominant meshing, one command | One meshing command, `kofl mesh`, for STL files, MurmelCraft's surface file and block topologies, with hexahedra swept into pipes, a plan to change, several inlets and outlets, symmetry planes and opening layers; the old build commands and their code are removed; the shared Linux install into `/opt/foehncraft/KoflCraft` with chosen permissions. |
| 0.3.2 (2026-11-28) | Block-dominant meshing, follow-up | Kraxn, the installer of all three programs, on the release, and "Quick install with Kraxn" in the README; Linux ARM downloads; wall layers that retract where they fold, port caps meshed in their plane (the bare elbow STL in about 3 s), a bounded scaffold build and a regression ladder in CI. |
| 0.3.1 (2026-11-28) | Block-dominant meshing, follow-up | Parallel tubes and reducers swept (heat exchanger tube side joined to both bonnets), tubes into box headers on coarse STLs, square cuts zipped at their corners, face overlay and non-conformal tet split (BS-16), README guide to connect an AI assistant. |
| 0.3.0 (2026-11-28) | Block-dominant meshing, first steps | Region proposal (`regions.propose`: heat-method wall distance, flow potential, skeleton, regions) and sweep fill (`regions.fill`: swept O-grids of hexahedra joined conformally to polyhedra, MD-25; H-grid for rectangular ducts), with the elbow and the joined Manifold read back by FoehnCraft in the acceptance run; block T-junctions with a count solve, triangle and tet splits in 3D and a measured 3D trigger; ready-to-run programs for macOS, Linux and Windows on each release; README hero pictures. |
| 0.2.0 (2026-11-27) | Galleries and install guide | Example gallery (eight block-mesher and eleven polyhedral entries), recipes and an application gallery (heat exchanger shell side, seven-tube furnace, three-element airfoil), every entry with its exact commands, checked numbers and a MurmelCraft picture; install guide for macOS, Linux and Windows. No change to the mesher, its file formats or its tools. |
| 0.1.0 (2026-11-26) | M1 done, M2 to M5 and MB1 as prototypes | First release. Clipped Voronoi polyhedra in a box (M1, verified), convex STL meshing with size fields, geometry-derived sizes and boundary patch tools (M2), nonconvex ducts on a Rust scaffold with prism layers to the ports, named wall patches, flush openings, zero-thickness shells, polygon-prism layers and the solver rules of production codes (M3 to M5 prototypes), a block-structured mesher with templates (pipe, elbow, airfoil C-grid, multi-element airfoil), edit tools, elliptic smoothing and a layout optimiser (MB1), the blocked VTKHDF hand-off read by FoehnCraft and MurmelCraft, and one tool registry behind the CLI and the MCP server. **Every mesh checked before it is written; FoehnCraft reads every acceptance mesh back in CI; the seven-tube furnace (1.9 million cells) passes the solver rules.** |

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
- Voronoi core, consistent cuts (ALG-16): in the final diagram every vertex of a cell piece is named by the scaffold nodes and sites that define it, and its coordinates and its side of a further bisector follow from the name, so two neighbouring scaffold tetrahedra can no longer disagree about a thin piece. This was the cause of "piece of site S in tetrahedron T has no continuation" on thin CAD-like parts. All points are welded once, globally and independent of order. A film left by the weld joins its largest neighbour, a needle wall polygon joins the cell's other polygon on that wall triangle, and a pinched ring is cut instead of dropped. The report's `voronoi_core` gains `welded_vertices`, `merged_films`, `merged_wall_rings` and `turned_wall_rings`. Manifold stays valid with 95,938 polyhedra (95,666 before). Jacket-like parts now pass the core but still stop in the checks of the wall columns. [Note](../research/voronoi-symbolic.md)
- Voronoi core, exact sides (ALG-16): the side of a named vertex of a cell piece relative to a further bisector is now the exact sign of a quotient of two determinants of squared distances (floating-point filter, then expansion arithmetic), after the side predicates of Lévy's PCK. Both cells of a face and every tetrahedron take the same decision, with no tolerance. Wall seeds on the ball of one wall vertex share a stand-in distance from that vertex, so their designed ties are exact zeros. The security radius uses a safe upper bound of each vertex's distance instead of its rounded coordinates. Elbow and Manifold are unchanged in their counts. On a jacket-like part the open cells are gone (3 pairs before); the run still stops in the last checks (two faces with a fan triangle seen from behind by a rounding amount, three wall columns with an inverted sub-wedge, one volume mismatch). [Note](../research/voronoi-symbolic.md)
- Voronoi core hardening paused: the research note records the 56 cells of a jacket-like part that still fail the final checks (18 by far more than rounding), the cause traced for the wall columns (exact names, rounded coordinates, true edges shorter than the rounding) and the open options. Earlier counts of 2, 3 and 6 cells were too low. No code change. [Note](../research/voronoi-symbolic.md)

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
- Wall columns, nonconvex wall polygons: a wall polygon of a core cell is triangulated by ear clipping instead of a fan from its first corner, with straight corners put back by an edge split, so a polygon with a notch or a speck no longer gives inverted layer sub-wedges. The patch area check uses the vector area of a boundary face, which is the true area of a planar face that is not convex. On a jacket-like part all layer cells now pass (23 sub-wedges were inverted); the run still stops in the last check on a few core cells (fan triangles seen from behind by a rounding amount, three missing faces between cells). The checker's planarity limit for polyhedron faces goes from 1e-10 to 1e-7 of the face size (maintainer's choice): the core welds points up to 1e-10 of the model size apart, and a face within the limit is fanned from its vertex mean as FoehnCraft does. Elbow and Manifold counts are unchanged. [Note](../research/voronoi-symbolic.md)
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
- Streamed output (CORE-06, FC-05): every file of the sweep, channel and duct bundles and of `export` (VTU, Gmsh, FoehnCraft VTU, OpenFOAM) now goes to disk as it is written, hashed with SHA-256 on a second thread on the way, and `mesh-evidence.json` and the `mesh.export` result take their digests from that stream. Files are byte for byte unchanged. A 2.5 million cell sweep peaks at 3.5 GB instead of 6.5 GB and runs in 29 s instead of 35 s. A failed file still removes the whole bundle. [Pitfall](../docs/pitfalls.md#whole-files-in-memory)
- Blocked VTKHDF hand-off (FC-02, FC-05): `--handoff vtkhdf` on `generate-sweep`, `generate-channel` and `generate-duct` (tool input `"handoff": "vtkhdf"`) writes `foehncraft.vtkhdf` in place of `foehncraft.vtu`, and `export ARTIFACT foehncraft-vtkhdf OUT` writes it for box and STL meshes. The file is layout 1 of the blocked VTKHDF agreed with MurmelCraft and FoehnCraft: VTKHDF 2.4, cells in Hilbert order cut into partitions of 65,536 with one ghost layer, global ids, block bounds, and one PolyData block per patch with its owner cells and role, so a viewer can read only the blocks it needs. KoflCraft writes the HDF5 itself (`mesh_io::hdf5`, from the HDF5 File Format Specification), streamed and hashed like every other file. The default stays `foehncraft.vtu`. [Format](../docs/foehncraft.md#blocked-vtkhdf)
- The blocked binary `foehncraft.vtkhdf` is now the default FoehnCraft file of the sweep, channel and duct bundles, as the maintainer chose once FoehnCraft could read it (FoehnCraft PR #252); `--handoff vtu` (tool input `"handoff": "vtu"`) writes `foehncraft.vtu` as before. The FoehnCraft round trip of the full CI run now reads the VTKHDF bundles and exports too. The block mesher still writes `foehncraft.vtu`. [Format](../docs/foehncraft.md#blocked-vtkhdf)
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
- README slideshow: three pictures of the Manifold mesh (patches, cell types under a clip plane, non-orthogonality) made by MurmelCraft's headless `export.image`, an animated WebP near the top of the README with alt text, the stills with captions in [docs/gallery.md](../docs/gallery.md), and the recipe in [tools/readme-tour](../tools/readme-tour/README.md).
- Colour maps shared with FoehnCraft and MurmelCraft: `docs/colour-maps.md` sets Rainbow Desaturated (ParaView's eight control points) as the map of every picture, Inferno as the second, and holds the shared table that `tests/colour_maps.rs` checks.
- `docs/colour-maps.md` names Rainbow Uniform (Colin Ware) as the map of signed values centred on zero, as in MurmelCraft and FoehnCraft.
- **Faster CI**: the tests run with cargo-nextest, which runs the test binaries side by side instead of one after the other. Locally the fast suite went from 97 s to 48 s.

