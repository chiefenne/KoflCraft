# Meshing tools: which, how, and what combines

One page to find the right tool. Every mesh comes from **one command**,
`kofl mesh GEOMETRY OUTPUT` (MCP tool `mesh.build`), and the
[settings](mesh.md#settings) decide what it builds:

- a **closed STL** (ASCII or binary; an ASCII solid may end with
  `endsolid` or `end solid`) or a **MurmelCraft surface file** gives a
  **polyhedral mesh with prism wall layers** (the default), or with
  `--mesher auto` **hexahedra in the pipes and polyhedra in the rest**,
  joined in one mesh;
- a **block topology** (`.json`, written by `block.template`, edited with
  `block.*`) gives a **block-structured hexahedral mesh**;
- a **thin part** (a STEP file or a bare STL that is one section of a
  constant thickness) is meshed **in 2D: triangles with quad layers at the
  walls**, or **quads only** with `--cells quads`, pushed through the
  thickness.

Every other tool prepares the input (patch maps, block topologies) or the
settings (local sizes, shells, zones) of that command. The moving-mesh
tools (`kofl motion`) use `kofl mesh` meshes as their building blocks.
Every tool works the same from the shell (`kofl call TOOL --input
file.json`) and from an assistant over MCP (`kofl mcp`).

New to KoflCraft? The [quick start](quickstart.md) explains the mesh of
a pipe junction step by step. Short command sequences are in the [recipes](recipes.md), pictures in the
[gallery](gallery.md), every option in the reference pages linked below.

**Keep this page current.** A pull request that adds, changes or removes a
meshing feature, a setting or a combination updates this page and the
matrices below in the same pull request ([AGENTS.md](../AGENTS.md)).

Contents: [The tools at a glance](#the-tools-at-a-glance) ·
[Which mesher for my geometry?](#which-mesher-for-my-geometry) ·
[How each one works and how to call it](#how-each-one-works-and-how-to-call-it) ·
[Combination matrices](#combination-matrices) ·
[Typical chains](#typical-chains) ·
[What does not combine yet](#what-does-not-combine-yet) ·
[Command card](#command-card)

## The tools at a glance

**default**: what you get without asking. **opt-in**: a setting turns it
on. **experimental**: works on the test cases but is not a recommended
route yet. **helper**: prepares input or checks.

| Tool family | What it makes | Input | How you call it | Kind |
|---|---|---|---|---|
| Polyhedral mesher | polyhedral core + prism wall layers, conformal | closed STL, MurmelCraft `.vtkhdf`, STEP (`.step`, `.stp`) | `kofl mesh model.stl out` | default |
| &nbsp;&nbsp;core `median_dual` | dual of the tet scaffold; the most robust | | `mesher.core` | default |
| &nbsp;&nbsp;core `voronoi` | clipped Voronoi cells relaxed by Lloyd; rounder cells | | `mesher.core` | opt-in |
| &nbsp;&nbsp;core `hex_core` | octree cubes in the bulk | | `mesher.core` | experimental |
| &nbsp;&nbsp;core `hex_cut` | octree cubes down to the wall, cut at the top of the layers | closed STL, MurmelCraft `.vtkhdf` without marked edges | `mesher.core` | experimental |
| &nbsp;&nbsp;merge across poor faces | two or more cells become one where a face is more non-orthogonal than an angle | | `advanced.merge_cells_above` | opt-in |
| Mesher auto | O-/H-grid hexahedra swept along pipes, polyhedra in boxes and junctions, joined at flat cuts | STL with inlet and outlet | `--mesher auto` (`--plan` previews) | opt-in |
| Block-structured mesher | multi-block hexahedra; variational, elliptic or TFI grid; walls on cylinders, tori, STL or exact STEP faces | block topology `.json` | `block.template`, `block.*`, then `kofl mesh topo.json out` | opt-in |
| &nbsp;&nbsp;proposed blocks (rough blocking) | a block topology proposed from the surface of a pipe-like part, with a picture and a report; gridded after your confirm | STL or `.vtkhdf` with inlet and outlet | `kofl mesh part.stl plan --mesher block --plan`, look at `plan/blocks.svg`, then `kofl mesh plan/blocks.json out --confirm` (`block.propose`, `block.confirm`); to try it, the test kit `python3 tools/checks/rough_blocking.py` ([rough-blocking-test.md](rough-blocking-test.md)) | experimental |
| &nbsp;&nbsp;several materials in one block mesh | fluids and solids (water, metal, air) as cell zones that share the faces of their contacts, each with kind and material | block topology with several `domain`s | `zones` in the topology or `block.set_zone`, then `kofl mesh topo.json out` | opt-in |
| 2D mesher | triangles in the section of a part, quad layers at its walls (kept in narrow gaps, fans at sharp corners), pushed through the thickness as prisms and hexahedra; quads only with `--cells quads` (the same layers, the rest in blocks along its centre lines, free quads only in the places where a block fails, hexahedra only), with the blocks to look at before a mesh is made (`--plan`: `blocks.svg`, `blocks.json`) and to pick from two layouts, along the centre lines (used unless you pick) or from a cross field (used by itself only where the centre lines give no block, as on a disc; `mesh2d.layout` in the settings; the plan names the better one); names of the boundaries proposed (inlet, outlet, walls, vane_1 …), bodies marked as moving; layers by y+ or first height, zones with their own size | STEP or bare STL that is one section of a constant thickness; a section file (`.section.json`) | `kofl mesh part.step out` (found by itself when the part is thin, `--dimension 2d` otherwise); `kofl section propose`, `kofl section set` for the names | automatic for a thin part |
| Sizes and grading | level, min/max size, local sizes at datum objects and regions; curvature and thin-gap sizing on its own | settings | `--level`, `grading.add/list/remove` | default (automatic sizes) |
| Wall-layer options | layers that run into a wall or symmetry plane, yielding layers, layers along the flow at openings | settings | `layers.*` | opt-in |
| Shells | zero-thickness baffles, plates, fins (two wall patches) | settings | `shell.add/list/remove` | opt-in |
| Rotor/stator zones | two cell zones with a conformal interface (MRF or sliding) | settings | `zones` | opt-in |
| Several regions (fluids and solids) | fluids, solids and porous bodies as cell zones of one polyhedral mesh that share the faces of their contacts, each with kind and material; layers in the fluids only | STL of the outer hull + settings | `domains` | opt-in |
| Bodies of a STEP assembly | the solids of a STEP file joined on their CAD faces: every contact with its area, every closed space between them (a fluid) with volume and caps, what does not join | STEP | `domain.bodies` | helper (read only) |
| Table of regions of a STEP assembly | one row per region (every solid, every closed space): kind, material, the suggested mesher with its reason (a fluid polyhedral with layers, a solid polyhedral, a thin solid swept prisms), interfaces; rows are changed by name and the answer carries the `domains.regions` list for `kofl mesh` | STEP | `domain.propose` | helper (read only); swept prisms are built for thin plates and tube walls |
| Flow space of a CAD part | the space the fluid fills inside a part drawn as metal: openings with a rank and a reason, caps over them, straight ducts in front, leaks shown; kept in a TOML file beside the STEP file | STEP | `kofl flow find`, `propose`, `check`, then `kofl mesh PART.flow.toml OUT` | helper |
| Flow spaces of an assembly | the same for several parts together: cut along their contact, every gap listed to close or to keep, several fluids by name (air side, water side), parts kept with kind and material | STEP | as above, with `--part` for some of the parts, `--gaps`, and `kofl mesh …` for all fluids in one mesh or `--space NAME` for one | helper |
| STEP assembly as regions | the solids of a STEP file and the closed spaces between them as cell zones of one polyhedral mesh, the contacts found from the bodies and shared; a patch per cap and per body's outside; layers in the fluids only; kind and material of a region by its name | STEP with two or more solids | `kofl mesh part.step out` (no settings); `domains.regions` with `name`, `kind`, `material` for what the file does not say | automatic for such a file |
| Patch and BC tools | patch maps (inlet, outlet, wall, symmetry), FoehnCraft case skeleton | STL | `patch.*`, `bc.skeleton` (also for a block topology, with its regions) | helper |
| Heal tools | what is wrong with an STL or surface file (holes, crossings, duplicates, winding, loose pieces) and its repair into a new file; `kofl mesh` does the safe repairs itself | STL or surface file, broken or not | `kofl heal`, `heal.check`, `heal.repair` | helper; safe repairs auto in `kofl mesh` |
| Feature line tools | which lines the mesh follows: detect, keep or relax, small features; stored in the surface file | STL + patch map, or surface file | `edge.detect/propose/set/list`, `feature.small` | helper |
| Porous structures | TPMS lattices and straight-channel honeycombs as solid fields; a periodic unit cell as a closed STL with its numbers; a structure joined into an STL or STEP housing as one closed solid, with ports for one or two fluids; walls and cells that change across the part, cells round an axis, one type turning into another (no mesh yet) | `koflcraft.porous` (TOML) | `kofl porous new/inspect/cell/house/grade/body` | experimental |
| Region proposal | where sweeps and blocks fit (skeleton, labels, picture) | STL + patch map | `regions.propose` | helper |
| Moving meshes | motion bundle: one mesh per epoch, node weights, exact hand-overs | mesh files, or STL + settings | `kofl motion build/check/transfer` | experimental |
| Checks | estimate before a build, replay of recorded calls | any build input | `kofl --check …`, `journal.replay` | helper |

The **tet scaffold** (wall remeshed onto the STL, Delaunay tetrahedra in
Rust, no Gmsh) and the **prism boundary layers** are not separate
commands: every polyhedral, auto and zone mesh is built on them, steered
by `advanced.*` and `layers.*`. In block meshes the wall spacing of the
topology does the job of the layers.

Every run writes `foehncraft.vtkhdf` (the solver mesh), `report.json`,
`mesh-evidence.json` (what was validated) and `settings.json` (every choice
written out: edit it and run again with `--settings`). `--paraview` and
`--gmsh` add viewer files. A mesh that fails validation is never written.

The output folder must be new; `--overwrite` replaces the mesh of an
earlier run once the new one is finished. The terminal shows a short
summary, `--json` prints the whole result ([mesh.md](mesh.md)).

## Which mesher for my geometry?

| Your geometry | Start with | Why |
|---|---|---|
| any closed STL, first look | `kofl mesh model.stl out` | polyhedral with layers meshes every closed volume; sizes come from the smallest opening |
| bare STL without names | `patch.detect_ports` (two pipe ends) or `patch.propose` + `patch.set_role`, then `kofl mesh` | every patch needs a role |
| sector of a bowl or a chamber round its axis, as a bare STL | `patch.propose`, `patch.set_role` for its flat ends, then `kofl mesh part.stl plan --mesher block --plan` | the two cut faces are found and proposed as symmetry planes, one patch each; the sector is blocked round its axis |
| one passage of a vaned wheel, axial or radial (hub and shroud straight, or curved from along the axis to outward; one vane, straight, cambered and staggered, or swept back; two cut faces that do not meet, planes through the axis or curved faces that follow a swept-back vane), as a bare STL | `patch.propose`, `patch.set_role` for the inlet and the outlet, `kofl mesh part.stl plan --mesher block --plan`, then `kofl mesh plan/blocks.json mesh --confirm` (with `output.full_part` in the settings for the whole wheel) | the two cut faces are found because the vane joins hub and shroud between them, and proposed as `periodic_1` and `periodic_2`, a pair turned about the axis; a radial wheel's outlet on its rim is offered as `opening_1`, as the vane does not stand on it; the passage is blocked as a stack from hub to shroud and written as one passage or as the wheel of turned copies; a made-up vane cambered up to 40° passes the gate, at 50° the cells are poor and at 60° it is not blocked; between the curved cut faces of a swept-back vane a sharp tail gets its own layout (`ring_h_swept_tail`, 21 blocks), whose cells stand square on the cut faces: a made-up vane swept back by up to 55° passes the gate, with wall layers too; at 60° the cut faces are not paired on that part; a nose swept back by 40° and more between cut faces that lean with it gets its own layout as well (`ring_h_swept_nose_tail`, 40 blocks, with the tail's layout behind): a second made-up vane swept back by 55° to 70° at its round nose passes the gate, with wall layers too |
| half of a part of revolution (a tank, a chamber with a bowl, cut through its axis), as a bare STL | the same three commands | the one cut face is found and proposed as `symmetry`; the axis is found from the walls and the half is blocked round it through 180° |
| sector or half of a ring (a ring chamber, a gallery: a part of revolution that does not reach its axis), as a bare STL | `patch.propose`, `patch.set_role` to make its two cut faces `symmetry`, then `kofl mesh part.stl plan --mesher block --plan` | the cut faces of a ring are not told from the ends of a bent pipe, so you name them; the ring is blocked round its axis, a round section with the O-grid |
| surface with facet noise, narrow rings, chamfers or thin gaps (the build stops in the wall recovery) | `edge.propose`, look with `edge.list` and `feature.small`, mark with `edge.set`, then `kofl mesh prepared.vtkhdf` | the mesh follows only the kept lines; a blind gap narrower than a cell is capped at its mouth; another gap too thin for three cells stops the run by name; resolve it by hand with `feature.small` (`resolve`, `cell_size`) or relax it |
| pipes with chambers (manifold, heat-exchanger tube side, tee, fork) | `kofl mesh model.stl plan --plan`, look at `plan.svg`, then `--mesher auto` | hexahedra along the flow in the pipes, polyhedra in the chambers |
| finned pipe with water, metal and air (conjugate heat transfer) | `block.template` `finned_pipe` with `case`, then `kofl mesh pipe.json out` | three zones with exact contacts, periodic ends, the FoehnCraft case beside it ([details](block-mesher.md#finned-pipe)) |
| classic shape: channel, pipe, elbow, airfoil, multi-element wing | `block.template`, then `kofl mesh topo.json out` | best hexahedra, full control of counts and spacing |
| an ICEM CFD hexa blocking (`.blk` + `.tin`) | `icem.import`, then `kofl mesh topo.json out` | blocks, counts, bunching and patches taken over; edges follow the `.tin` curves and surfaces, guessed vertices move where a block would fold; millions of cells: settings `mesher.block.kind` `tfi` ([recipe 232](recipes/block.md#icem-import)) |
| ready-made meshes of a machine's parts (Fluent `.msh`: casing, one vane passage, one runner passage, draft tube) | `mesh.connect` with the parts, their copies round the axis, the rotating part and the interfaces (`join`: `imprint`, `sliding` or `patches`) | one mesh: passages copied and welded into rings, one zone per part; imprinted interfaces make one conformal mesh for `[[mrf]]`, sliding ones FoehnCraft's `[[sliding]]` pair, patches a pair whose faces need not match (recipe 234) |
| one pipe from inlet to outlet as an STL (straight, bent, reducer, square to round, mitred duct), block-structured | `kofl mesh part.stl plan --mesher block --plan`, look at `plan/blocks.svg`, then `kofl mesh plan/blocks.json out --confirm` | the blocks are proposed for you (O-grid or one block per section, broken at bends and changes of section) and checked on a trial grid; you confirm before the grid is built. A part with a junction other than a round T, or a chamber off the pipe's axis, is only partly blocked: use auto |
| a round T-junction (a branch at a right angle to a straight pipe, sharp or rounded edge), whole or half with a symmetry plane, block-structured | the same commands as one pipe | 54 or 27 blocks from a template, found from the openings; everything else about a junction (steps, tapers, oblique branches, square pipes) is only partly blocked: use auto |
| a pipe that steps out into a chamber on its axis and back (bends or a port on the axis at its ends), block-structured | the same commands as one pipe | the stretch along the axis with the steps is cut off at the ends of its straight pipes and blocked round its axis; the bends beyond are swept with the stretch's layout on the cut and welded to it: one grid, no patch at the cuts |
| thin part with one section (a channel with vanes, a plate with holes, an airfoil in a box drawn as a slab), as STEP or bare STL | `kofl mesh part.step out`; to look at the names first `kofl section propose part.step part.section.json`, `kofl section set` to change them, `kofl mesh part.section.json out` | found to be 2D by itself: triangles with quad layers in the section, one cell thick with symmetry planes; `mesh2d.extrude` gives the real thickness with walls |
| the section of a part that is not thin (a long extruded duct looked at across) | `kofl mesh part.step out --dimension 2d` | the same mesh; without the switch such a part stays with the 3D meshers |
| thin part, hexahedra only for the solver | `kofl mesh part.step out --cells quads` | quads only in the section: quad layers at the walls, the rest in blocks along its centre lines (few irregular nodes; the report counts them and the blocks). A place where a block fails gets free quads between the blocks that stay; the report lists these places with the reason and their share of the area, and `mesh.svg` shows them in orange. `"mesh2d": {"quads": "free"}` asks for free quads at once |
| thin part, hexahedra only, and you want to see the blocks before a mesh is made | `kofl mesh part.step plan --cells quads --plan`, look at `plan/blocks.svg`, then `kofl mesh part.step out --settings plan/settings.json` | the picture shows the edges of the blocks, the cells of each block along its two directions, the inner nodes where three or five cells meet, and every place with free quads with its reason; no mesh is written. `plan/blocks.json` lists corners, edges and blocks. The mesh of the second command has exactly these blocks |
| CAD part (STEP), polyhedral | `patch.propose` (or `patch.detect_ports`) + `patch.set_role` on the `.step`, then `kofl mesh part.step out` | the wall is remeshed onto the exact CAD faces; patches are whole CAD faces |
| CAD part drawn as metal (a housing, a valve body), flow inside it | `kofl flow propose part.step part.flow.toml`, correct names and roles, `kofl flow check`, `kofl mesh part.flow.toml out` | the fluid is found from the openings; caps, straight ducts in front of openings (`extend_mm`), holes closed with the role `wall`; the walls are the exact CAD faces |
| CAD assembly drawn as metal (a heat exchanger, a valve), the flow between its parts | the same, then decide each `[[gap]]` (`close` or `keep`), and `kofl mesh part.flow.toml out` for all fluids in one mesh (a zone each) or with `--space NAME` for one of them | parts that touch are cut along their contact; one wall patch per part; the metal is left out |
| the same assembly with its metal, for heat transfer (fluids and solids in one mesh) | `kofl flow propose part.step part.flow.toml --solids` (or `meshed = true` in the `[[solid]]` rows you want), set `material`, then `kofl mesh part.flow.toml out` | every space and every part switched on is a cell zone; shared faces where they touch; thin plates and tube walls as swept prisms where the row says `thin_prisms`; parts left out stay walls |
| CAD part (STEP), block-structured | `step.inspect`, `block.set_surface` (kind `step`), `block.check`, `block.set_edges` | grid nodes on the exact CAD faces; small CAD edges relaxed |
| baffles, plates, fins in the flow | polyhedral + `shell.add` | shells are in the polyhedral mesher only |
| stirred tank, fan, rotor | polyhedral + `zones` | one rotor and one stator zone, conformal interface |
| half model, several inlets or outlets | polyhedral, patch role `symmetry` | layers run straight into the plane; openings get layers along the flow |
| body on a periodic path (piston, valve) | `kofl motion build` with `case: stl` (or `case: mesh`) | KoflCraft plans the epochs, meshes them with `kofl mesh`, writes exact hand-overs |

## How each one works and how to call it

### Polyhedral mesher ([reference](nonconvex-duct.md))

1. **Wall remesh**: the STL wall is remeshed to a chord tolerance; sharp
   edges stay as feature lines. With `advanced.feature_lines` only the
   lines proposed to keep stay (sharp, long and connected), the rest is
   meshed over, narrow rings between sharp lines (chamfers, seats) get
   wall cells of their width and layers that taper to 5 percent of it, and thin
   gaps get three cells across, are capped when they end blind and are
   narrower than a cell, or stop the run by name ([how](mesh.md#feature-lines-follow-only-the-lines-worth-keeping)).
   Two walls that meet at 45° or less (the edge of a wedge, a plug on
   its seat) are a gap that closes: the wall is meshed down to the
   smallest size along the edge, and where the edge ends at an inlet or
   outlet the rim of the opening is cut as fine and its wall layers thin
   out with the wall. Nothing is to set for it.
   Use it when a surface with facet noise, narrow rings or chamfers stops
   in the wall recovery.
   A surface file prepared with the `edge.*` tools (or in MurmelCraft) is
   meshed with exactly its marks: [feature-lines.md](feature-lines.md).
   A STEP file is tessellated into a start mesh (the patch tools work on
   it as on an STL) at the `resolution` you set, coarse, normal, fine or
   own values; the wall is then remeshed onto the exact CAD faces,
   follows the sharp CAD edges and the edges between patches on their
   exact curves, and the report measures the wall against the exact faces
   (`wall_deviation.measured_against`) ([how](mesh.md#step-files)). The
   wall corners that the cells add between the surface vertices (edge
   middles, triangle centres) lie on the exact faces and edge curves as
   well, in every layer row; `advanced.flat_wall_faces` leaves them on
   the triangles.
2. **Tet scaffold**: Delaunay tetrahedra with exact predicates, wall
   recovered, refined toward the interior at the grading rate. Beside
   the wall the inner points are a little closer than the wall's own
   (0.8 of a wall triangle's mean edge, 1.2 times its shortest edge
   where the triangle is narrow), so that no inner point faces a dozen
   wall points.
3. **Core cells**: the median dual of the scaffold, a clipped Voronoi
   diagram, or octree cubes in the bulk.
4. **Prism layers**: the wall is offset inward, one polygon prism per wall
   vertex and layer; then the full validation (cells that would be tangled
   are split). Where a curved outer wall bulges into the fluid under a very
   thin first layer, a column is cut into as few slices as the solver
   needs (two to four in most cases); a wall shared with a meshed solid
   keeps its polygon prisms.

```sh
kofl mesh model.stl out                      # level coarse
kofl mesh model.stl out-fine --level fine    # medium, fine: each sqrt(2) finer
kofl mesh model.stl out-2 --settings out/settings.json
```

| Core | Choose it when | Trade-off |
|---|---|---|
| `median_dual` (default) | first; it takes every option (shells, zones, all layer options) | high non-orthogonality possible at reentrant edges |
| `voronoi` | rounder core cells, lower non-orthogonality (Manifold 74.5° against 89.6°) | no layer options, no zones; shells cut the finished cells |
| `hex_core` | large bulk, cubes in the middle (furnace 26 s instead of 42 s) | 16 % more cells on the furnace (measured 2027-01-01); no `yield_on` |
| `hex_cut` | large boxes with few sharp edges that stand into the flow, when the build must be fast (furnace 3 s instead of 44 s, 16 % fewer cells, no face above 70° instead of 163) | two to six times the cells of the default on curved walls; poorer cells than the default on an elbow or a tee; patches without layers must be flat; no STEP, shells, zones, domains, `yield_on`, opening layers, feature lines, cell merging or Gmsh file |

### Wall-layer options ([reference](nonconvex-duct.md#walls-without-layers))

| Option | Effect | Key |
|---|---|---|
| walls without layers | a planar patch grows none; the layers around run straight into it | `layers.none_on` |
| yielding walls | crossing walls' layers run through this wall's layers down to it | `layers.yield_on` |
| symmetry planes, several openings | automatic: layers run straight into every symmetry plane and opening | patch role `symmetry` |
| layers in corners | automatic: beside a concave edge the layers turn towards the corner and keep their height ([details](nonconvex-duct.md#layers-in-corners)) | `advanced.plain_layer_growth` (`true` off) |
| layers in narrow gaps | automatic: each wall's stack gets 30 % of the gap, or half the gap less one cell where that is more; every layer stays ([details](nonconvex-duct.md#layers-in-corners)) | none |
| first cell in narrow gaps | optional: the first layers keep their height where a stack is squeezed, the outer ones take the loss; costs some tilted faces between layer cells ([details](nonconvex-duct.md#layers-in-corners)) | `layers.keep_first` (default 0: off) |
| opening layers | layers along the flow at each opening, from the polyhedra outwards, one cell per polyhedron and layer (default 3, growth 1.2), with values of its own for each opening ([examples](mesh.md#layers-at-the-openings)) | `layers.openings`, `layers.openings.patches.NAME` (`count: 0` off) |

### Sizes and grading ([reference](nonconvex-duct.md#local-sizes-datum-objects-and-coordinate-regions))

Global: `--level`, `--min-size`, `--max-size`. Automatic: curvature, sharp
edges, thin gaps and walls (`advanced.thickness`), growth at
`advanced.rate`. Local: a datum object (point, segment, plane, box, slab,
sphere, cylinder, cone) or a coordinate region (box, slab, cylinder),
added by `grading.add` into a new settings file. The report's `grading`
section shows the sizes reached.

### Shells ([reference](nonconvex-duct.md#thin-shells-baffles-and-plates))

A named planar convex polygon in `shells`, added by `shell.add`; it may
reach past the wall. Two wall patches, `name` and `name_back`; finer cells
along free edges. No layers on the shell itself yet.

### Mesher auto ([reference](mesh.md#mesher-auto))

The domain is split along the flow (the method of `regions.propose`); each
pipe region of one section is swept with an O-grid (H-grid for
rectangles) and the wall layers; the rest is polyhedral; both share their
points at flat cuts. `--plan` writes only `plan.svg`, `plan.json` and
`settings.json`; set a region to `sweep` or `polyhedral` in
`mesher.regions` and run with `--settings`. When nothing fits a sweep or
the join fails, the whole domain is meshed polyhedral and the result says
why.

### Rotor and stator zones ([reference](mesh.md#rotor-and-stator-zones))

`zones` gives one rotor as a meridian profile about an axis. The interface
is meshed as a surface of revolution inside the tet scaffold.
`interface: internal` (MRF) makes interior faces; `patches` keeps two
interface patches (sliding mesh).

### Several regions: fluids and solids ([reference](mesh.md#several-regions-fluids-and-solids))

`domains` names the regions of one model (a point inside each, kind
`fluid`, `solid` or `porous`, a material name) and the contact surfaces
between them (flat polygons or surfaces of revolution). The STL is the
outer hull of all regions. The contacts go into the tet scaffold, so the
cells of both sides share faces and points there. Wall layers grow in the
fluids, also on a fluid's side of a contact with a solid, and never in a
solid. `interface: internal` makes interior faces between the zones;
`patches` keeps two interface patches per contact.

For a STEP assembly, `kofl call domain.bodies` (input `{"file":
"part.step"}`) is the first look: it joins the bodies on their CAD faces
and lists the solids, the contacts between them with their areas, and the
closed spaces between solids and caps, which are the fluids (`water`
between `water_inlet` and `water_outlet`). Bodies that run into each other
or do not close are listed as problems. `kofl call domain.propose` (the
same input, with `size` and `regions` when wanted) is the second look:
the table of regions, one row per cell zone with its kind, its material,
the mesher suggested for it and the reason. A solid counts as thin when
its measured thickness is under four cells of the largest size and under
a quarter of its longest side; a thin solid that can be swept (a plate
between two parallel planes, a tube wall between two cylinders about one
axis) is suggested swept prisms (`mesher: thin_prisms`). `kofl mesh`
builds them: three cells through the thickness over every point of one
of the two large faces (a flat face of a plate, the outside of a tube
wall), joined face by face to the cells around; the list under
`settings` carries the mesher. A thin solid that
cannot (a housing with nozzles, a tank) keeps polyhedra, and the reason
names the CAD face in the way. The `settings` of the answer is the settings
file of `kofl mesh`. A flow space file (`kofl flow propose`, version 1.3)
holds the same table as its `[[solid]]` and `[[fluid]]` rows, with the
mesher, the measured thickness and the reason; that is the file
MurmelCraft shows and edits. `kofl mesh part.flow.toml out` builds from
it: every solid row with `meshed = true` is a region of the same mesh as
the fluids, with the kind, the material and the mesher of its row; a row
with `meshed = false` (every row of a new proposal, unless it is made with
`--solids`) leaves the part out, and its faces are walls of the fluid.
Use this file when the CAD model has no caps over its openings; with caps
drawn in the CAD program the STEP file alone will do.

`kofl mesh part.step out` then meshes the assembly without `domains`
settings: a STEP file with two or more solids, or with one solid and
caps, is read as its joined bodies. Every solid is a `solid` zone named after its body, every closed
space a `fluid` zone (`water` after its caps `water_inlet`, `water_outlet` or `water_outlet_a`; a second
space of that word `water_2`; else `space_1`); every contact is meshed
once on its exact CAD face and shared by the cells of both sides; each
cap is a boundary patch with the role its name says, and the outside of
every solid a wall patch `<body>_wall`. The wall layers grow on the
fluid's side of the walls. A plate or a tube wall with `"mesher": "thin_prisms"` in
`domains.regions` is built as swept prisms, three cells across whatever
the cell size, and in more rows where the solid is long along its sweep
(a row is at most 1.5 times as tall as the edges of its rim are long), so
that the faces on its sides fit the cells of its neighbours
([mesh.md](mesh.md#a-step-assembly-mesh-the-bodies)).
Every zone holds the volume of its body in the CAD model within 0.2 %
(`cad_volume` and `volume_error` of each zone in `mesh-evidence.json`);
where a small round part or cap would miss that as its cells will hold
it, its own faces are meshed finer and the others keep their triangles; `settings.json` of the
run keeps what was used by the name of the zone or patch
(`advanced.tolerance_of`), where it can be changed by hand
([mesh.md](mesh.md#every-zone-against-its-cad-volume)). The
report lists the swept solids under `swept_cells`. The side a tube wall is swept
from is meshed with edges a little shorter along the axis, so that the
other side, which carries the same triangles on another radius, is not
squeezed alone (`start_edges` in `scaffold.build.swept_surfaces`). A tube
through a swept plate stands on the strips of the plate's hole; its cells
there are bricks with faces square to their neighbours, also where a
strip is much narrower than its row is high. The fluid inside the tube
pays for a swept plate with a few more steep cells where the tube passes
through it (120 of 445,000 on the heat exchanger, about 20 without the
sweep), so sweep a
tube sheet for the cells in the sheet, not for those in the tubes. The corners of the cells on walls and
contacts lie on the exact CAD faces
([mesh.md](mesh.md#step-files)). The surface mesh that all bodies share is
described in
[research/assembly-surface-mesh.md](../research/assembly-surface-mesh.md).

CAD files seldom say what a body is made of, and some hold a fluid as a
solid body. `domains.regions` in the settings sets both by name, with
`*` for any run of characters:

```json
{"domains": {"regions": [
  {"name": "tube_*", "material": "copper"},
  {"name": "water", "material": "water"},
  {"name": "coolant", "kind": "fluid"}
]}}
```

What an entry leaves out, and every region no entry names, keeps what
the file says. `settings.json` of a run lists every region with its kind
and material, ready to edit and pass back. A model with many small tubes
is large at the default sizes: the heat exchanger of the fixtures gives
777,000 cells in about ten minutes and needs 4.7 GB. For a first look
start with larger `size.min`, `size.max` and `advanced.tolerance`, as
recipe 254 does (under three minutes, 1.3 GB). `KOFL_TRACE=1` prints
every stage of a build with its seconds and the memory the process
holds.

### Block-structured mesher ([reference](block-mesher.md))

Topology (`block.template`: `channel`, `pipe_ogrid`, `elbow`,
`airfoil_cgrid`, `multi_element_airfoil`, `finned_pipe`, `triangle`,
`tetrahedron`) →
geometry (`block.set_surface` on a cylinder, torus, STL or STEP faces;
`block.set_edges` keeps or relaxes CAD edges) → edits (`block.set_count`,
`set_distribution`, `move_vertex`, `split_block`, `split_triangle`,
`split_tet`, `optimize_layout`; `block.check` any time) → `kofl mesh
topo.json out`.

The blocking editor in MurmelCraft keeps its recipes in the same file
(format 1.3): the tie of each corner, the way and must-pass points of each
edge and block names, set with `block.set_tie`, `block.set_edge_way` and
`block.set_block_name`. The grid does not read them, so they combine with
every grid and tool here; a file without them stays at its version
([reference](block-mesher.md#recipes-of-the-blocking-editor-format-13)). `block.check` checks
each tied corner against its line, line corner or wall and warns under
`ties` when one is off it; the editor snaps, casts its ray and cuts its
sections on the same wall through the shared crate
([reference](block-mesher.md#the-wall-of-the-blocking-editor)). It builds blocks the
same way `kofl` reads them: from eight corners, by pulling, sweeping or
extruding a face, by splitting a chain; new wall faces go to the patch
named as their surface and the rest to `open`, and `block.set_faces` moves
faces between patches by hand
([reference](block-mesher.md#building-blocks-in-the-blocking-editor)). It
connects blocks the same way: a bridge between two faces, a block in the
corner between two faces that share an edge, one block in a gap closed by
block edges all round, and one face welded onto another in one edit
([reference](block-mesher.md#connecting-blocks-in-the-blocking-editor)).

| Grid (`mesher.block.kind`) | What it does |
|---|---|
| `variational` (default) | TFI, then a fold-free smoother: all nodes move toward orthogonal cells, wall spacing kept, wall nodes slide on their surfaces and creases |
| `elliptic` (+ `wall_sliding`) | TFI, then Thompson–Thames–Mastin smoothing with wall orthogonality |
| `tfi` | transfinite interpolation only; an edge law with a spacing holds on every grid line between the edges that carry it |

Edge laws (`block.set_distribution`): `uniform`, `geometric` (the cell at one end), `tanh` (the cells at both ends, each as long as given; before December 2026 they came out up to 90 % longer), `growth` (a cell and a ratio at each end you want to control, an optional `largest` cell: cells grow from each end by its own ratio up to the largest cell, even between; where that cannot fill the edge the ratios are lowered, or the cells grow past the largest cell, and the report's `note` on the edge says so), `tabulated` (`fractions`: the node positions from 0 to 1, one per node, for grids taken over from other meshers).

```json
{"law": "growth", "first": 0.001, "first_ratio": 1.2, "last": 0.004, "last_ratio": 1.1, "largest": 0.02}
{"law": "tabulated", "fractions": [0, 0.05, 0.15, 0.4, 1]}
```

The topology keys `revolutions` (rotationally symmetric blocks) and
`junctions` (T-junctions) are described in the reference.

**Proposed blocks (automatic rough blocking, first step)** (requirements
BS-22 to BS-36, [design note](../research/automatic-rough-blocking.md),
[reference](mesh.md#proposed-blocks---mesher-block---plan-then---confirm)).
For a pipe-like part you do not need a template:

```sh
kofl mesh part.stl plan --mesher block --plan   # proposal: blocks.json, blocks.svg, proposal.json
kofl mesh plan/blocks.json out --confirm        # after you looked at plan/blocks.svg
```

The proposal follows the regions of `regions.propose`: every pipe region
gets a section layout carried along the pipe and broken where a bend or a
change of section starts and ends and every 30° of a bend; the wall is
tied to the STL. The layouts are the two templates (`ogrid` for round
sections, `h_block` for sections with four sharp corners) and
`cross_field`, which is found from the section itself and also covers
sections without a template (half round, quarter round, L-shape, slot).
Every layout of a region is measured on a trial grid (smallest scaled
Jacobian 0.4 good, 0.2 to 0.4 kept and flagged, below 0.2 not kept) and
the best one is recommended, a template on a near tie; with a wall
spacing asked, a layout whose tallest wall cell is more than 2 times
smaller wins whatever its quality. The picture shows
the block edges on the part and says per region what it got, what the
other layouts reached, and why. A wall spacing (`layers.first_height`) is
set on the block edges that leave a wall and holds on every grid line
between them; the proposal gives what each region reached
(`gate.wall_spacing`) and the picture says when a wall cell came out more
than 1.5 times as tall. The proposal also gives the largest skewness of
a region's trial grid as a flow solver measures it (`gate.max_skewness`),
its largest non-orthogonality (`gate.max_non_orthogonality_deg`, over
the inner faces between the centroids of the cells' volumes and over the
boundary faces from a cell's centroid to the face's, the figure
FoehnCraft's reader gives; `gate.max_boundary_non_orthogonality_deg` is
the boundary faces' share, often the larger on a coarse sector, at its
cut planes) and the largest growth from a cell to its neighbour
(`gate.max_growth`);
the picture names the skewness when it is above 0.9, where FoehnCraft's
reader warns. More cells along the sweep or the turn (a finer
`size.level`) is the usual way out.

| Step | Command or tool | What you get |
|---|---|---|
| propose | `kofl mesh part.stl plan --mesher block --plan` (`block.propose`) | `plan/blocks.svg` to look at, `blocks.json` (a topology marked "proposal, not confirmed"), `proposal.json`, `settings.json` |
| another layout | `mesher.layouts` in `plan/settings.json`, then propose again with `--settings` (or `layouts` of `block.propose`) | the region with its other layout |
| axis of a part of revolution (optional) | `mesher.axis` in the settings, a point and a direction: in the cut plane of a half model, or the axis of a whole part (or `axis` of `block.propose`) | a half model or a whole part with bumps or pockets over most of its wall (or a ball) blocked round that line |
| edit (optional) | any `block.*` tool on `plan/blocks.json` | counts, spacings, vertices; the proposal state stays |
| confirm and grid | `kofl mesh plan/blocks.json out --confirm` | the mesh; without `--confirm` the proposal is refused (BLOCK002) |
| confirm only | `block.confirm` | a confirmed copy of the topology, which `kofl mesh` grids without the flag |

An assistant proposes but does not confirm: over MCP the server asks you
before `block.confirm` or a build with `confirm` runs.

A tube that closes on itself (a ring, a coil) needs no inlet and no
outlet: with a patch map of walls only it is blocked as a pipe whose last
blocks end on its first ([recipe 180](recipes/block.md#propose-coil)).

A sector of a part of revolution (a bowl, a chamber cut between two
planes through its axis) needs no inlet and no outlet either: its two
cut faces have the role `symmetry` (`patch.propose` finds them on a bare
STL and writes them as `symmetry_1` and `symmetry_2`) and it is blocked
round its axis, the
layout of its meridional section carried from one cut face to the other
and the blocks at the axis split so that none collapses; the block at
the axis takes cells as long as the cells beside it, so `core_fraction`
is only its largest share of a side there
([recipe 187](recipes/block.md#propose-sector)). A fillet in the section
counts as a corner of the layout, on the fillet itself. So do a rounding
right beside a sharp corner, a rounded lip that turns the other way and
a wide rounding such as the torus of a re-entrant bowl; a half-round rim
is two corners. The corners are found on the first cut face and followed
round the axis. A section with a rounding also gets the layout
`cross_field_ring`, a ring of thin blocks along the wall, which keeps the
wall spacing on the roundings; with `layers.first_height` set it is the
one recommended ([recipe 190](recipes/block.md#propose-rounded-sector)).
A bowl with several tight roundings is blocked the same way, with or
without a wall spacing
([recipe 199](recipes/block.md#propose-reentrant-bowl)). A section with a
knife edge (a corner that turns by nearly half a turn at one point) is
listed as not blocked, with the reason.

A half model of a part of revolution (half a tank, half a chamber with a
bowl, half a dome under a flat head, cut by one plane through its axis)
is blocked the same way through
half a turn. Its one cut face has the role `symmetry` (`patch.propose`
finds it on a bare STL and writes it as `symmetry`). No second plane says
where the axis is, so KoflCraft finds it from the walls: the line in the
cut plane that the walls turn about. The part counts as a half model when
at least half of its walls are a surface of revolution about that line
(flat faces square to it are left out of the count; bumps and pockets on
the rest are carried along as on a sector) and the cut face lies on both
sides of the line. The report
names the axis and the share (`sector.half_model`, `sector.revolved`). A
part with one symmetry plane that is not like that is refused, and the
refusal says which of the three it lacks
([recipe 203](recipes/block.md#propose-half-model)). When it is a half
model all the same, with bumps or pockets over most of its wall, name
its axis in the settings (`mesher.axis`, a point and a direction in the
cut plane; the refusal gives the best line it found): the part is then
blocked round that line whatever its walls say
([recipe 206](recipes/block.md#propose-half-model-axis)).

A whole part of revolution (a bowl, a tank, a dome under a flat head:
no opening, no symmetry face, no hole through it) is blocked the same way
through a whole turn whose last blocks end on its first. Its walls are
all walls; KoflCraft finds the axis from them, anywhere in space, under
the same rule of half the walls, and the report says so
(`sector.whole_part`). A part that is not like that is refused as a part
without openings, and the refusal gives the share and the best line it
found; name the axis in the settings (`mesher.axis`) when it is one all
the same (deep bumps, a ball). A pocket on one side can pull the line
the walls give off the part's own axis, and the part is then not
blocked: the reason gives that line, and naming the axis blocks it. A
ring or a coil, which has a hole through it, stays a closed tube
([recipe 209](recipes/block.md#propose-whole-part)).

Sudden steps are no obstacle: a pipe that steps out into a chamber and
back into a pipe, an orifice plate or two chambers in a row are blocked
round their axis like a smooth part, whole or as a half model. Their meridional section has a re-entrant corner at each step,
and the blocks of the pipe run on across the chamber to the step on
the other side, also when the two pipes differ a little in size.

A part with an inlet and an outlet whose middle turns about one axis (a
pipe that steps out into a chamber and back, with a bend at one end or
both, or a port on the axis) is cut where its straight pipes end, at a
ring of facet corners square to the axis, before the first facet that
does not turn about the axis. The stretch between is blocked round its
axis like a whole part; the pieces beyond take the route of a pipe. The
pipe region at a cut takes the stretch's block faces there as its
section layout, and the two sides are welded into one grid: no patch is
left at the cut, and a line of block edges through it takes the larger
of the two sides' cell counts. A cut whose pipe beyond takes another
layout (one the engineer chose for that region, or the joined one did
not pass the gate) stays two patches of the role `interface`,
`cut_0_start` or `cut_0_end` on the stretch's side and `cut_N_start` or
`cut_N_end` on the side of the piece's region N, with the same number of
cells round but not the same points: a solver couples them as a
non-conformal interface. `plan/proposal.json` says under
`revolved_stretch` where the stretch was cut, about which axis, whether
each cut was joined (`join`: `conformal` or `interface`, with
`join_reason`), the joined grid's gate (`joined_gate`), how the
stretch's cells along the axis were graded (`along_axis`) and across it
(`across_axis`), and why the stretch was not blocked when it was not
([recipe 211](recipes/block.md#propose-revolved-stretch)). The stretch's
cells along the axis grow from the pipe's at each joined cut, by at
most the proposal's largest growth (1.25, or `layers.growth`) from one
cell to the next ([recipe 213](recipes/block.md#propose-graded-stretch)), and
its cells across the axis grow the same way from the thinner cells
nearer the axis, by their distance from it
([recipe 214](recipes/block.md#propose-graded-across)). The ends need
rings of facet corners square to the axis (a tessellation with no ring
there is not cut), and a piece beyond holds the inlet or the outlet, not
both.

A sector or a half of a ring, a part of revolution that does not reach
its axis, is blocked round its axis like the others. Its sections are
closed loops: one with corners gets the layouts of a sector, one without
(a round one) the O-grid of a round pipe. Only the first step differs:
`patch.propose` cannot tell the two cut faces of a ring from the ends of
a bent pipe and names them openings or box sides, and you give them the
role `symmetry`
([recipe 204](recipes/block.md#propose-ring-sector)).

Not blocked yet, and said so in the picture, the report and the result:
junctions other than a round T, chambers off the axis of the pipes, bodies in the flow, half models of a duct (flow
through a part with one symmetry plane), a half model or a whole part
whose walls are a surface of revolution for less than half when its axis
is not named, a
sector whose section has a knife edge, a
sector with several tight roundings when no wall spacing is set, STEP
input. A proposal that blocks
only part of the domain is not gridded by `--confirm`; use `--mesher auto`
for such a part. A pipe whose section changes its sharp corners along
the way other than a square that rounds off is not blocked either.

How the cross-field layout is found, and how it compares with the
templates and with a medial axis layout on ten sections: [benchmark and
pictures](../research/automatic-rough-blocking.md#step-1a-part-3-the-section-layout-from-a-cross-field-and-its-benchmark).

How a tube without openings is cut open at one section, so it can be
blocked like a pipe: [method and
benchmark](../research/automatic-rough-blocking.md#step-1a-part-4-a-closed-tube-cut-open-and-its-benchmark).

How a sector is sliced into stations round its axis and how the blocks at
the axis are split: [method and
numbers](../research/automatic-rough-blocking.md#step-1b-part-1-a-sector-of-a-part-of-revolution-blocked-round-its-axis);
how fillets are laid out and the wall ring compares with the plain
layout: [method and
numbers](../research/automatic-rough-blocking.md#step-1b-part-2-rounded-sections-of-a-sector);
how the cell sizes fit where the ring meets the axis and at its corners,
and what skewness measures: [causes and
numbers](../research/automatic-rough-blocking.md#step-1b-part-3-cell-sizes-where-the-ring-meets-the-axis-and-at-its-corners);
which roundings are corners of a section, and how they are found:
[method and
numbers](../research/automatic-rough-blocking.md#step-1b-part-5-roundings-as-corners-of-the-section);
how many cells a thin ring takes and how the cells beside it follow on:
[rules and
numbers](../research/automatic-rough-blocking.md#step-1b-part-7-cell-sizes-across-and-beside-a-thin-wall-ring);
how the axis of a half model is found and when a part counts as one:
[method and
numbers](../research/automatic-rough-blocking.md#step-1b-part-8-a-half-model-and-its-axis);
how a ring is blocked round its axis and how that compares with blocking
it as a bent pipe: [method and
benchmarks](../research/automatic-rough-blocking.md#step-1b-part-9-sectors-of-a-ring);
how an axis named by hand is checked and how exact it must be: [rules and
numbers](../research/automatic-rough-blocking.md#step-1b-part-10-the-axis-of-a-half-model-named-by-hand);
how the axis of a whole part is found in space, how it compares with the
principal axes of inertia, and what a pocket on one side does: [method
and
benchmark](../research/automatic-rough-blocking.md#step-1b-part-13-a-whole-part-of-revolution);
how the revolved stretch of a part with openings is found and cut off,
and how it compares with the route of pipes and the axis of inertia:
[method and
benchmark](../research/automatic-rough-blocking.md#step-1b-part-15-the-revolved-stretch-of-a-part-with-openings);
how the cuts are joined into one grid, and how the count of a line of
block edges through a cut compares with the count solve's: [method and
numbers](../research/automatic-rough-blocking.md#step-1b-part-16-the-conformal-join-at-the-cuts);
how the stretch's cells along the axis are graded to the pipes', and how
that compares with grading every line of the grid: [method and
benchmark](../research/automatic-rough-blocking.md#step-1b-part-17-the-stretchs-cells-along-the-axis-graded-to-the-pipes);
how its cells across the axis are graded from the inner ones, and how
that compares with cells as thin as those all the way across: [method
and
benchmark](../research/automatic-rough-blocking.md#step-1b-part-18-the-stretchs-cells-across-the-axis-graded-from-the-inner-ones);
how the gate's non-orthogonality compares with FoehnCraft's on the same
grids: [method and
benchmark](../research/automatic-rough-blocking.md#step-1b-part-19-the-gates-non-orthogonality-between-volume-centroids),
and at the boundary faces: [method and
benchmark](../research/automatic-rough-blocking.md#step-1b-part-20-the-gates-angle-at-boundary-faces);
how the ring between two steps of different radius runs from the one
step's corner to the other's, and what the line kept before did to the
angles: [method and
benchmark](../research/automatic-rough-blocking.md#step-1b-part-21-the-ring-between-two-steps-of-different-radius).

A sector's two cut faces as a periodic pair in a block topology: how the
second face gets the turned nodes of the first, and what the pair does to
the angles at the cut planes: [method and
benchmark](../research/automatic-rough-blocking.md#step-1c-part-2-periodic-pairs-in-block-grids);
the pair carried from the patch map through `--plan`: [check](../research/automatic-rough-blocking.md#step-1c-part-3-the-pair-from-the-patch-map);
the whole part from turned copies of the sector: [method and comparison](../research/automatic-rough-blocking.md#step-1c-part-4-the-whole-part-from-turned-copies).

Next steps: a faster gate where a wall spacing far below the ring's
thickness is set on a section with several roundings, the wall ring in
sweeps, a revolved
region inside a part whose ends have no ring to cut at, and a solid sector.
A passage of a vaned wheel whose two cut faces are a turned periodic pair, with an inlet, an outlet and one vane from hub to shroud, is blocked whole by `--plan` as one stack from hub to shroud: a ring round the vane and H blocks out to the inlet, the outlet and the cut faces, which keep the pair and match when turned ([the algorithm and its comparison](../research/automatic-rough-blocking.md#step-1c-part-7-the-vaned-passage-as-a-stack-the-algorithm), [how the proposal reads the passage](../research/automatic-rough-blocking.md#step-1c-part-8-the-proposal-reads-the-passage); the test part: [where it stopped before](../research/automatic-rough-blocking.md#step-1c-part-6-the-vaned-wheel-test-part-where-blocking-stops)).
`patch.propose` pairs the cut faces of such a passage by itself, so from the bare surface only the inlet and the outlet are named; `--confirm` writes the passage, or with `output.full_part` the whole wheel, and FoehnCraft solves both to the same flow ([design note part 9](../research/automatic-rough-blocking.md#step-1c-part-9-the-patch-proposal-pairs-the-passage-and-foehncraft-solves-it)). A bent duct whose turning vane joins its floor and its ceiling between ends at a whole fraction of a turn would be read the same way: the note in `next` says what was proposed, and `patch.set_role` changes it.
A cambered, staggered vane gets the layout of a vane in line with the passage turned with its nose: the ring's corners are found from the nose's direction (the wall's mean normal round the leading edge), the lines from the ring bend into the inlet, the outlet and the cut lines, and the smoother moves the two cut faces as one ([method, benchmark and camber sweep](../research/automatic-rough-blocking.md#step-1c-part-10-a-cambered-staggered-vane)). On the made-up test part a camber of 40° passes the gate and FoehnCraft gives the passage and the wheel the same flow; at 50° the gate passes, as it judges by the scaled Jacobian alone, but the cells grow by 21 from one to the next; at 60° the passage is not blocked.
A radial wheel's passage, with the hub and the shroud curved from along the axis to outward and the outlet on the rim, is blocked by the same stack: the rim, a piece of a cylinder that the vane does not stand on, is proposed as an opening, the vane's sections at the hub and at the shroud are read just inside its two rims, as a faceted curved wall lies off the curve the stack measures with, and the ring's corners stand 45° from the nose's and the tail's direction at every station ([what stopped it and the comparison](../research/automatic-rough-blocking.md#step-1c-part-11-a-radial-wheel-passage-with-a-curved-hub-and-shroud)). On the made-up test part the gate passes (16 blocks, 3,072 cells, scaled Jacobian 0.66) and FoehnCraft gave the passage and the wheel of eight the same flow (on the grid of 768 cells it had before the span got its own count).

A wheel with swept-back vanes, whose vane wraps further round the axis than one passage is wide, is cut along two curved faces that follow the vane. `patch.propose` finds them as a pair too: two faces that are not planes, have the same neighbours, do not meet and have the vane between them, the axis read from the walls of revolution they both end on, and one of them, turned by a whole fraction of a turn about that axis, lying on the other within 0.5 % of its size. They come out as `periodic_1` and `periodic_2` with the turn; only the inlet and the outlet are named by hand. The stack then reads the cut line at every station from the first cut face and lays its blocks between that line and its turned copy ([what stopped it, the rules and the sweep study](../research/automatic-rough-blocking.md#step-1c-part-12-a-swept-back-vane-between-curved-cut-faces)).

With the ring and ten H blocks the lines from the ring arrive at the cut lines along the turn, so the cells there lean by about the vane's sweep. A vane with a sharp tail that is swept back between such cut faces therefore gets a layout of its own, by itself: `ring_h_swept_tail`, 21 blocks. The ring ends at the trailing edge, a wake line runs from the edge straight to the outlet, the lines behind the tail stand square on the cut faces, and the triangle this leaves behind the tail is filled by three blocks round a centre point ([the layout, the comparison and its limits](../research/automatic-rough-blocking.md#step-1c-part-14-a-layout-for-a-swept-tail)). The proposal names the layout it took and the others the passage can have under `alternatives`; to see another, choose it by name:

```sh
echo '{"mesher": {"layouts": {"0": "ring_h"}}}' > layout.json
kofl mesh part.stl plan --mesher block --plan --settings layout.json
```

A layout the passage cannot have (a round tail, too little sweep) is refused with the reason and the layout the passage gets by itself, and a chosen layout that does not pass the gate is refused with the gate's number. On the made-up radial passage with the vane swept back by 45° the gate passes (21 blocks, 3,047 cells, scaled Jacobian 0.47, faces leaning at most 37.1°; the ring and ten H blocks: 0.43 and 54.0°), the two cut faces match node for node when turned, and `--confirm` writes the passage and the wheel of eight. The gate is good from 15° to 55° of sweep (0.47 to 0.70), where the ring and ten H blocks are flagged from 50° on; below 15° the passage keeps the ring and ten H blocks, and at 60° the cut faces are not paired on this part, because one of them runs into the rim without an edge. Not done yet: the flow of the passage and of the wheel was not compared in FoehnCraft for this part, a layout for a strongly swept vane with a round or cut-off tail, and a passage whose inlet reaches the axis.

Ahead of a strongly swept nose the same trouble shows turned round: the lines from the ring to feet at the same place along both cut faces run nearly along the vane, and from about 55° the first grid folds beside the nose. A passage whose cut faces lean by 40° or more at the nose, with a sharp swept tail behind and room ahead of the nose, therefore gets the layout `ring_h_swept_nose_tail` by itself, 40 blocks: the tail's layout behind the nose, and ahead of it the nose's line square on both cut faces, a cross line further up the passage where the cut faces lean less, and between the two a triangle of three blocks round a centre point and a row of blocks set off by one ([the layout, the comparison and its limits](../research/automatic-rough-blocking.md#step-1c-part-15-a-layout-for-a-swept-nose)). On a second made-up radial passage, whose vane has a round nose and whose cut faces are planes at the inlet, the gate is good with the nose swept back by 55°, 60°, 65° and 70° (scaled Jacobian 0.45, 0.42, 0.46 and 0.45 in 4 to 9 s; with the layout of a swept tail it is flagged at 55° and the grid is still folded after a minute from 60° on), and with wall layers of a first height of 0.08 too (0.53, 0.50, 0.45 and 0.42). Below 40° the passage keeps the layout of a swept tail, which does as well there with 21 blocks. Not done yet: a nose ahead of a round or cut-off tail (the layout carries that of a swept tail), a vane that runs into the hub or the shroud through a fillet, and the flow on these grids in FoehnCraft.

From hub to shroud a passage gets at least as many cells as it has from cut face to cut face past the vane (the two gaps and twice the ring), whatever its height beside the vane's length: 10 to 15 on the four test passages at the default level, where the cell size from the vane's perimeter alone gave 2 to 6. A wall spacing asked with `layers.first_height` (and `layers.growth`, 1.25 without) gives a passage wall layers on the vane, the hub and the shroud: the ring round the vane takes as many cells as grow from the first height through its thickness, the lines that leave the ring go on from its last cell up to the even size, and the edges from hub to shroud grow from the first height at both ends ([rules, comparison and numbers](../research/automatic-rough-blocking.md#step-1c-part-13-cells-from-hub-to-shroud-and-wall-layers-in-a-passage)). The proposal's region says what it got: `cells` (`span`, `across_ring`, `around_vane`, `cut_to_cut`) and `gate.wall_spacing` (`asked`, and the `median` and `largest` height of the trial grid's wall cells).

```sh
echo '{"layers": {"first_height": 0.04}}' > layers.json
kofl mesh passage.stl plan --mesher block --plan --settings layers.json
kofl mesh plan/blocks.json mesh --confirm
```

On the made-up radial passage a first height of 0.04 gives 24,640 cells (20 from hub to shroud, 5 across the ring), gate good with a scaled Jacobian of 0.59, wall cells 0.032 at the median and 0.046 at the tallest; the straight and the cambered vane with 0.03 are good too (0.81 and 0.51). The passage with the vane swept back by 45° is good with a first height of 0.08 too (24,384 cells, scaled Jacobian 0.51) since its tail has the layout of a swept tail; with the ring and ten H blocks it was flagged (0.34). What does not work yet: the vane's layers have to fit in the ring (5 % of the chord), so a first height above the ring's even cell gives layers on hub and shroud only; the cells along the vane do not start smaller beside thin layers; and the gate of a passage with layers takes 2 to 40 s (the swept one longest), as its trial grid has 10,000 to 30,000 cells.

### 2D mesher ([reference](mesh.md#2d-parts))

For a part that is one section pushed straight through a thickness.
`kofl mesh` finds that out itself for a STEP file of one body or an STL
without names, takes the 2D route when the part is thinner than its
section is wide, and says so; `--dimension 2d` and `--dimension 3d`
decide by hand. A STEP file gives the lines and arcs of the outline
exactly; in an STL arcs are found again in the facets. A drawing without
thickness (flat triangles, one flat face of a STEP file) is meshed the
same way, one largest cell thick or `mesh2d.extrude.thickness`.

1. **Names.** Open ends become `inlet` (the narrowest) and `outlet`, the
   rest of the outline `walls`, holes `tube`, `vane_1` … or `body`. The
   mesh is built with them at once; `kofl section propose` writes them as
   a section file with a picture, `kofl section set` renames, sets roles,
   joins, splits, picks single edges and marks bodies as moving.
2. **Sizes** come from the level, the curvature of the walls, the gaps
   between them and your zones (`mesh2d.zones`: box, circle, line, wake).
3. **Layers of quads** grow from every wall: count, first height and
   growth from `layers`, per wall from `mesh2d.walls`, or the first height
   from a y+ with speed and fluid (`mesh2d.y_plus`). In a narrow gap all
   layers are kept and squeezed evenly, and the report says where; a sharp
   corner that points into the flow gets a fan; at an open end the stack
   ends on that edge, and where a symmetry line runs on along the wall it
   ends square with its side to the triangles.
4. **Triangles** fill the rest from the layers inwards (frontal Delaunay),
   then they are smoothed. With `--cells quads` (`mesh2d.cells`) the rest
   is meshed with quads **in blocks** instead: the centre lines of what the
   layers leave are found, blocks are laid along them and joined to the
   layers node to node, every cell is split once, and the inside is
   smoothed without folding a cell. The blocks are tried stretch by
   stretch: blocks laid with folded cells are untangled first and stay when
   they come out good, and a stretch that cannot be made or leaves a cell
   below 0.2 is taken out. Its place gets **free quads** (triangles at
   twice the size joined in pairs and split) between the blocks that stay,
   and the report lists every such place with the reason, where it is and
   its share of the area (`quads.free_quads`); `mesh.svg` shows them in
   orange. Only when no block can be kept does the whole inside get free
   quads (`quads.backup`). `"mesh2d": {"quads": "free"}` asks for free
   quads at once. The layers come out as asked either way (an odd count
   gets one layer more at the same first height and thickness, and the
   report says so); the report names the method, counts the blocks and the
   inner nodes where not four cells meet beside the fewest possible.
   **To look at the blocks first**, add `--plan`: the folder then gets the
   picture `blocks.svg`, the file `blocks.json`, `section.json` and
   `settings.json`, and no mesh; `kofl mesh` with that `settings.json`
   meshes exactly the blocks shown.
5. **Extrude.** One layer of cells with symmetry planes `front` and `back`,
   or `mesh2d.extrude` with several layers and walls at the two sides.

The bundle has `foehncraft.vtkhdf`, `report.json` (quality of every cell
kind against the limits 0.4 and 0.2, smallest triangle angle,
non-orthogonality, skewness, squeezed places), `section.json`, `mesh.svg`,
`settings.json` and `mesh-evidence.json`; a mesh of blocks also has
`blocks.svg` and `blocks.json`, the blocks as a picture and as a file. A
folded cell is never written. The blocks of a mesh of quads are laid by
the tool, and `--plan` shows them before a mesh is made. `mesh2d.layout`
picks between two layouts, and `kofl section set-blocks PLAN/blocks.json
NEW_PLAN --cells 12=20x8` sets the cells of a single block by its number in
the picture, `--move 17=2,-1` moves a corner by a distance, `--split
12=across` cuts a block in two (`--split-row` its whole row) and `--delete 14` gives its place to free
quads; `kofl mesh NEW_PLAN/blocks.json OUT` meshes the changed blocks.
MurmelCraft makes the same changes with the mouse: Prepare ▸ Open
blocking… on `PLAN/blocks.json`, then drag a corner, set the cells in the
panel or right-click a block to split or delete it, and save. Moving
bodies and the combined mode are not built yet.

### Patch and BC tools ([reference](tools.md))

`patch.init`, `patch.detect_ports`, `patch.propose`,
`patch.select_plane/box/normal`, `patch.grow`, `patch.split/merge/rename`,
`patch.set_role`, `patch.list`; `bc.skeleton` writes a FoehnCraft case
with one boundary section per patch. `patch.propose` gives a role to
walls and to the cut faces of a sector or a half model (symmetry); openings and
planes on the bounding box wait for yours; `regions.propose` shows where sweeps
and blocks fit. `patch.set_role` with the role `periodic` and a `partner`
makes two patches a periodic pair, with the motion between them found from
two planes or given; the map checks that the pair repeats under it, and
`bc.skeleton` writes the pair with the keys FoehnCraft reads (a
translation, or a turn as `rotation_origin`, `rotation_axis`,
`rotation_angle`). `kofl mesh --mesher block --plan` carries a pair of the map
into the proposed blocks; the other meshers of a surface refuse periodic
patches ([periodic pairs](m2-stl.md#periodic-pairs)); a block topology carries a pair (`periodic` on its two patches, version
1.1) and its grid matches the two sides node for node, checked in the
written mesh as FoehnCraft pairs it ([block
pairs](block-mesher.md#periodic-pairs)).

### Heal tools ([mesh.md](mesh.md#broken-surfaces))

`heal.check` lists everything that is wrong with a surface, with place,
number and the repairs to choose from; `heal.repair` writes a repaired
copy: `safe` (points joined, duplicates out, wound outward), `all` (also
fins and small loose pieces out, holes filled, crossings cut), or one
repair for chosen `items`. `kofl heal` is the short form of both. They
come before every other tool, because the patch, line and proposal tools
take a closed surface only. The chain for a broken file: `kofl heal
part.stl healed.vtkhdf --all`, then `patch.propose` or MurmelCraft for
the roles, then `kofl mesh`. They read an STL or a surface file; a STEP
file is not checked by them.

### Feature line tools ([reference](feature-lines.md))

`edge.detect` finds the lines, `edge.propose` marks each keep or relax
for the cell size of the mesh and lists the small features, `edge.list`
and `feature.small` show them, `edge.set` and `feature.small` with
`relax` change them by hand; `feature.small` with `resolve` and
`cell_size` gives a thin gap or wall a cell size of your choice. All of
it is stored in the surface file (format 1.1), which MurmelCraft opens
and `kofl mesh` follows without a setting, including the file's smallest
gap cell, its zones with smaller cells and the cell sizes set by hand. Each run leaves a run report
(`foehncraft.report.toml` beside the mesh, `OUT.report.toml` when it
fails) that names every small feature and line by number with what the
mesh did there ([mesh.md](mesh.md#the-run-report)).

### Porous structure tools ([reference](porous.md))

`porous.new` writes a starter file (`tpms` or `honeycomb`), `porous.inspect`
checks it and lists each zone (for honeycombs with the closed-form open
frontal area, hydraulic diameter and geometric surface area), and
`porous.cell` writes a zone's periodic unit cell as a closed STL with a
report (solid fraction, wetted area, hydraulic diameter, a sheet's
measured wall, a honeycomb's measured numbers beside the closed forms).
`porous.house` puts a structure into a housing (STL in mm unless said, or
STEP): it says whether the file is the metal or the space inside it, makes
its openings ports and adds the usual join (fillet and ramp, or a skin for
honeycombs). `porous.body` writes housing and structure as one closed
solid with a report: separate parts, trapped pockets, which ports each
passage reaches, whether two fluids meet. The solid is an STL to print or
to look at; `kofl mesh` does not mesh both sides of it yet.
`porous.grade` makes the walls and cells change across the part: profiles
along x, y, z and the distance from an axis, formulas with distances to
the housing, a port or a datum, whole cells round an axis, and a blend
from one TPMS type to another; `porous.inspect` then says what the
thinnest wall and the smallest cell are, and where.

### Moving meshes ([reference](motion-bundle.md))

`kofl motion build CONFIG.json BUNDLE` with `case: stl` (an STL, its
patches, `kofl mesh` settings, the bodies: KoflCraft plans the epochs),
`case: mesh` (your own mesh files) or the generated `cylinder_piston` and
`valve_in_pipe`, whose valve can close for a part of the cycle (`closed`;
the other cases cannot close a gap yet). `kofl motion check BUNDLE` replays it; `kofl motion
transfer OLD NEW OUT` writes the exact hand-over between any two meshes of
one domain.

## Combination matrices

**yes**: works and is tested. **limited**: works with the limit in the
note. **no**: refused or not built. **?**: not refused, but not tested
(try it; the validation decides). **–**: does not apply.

### Options against the mesher

| Option | Polyhedral median dual | Polyhedral Voronoi | Polyhedral hex core | Auto | Block topology | Note |
|---|:-:|:-:|:-:|:-:|:-:|---|
| prism wall layers | yes | yes | yes | yes | limited | auto: one stack for all; block: wall spacing of the topology |
| level, min/max size | yes | yes | yes | yes | no | block: `block.set_count` |
| local sizes (`grading.*`) | yes | ? | ? | limited | no | auto: in the polyhedral part |
| shells | yes | limited | ? | no | no | Voronoi cuts finished (convex) cells; not with `yield_on`; opening layers are left off |
| `layers.none_on` | yes | no | ? | no | – | planar patches only |
| `layers.yield_on` | yes | no | no | no | – | not with shells, zones; opening layers are left off |
| symmetry planes, several openings | yes | limited | no | limited | yes | opening layers need the median dual, the hex core leaves them off; auto: no symmetry plane behind a cut |
| rotor/stator `zones` | limited | no | no | no | no | one rotor; no `yield_on`; opening layers are left off |
| several regions (`domains`) | limited | no | no | no | – | contacts by hand as planes or surfaces of revolution; not with `zones`, shells, `yield_on`; opening layers are left off; block: zones of the topology |
| bare STL + `patch.*` maps | yes | yes | yes | yes | limited | block: STL walls via `block.set_surface`, or the blocks proposed from the STL (`--mesher block --plan`, pipes only) |
| MurmelCraft surface file | yes | yes | yes | yes | limited | block: as a wall surface, or as the part of a proposal |
| prepared surface file (kept feature lines) | yes | ? | ? | ? | no | auto: in the polyhedral part, untested; block: uses `block.set_edges` |
| `advanced.merge_cells_above` | yes | no | ? | ? | – | Voronoi refuses it; auto: in the polyhedral part, untested |
| STEP geometry | yes | ? | ? | ? | yes | polyhedral: wall on the exact faces, patches snapped to whole CAD faces; Voronoi, hex core and auto share that wall but are untested; sweeps of auto follow the start mesh |
| ParaView / Gmsh output | yes | yes | yes | yes | yes | Gmsh writes polyhedra as pyramids and tetrahedra |
| meshes of a motion bundle | yes | ? | ? | ? | yes | `case: mesh` takes any cells; `case: stl` uses your `kofl mesh` settings |

Inside one mesh the meshers mix only through auto (hexahedra and
polyhedra). A block mesh and a polyhedral mesh cannot be joined yet.

### Options against the 2D mesher

| Option | 2D mesher | Note |
|---|:-:|---|
| quad wall layers (`layers.count`, `first_height`, `growth`) | yes | per wall with `mesh2d.walls`, from a y+ with `mesh2d.y_plus` |
| level, min/max size | yes | |
| local sizes | limited | `mesh2d.zones` (box, circle, line, wake); `grading.*` and `size.sources` are refused |
| `layers.none_on` | yes | any boundary by name |
| `layers.yield_on`, `layers.openings` | no | refused; layers end on an open edge by themselves |
| shells, rotor/stator `zones`, `domains` | no | refused; one fluid region |
| quads only (`--cells quads`, `mesh2d.cells`) | yes | blocks in the inside, free quads only in the places where a block fails (the report lists them with the reason and the share of the area), hexahedra only; an even count of layers (an odd one gets one more) |
| free quads in place of blocks (`mesh2d.quads: free`) | yes | settings key only; `blocks` is the default and is written into `settings.json` |
| the blocks before a mesh is made (`--plan` with `--cells quads`) | yes | writes `blocks.svg`, `blocks.json`, `section.json` and `settings.json`, no mesh; refused with triangles and with `mesh2d.quads: free`, which have no blocks |
| single blocks changed by hand: cells set, corners moved, blocks split and deleted (`kofl section set-blocks`, then `kofl mesh PLAN/blocks.json OUT`) | yes | quads only, on the blocks of either layout; takes the sizes and layers of the `settings.json` beside the file; other sizes keep the blocks, the cells set and the corners moved by hand; a deleted block gets free quads |
| `--mesher`, `--confirm`, `--patches` | no | refused: names live in the section file (`kofl section set`) |
| STEP geometry | yes | exact lines and arcs; one body |
| bare STL | yes | arcs recognised in the facets, deviation in the report |
| STL with named solids, a patch map beside the file, MurmelCraft surface file | limited | goes to the 3D meshers unless `--dimension 2d`; the names are then proposed anew |
| symmetry role on an edge of the section | yes | no layers on it; the layers of its neighbours end on it |
| front and back: symmetry or walls | yes | `mesh2d.extrude.sides`; periodic is not built |
| several layers over the thickness, graded to the sides | yes | `mesh2d.extrude.layers`, `first_height` with `sides: walls` |
| ParaView / Gmsh output, `--handoff vtu` | yes | |
| `kofl --check mesh` | yes | the cell count is exact (the section is meshed for it) |
| meshes of a motion bundle | ? | `case: mesh` takes any cells; untested |

### Block features against the grid algorithm

| Feature | TFI | Elliptic | Elliptic + wall sliding | Variational (default) | Note |
|---|:-:|:-:|:-:|:-:|---|
| walls on cylinders, tori | yes | yes | yes | yes | sliding in elliptic + sliding and variational |
| walls on an STL | yes | yes | limited | yes | elliptic does not slide on STL walls |
| walls on STEP faces | yes | ? | ? | yes | exact trimmed faces; creases followed |
| keep / relax CAD edges | limited | limited | limited | yes | nodes slide along kept edges only in variational |
| triangle, tet and block splits | yes | yes | yes | yes | topology edits before any grid |
| T-junctions | yes | no | no | ? | most block edits refuse T-junctions |
| several zones (contacts keep their shape) | yes | yes | yes | yes | elliptic leaves contact nodes where TFI put them; variational slides them along the contact and treats solid/fluid contacts as walls of the fluid |
| rotationally symmetric blocks | yes | no | no | yes | no triangle or tet split inside them |
| layout optimiser | yes | yes | yes | yes | 2D-extruded topologies; in 3D it tries splits only |

## Typical chains

| Goal | Chain |
|---|---|
| bare STL to a FoehnCraft case | `patch.detect_ports` (or `patch.propose` + `patch.set_role`) → `kofl mesh --patches` → `bc.skeleton` → FoehnCraft |
| difficult surface to a mesh | `edge.propose` → `edge.list` / `feature.small` → `edge.set` → `kofl mesh prepared.vtkhdf` |
| refine where it matters | `kofl mesh` → `grading.add` → `shell.add` → `kofl mesh --settings` |
| hexahedra in the pipes | (`regions.propose`) → `kofl mesh --plan` → edit `mesher.regions` → `kofl mesh --settings` |
| block mesh from a template | `block.template` → `block.set_count` / `set_distribution` → `block.optimize_layout` or splits → `kofl mesh topo.json` |
| block mesh of a sector or a half of a part of revolution from its bare STL | `patch.propose` → `patch.set_role` (flat ends) → `kofl mesh part.stl plan --mesher block --plan` → look at `plan/blocks.svg` → `kofl mesh plan/blocks.json out --confirm` |
| block mesh of a pipe from its STL | `kofl mesh part.stl plan --mesher block --plan` → look at `plan/blocks.svg` (→ `mesher.layouts`, `block.*` edits) → `kofl mesh plan/blocks.json out --confirm` |
| 2D mesh of a thin part | `kofl mesh part.step out` → look at `out/mesh.svg` → edit `out/settings.json` (`mesh2d`) → `kofl mesh part.step out2 --settings` |
| 2D mesh of quads only | `kofl mesh part.step out --cells quads` → `quads.method`, `quads.blocks`, `quads.free_quads` (the places with free quads in a block mesh), `quads.backup`, `quads.irregular_nodes` and `quality` in `out/report.json`, `out/mesh.svg` (free quads in orange) |
| 2D blocks looked at before the mesh | `kofl mesh part.step plan --cells quads --plan` → look at `plan/blocks.svg` (→ edit `plan/settings.json`, `--plan` again into a new folder) → `kofl mesh part.step out --settings plan/settings.json` |
| 2D mesh with single blocks changed by hand (cells, corners, split, delete) | `kofl mesh part.step plan --cells quads --plan` → look at `plan/blocks.svg` → `kofl section set-blocks plan/blocks.json plan2 --cells 12=20x8 --move 17=2,-1` → look at `plan2/blocks.svg` → `kofl mesh plan2/blocks.json out`; or with the mouse: open `plan/blocks.json` in MurmelCraft, change it, save, `kofl mesh plan/blocks.json out` |
| 2D mesh with your names and moving bodies | `kofl section propose part.step part.section.json` → look at `part.section.svg` → `kofl section set` (`--rename`, `--role`, `--moving`, `--pick`) → `kofl mesh named.section.json out` |
| polyhedral mesh of a CAD part | `patch.propose` on the `.step` → `patch.set_role` → `kofl mesh part.step out` |
| flow inside a CAD part drawn as metal | `flow.propose` → edit names, roles, ducts in the `.flow.toml` → `flow.check` → `kofl mesh part.flow.toml out` → `bc.skeleton` (`surface` is the `.flow.toml`) → FoehnCraft |
| flow of one or more fluids in a CAD assembly | `flow.propose` (`parts`, `gaps`) → decide the gaps, name the spaces → `flow.check` → `mesh.build` with `space` for each fluid → `bc.skeleton` with the same `space` |
| block mesh on CAD | `step.inspect` → `block.set_surface` (kind `step`) → `block.check` → `block.set_edges` → `kofl mesh` |
| rotating machine | STL split at the rotor zone ends → `zones` in settings → `kofl mesh` (`internal` or `patches`) |
| fluids and solids in one polyhedral mesh (CHT) | STL of the outer hull, split where the contacts meet it → `domains` in settings (regions by a point, contacts as planes or surfaces of revolution) → `kofl mesh` → FoehnCraft regions by zone name |
| mesh a STEP assembly of solids and fluids | `domain.bodies` → read `summary`, `contacts`, `spaces`, `problems` → fix the CAD where bodies run into each other or a fluid has no cap → `domain.propose` → read the rows (kind, material, mesher, reason) and `notes` → call it again with `regions` for the rows to change → save `settings` of the answer → `kofl mesh part.step out --settings regions.json` → read `domains` in report.json (zones, contacts) |
| porous unit cell to look at or print | `porous.new` → edit the file → `porous.inspect` → `porous.cell` (STL + report) |
| walls thicker at the hot side, cells smaller to the outlet | `porous.grade` → `porous.inspect` (walls and cells with their places) → `porous.body` |
| porous core inside a housing, as one part to print | `porous.new` → `porous.house` → check kind and ports → `porous.body` (STL + report) |
| fluids and solids in one block mesh (CHT) | topology with several `domain`s → `block.set_zone` for each → `block.check` → `kofl mesh topo.json out` → FoehnCraft regions by zone name |
| moving body | STL + patches + settings that mesh → `kofl --check motion build` → `kofl motion build` → `kofl motion check` → FoehnCraft |

## What does not combine yet

| Combination | Status | Way around today |
|---|---|---|
| block region joined to a polyhedral region | decided, not built | auto for pipe-like parts |
| proposed blocks (`--mesher block --plan`) for junctions other than a round T, chambers off the pipes' axis, bodies in the flow, half models of a duct with a symmetry plane, revolved regions inside a part whose ends have no ring of corners square to the axis, periodic parts, solids, STEP input | in work (BS-22 to BS-36): pipe regions and revolved stretches are blocked, the rest is listed as not blocked with the reason | auto for parts with pipes and chambers; `block.template` and the `block.*` tools; add the missing blocks by hand and `block.confirm` with `incomplete` |
| proposal settings with mesh keys (`size.min`, `output`, `--gmsh`, …); `--confirm` on an incomplete proposal | refused, naming where the key belongs | pass the mesh keys when gridding; `--mesher auto` for the whole part |
| one periodic sector of a repeating part (patch role `periodic`) | pair the two cut faces with `patch.set_role` (role `periodic`, `partner`), then `kofl mesh PART PLAN --mesher block --plan` and `kofl mesh PLAN/blocks.json MESH --confirm`: the blocks keep the pair and the mesh matches node for node across it (BS-26, FC-13); `"output": {"full_part": true}` in the settings writes the whole part as turned copies of the sector instead; the other meshers refuse periodic patches; FoehnCraft pairs translated and turned pairs (a turn for steady laminar flow so far, and not in a sector that reaches its axis: write the whole part there) | mesh the whole part of revolution round its axis; mesh the sector with the role `symmetry` on its cut faces |
| the bodies of a STEP assembly as regions, with their contacts found from the bodies | `kofl mesh part.step out` (two or more solids, or one solid with caps): solids and closed spaces are the zones, contacts shared, on planes, cylinders, cones and spheres; contacts on tori and free-form faces are not joined; `domains.regions` sets kind and material by name, a region cannot be renamed; not with `domains.contacts`, `zones`, shells, `yield_on`, opening layers, Voronoi or hex core, auto | `domain.bodies` first; `domains` with the outer hull as STL for what the bodies do not give |
| the bodies of an STL assembly as regions | not built | `domains` with the outer hull as STL and the contacts given as planes and surfaces of revolution, or a block topology with several zones ([zones and materials](block-mesher.md#zones-and-materials)) |
| `domains` with `zones`, shells, `yield_on`, opening layers, Voronoi or hex core, auto; flat contacts that touch each other; contacts of another shape | refused (opening layers are left off) | median dual; planes that do not meet, surfaces of revolution |
| layers where two fluids touch | not built | none |
| auto with shells, zones, `none_on`, `yield_on`, Voronoi or hex core | refused | the polyhedral mesher |
| `advanced.merge_cells_above` with the Voronoi core | refused | the median dual core |
| shells + `yield_on` | refused | drop one |
| opening layers + shells, `yield_on`, zones or `hex_core` | opening layers are a default and left off, with a note; refused at once when `layers.openings` is set | leave `layers.openings` out |
| `voronoi` + symmetry planes, `none_on` or several openings | refused at once, with the patches | `median_dual` or `hex_core` |
| layers on a shell; two touching shells; a shell over an opening | not built | separate, non-touching shells |
| more than one rotor; zones with Voronoi or hex core | refused | one rotor, median dual |
| elliptic grid with T-junctions or revolutions | refused | TFI or variational |
| marks by hand with `advanced.feature_lines` on a plain STL; `kofl mesh` writing the prepared file itself | not built | `edge.propose` writes the file, `kofl mesh` reads it |
| STEP faces the tessellator refuses; open STEP shells; keep/relax lists for STEP edges in `kofl mesh` | refused with the face number / not built | heal the CAD; the sharp-edge rules choose by themselves |
| porous structure meshed with its fluids | the solid in its housing is built (`porous.body`), the mesh is not | `porous.cell` for a periodic cell; mesh it as a closed STL |
| curved far-field opening (dome) with opening layers | fails at the dome rim | `layers.openings.count: 0` |
| a flow space with an opening that is not flat (a port in a round wall) | refused with the reason; opening layers on it often fail | a duct in front of it: `extend_mm`, about as long as it is wide |
| the flow space of an STL, or together with the metal round it in one mesh | not built | STEP; one fluid a mesh |
| parts of an assembly that run into each other, or that poke out through an opening | refused with the parts and the place | leave the part out (`--part` for the others), or mend the CAD file |
| parts that touch on a torus or a free-form surface; a gap between other surfaces than parallel planes or cylinders | not cut or closed there; the leak is shown | a small change in the CAD file; an opening with the role `wall` |
| long thin rectangular cuts in auto | fails | that region `polyhedral` in `mesher.regions` |
| 2D, quads only: adding a block, and the spacing along an edge | decided (PL-22, PL-23), not built; built: cells, corners, split and delete of single blocks (`kofl section set-blocks`, or with the mouse in MurmelCraft), and two layouts of the blocks shown before a mesh is made (`--plan`) and picked with `mesh2d.layout` (PL-19, PL-22) | look at `blocks.svg`; sizes, layers and zones in `settings.json` move the blocks; `mesh2d.quads: free` when the blocks give a worse mesh than free quads; for a classic shape a block template |
| 2D, quads only: blocks in a rounded end of a region, in a place the layout leaves without a block, and where layers end with their side open to the inside | free quads in that place (the first two) or in the whole part (the third); the report says which and why | read `quads.free_quads` and `quads.backup`; for a rounded end pick the cross field (`mesh2d.layout: cross_field`), which lays blocks there and an O-grid in a section without a corner (an ellipse, a slot with two round ends; a disc gets it without a setting); a finer level can close a place (a three-element wing is meshed in blocks alone at half the cell size) |
| 2D: moving bodies (move, turn, reshape), triangle and block regions in one mesh | decided (PL-16, PL-25 to PL-33), not built | mesh each position anew |
| 2D, quads only: an odd count of wall layers | one layer more is built, same first height and thickness | ask for an even count |
| 2D: two stacks at a sharp tip instead of a fan; a periodic pair of front and back or of two edges; several materials; DXF files and point lists | not built | the fan; symmetry or walls |
| 2D mesher with `--patches`, `--mesher`, `--confirm`, shells, zones, `domains`, `grading.*`; `--plan` without blocks (triangles, `mesh2d.quads: free`) | refused by name | names with `kofl section set`, local sizes with `mesh2d.zones`; `--dimension 3d` for the 3D meshers |
| 2D: names of an STL with named solids or of a MurmelCraft surface file | not carried over (proposed anew with `--dimension 2d`) | `kofl section set` |

## Command card

```sh
# mesh
kofl mesh GEOMETRY OUT [--level coarse|medium|fine] [--mesher polyhedral|auto|block]
    [--settings S.json] [--patches P.json] [--plan] [--min-size X] [--max-size X]
    [--handoff vtkhdf|vtu] [--paraview] [--gmsh] [--dimension 2d|3d] [--cells triangles|quads]
kofl --check mesh GEOMETRY OUT

# 2D parts (a thin part is found by itself)
kofl mesh PART.step|.stl OUT [--dimension 2d|3d] [--level L] [--settings S.json]
kofl mesh PART.step|.stl OUT --cells quads                                  # quads only
kofl mesh PART.step|.stl PLAN --cells quads --plan                          # the blocks only: PLAN/blocks.svg, no mesh
kofl mesh PART.step|.stl OUT --settings PLAN/settings.json                  # mesh the blocks shown
kofl section propose PART.step|.stl NEW.section.json [--units mm|cm|m|in]    # + NEW.section.svg
kofl section set-blocks PLAN/blocks.json NEW_PLAN [--cells NUMBER=ALONGxACROSS] [--move NUMBER=X,Y] [--split|--split-row NUMBER=across|along] [--delete NUMBER]   # single 2D blocks
kofl section set IN.section.json NEW.section.json [--rename OLD=NEW] [--role NAME=ROLE]
    [--moving NAME] [--fixed NAME] [--join NEW=A,B] [--split NAME] [--pick NAME=X,Y]
kofl mesh NEW.section.json OUT

# settings helpers                        # patches
kofl call grading.add  --input in.json    kofl call patch.detect_ports --input in.json
kofl call grading.list --input in.json    kofl call patch.propose      --input in.json
kofl call shell.add    --input in.json    kofl call patch.set_role     --input in.json
kofl call shell.list   --input in.json    kofl call bc.skeleton        --input in.json
                                          kofl call regions.propose    --input in.json
# block
kofl call block.template --input t.json   kofl call block.check --input c.json
kofl call block.set_count | block.set_distribution | block.move_vertex | block.split_block --input in.json
kofl call block.set_patch | block.set_zone --input in.json
kofl call block.split_triangle | block.split_tet | block.optimize_layout --input in.json
kofl call step.inspect | block.set_surface | block.set_edges --input in.json
kofl mesh topo.json OUT
kofl mesh PART.stl PLAN --mesher block --plan      # proposed blocks: look at PLAN/blocks.svg
kofl mesh PLAN/blocks.json OUT --confirm           # confirm and grid (or: kofl call block.confirm)

# the flow space of a CAD part
kofl flow find PART.step [--part NAME]... [--edge N | --face N] [--near X,Y,Z]
kofl flow propose PART.step PART.flow.toml [--part NAME]... [--resolution coarse|normal|fine]
                  [--gaps ask|close|keep] [--gap-limit X]     # between parts, X in metres
                  [--solids]                                  # all solids meshed with the fluid
kofl flow check PART.flow.toml             kofl mesh PART.flow.toml OUT [--space NAME]

# porous structures
kofl porous new tpms|honeycomb FILE.toml   kofl porous inspect FILE.toml
kofl porous cell FILE.toml CELL.stl [--zone N] [--cells 2|2,2,1] [--resolution 32] [--length X] [--report R.toml]
kofl porous house FILE.toml HOUSING.stl|.step HOUSED.toml [--units mm|cm|m|in] [--kind solid|flow] [--wall X]
kofl porous grade FILE.toml GRADED.toml [--wall z=0..30:2..1] [--cell x=0..60:1..0.6:smooth] [--around N] [--blend TYPE:x=10..20]
kofl porous body HOUSED.toml SOLID.stl [--zone N] [--resolution N] [--report R.toml]

# motion
kofl motion build CONFIG.json BUNDLE      kofl motion check BUNDLE
kofl motion transfer OLD.vtkhdf NEW.vtkhdf OUT [--back]

# discover
kofl commands        # every tool with its schema
kofl mcp             # the same tools for an assistant
```
