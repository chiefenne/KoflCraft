# `kofl mesh`: one command for every mesh

New here? The [quick start](quickstart.md) explains a first mesh step by step.

`kofl mesh` builds a mesh from a geometry file. How it meshes is a matter of
settings, not of the command: there is one command and one settings file.

```sh
kofl mesh pipe.stl mesh                           # all automatic, level coarse
kofl mesh pipe.stl mesh-fine --level fine         # finer: medium and fine, each sqrt(2) finer
kofl mesh pipe.stl mesh-2 --settings mesh/settings.json
kofl mesh pipe.stl mesh-hex --mesher auto         # hexahedra where a sweep fits, polyhedra in the rest
kofl mesh pipe.stl plan --plan                    # only the plan of auto: which region gets hexahedra
kofl mesh elbow.json mesh-block                   # a block topology: the block grid
kofl mesh pipe.stl blocks --mesher block --plan   # proposes the blocks of a pipe-like part, no mesh
kofl mesh blocks/blocks.json mesh-b --confirm     # you looked at blocks/blocks.svg: confirm and grid
kofl mesh plate.step mesh-2d                      # a thin part: meshed in 2D by itself (2D parts, below)
kofl --check mesh pipe.stl mesh                   # the estimate only: cells, memory, files
```

The output directory holds what a solver needs:

| File | What it is |
| --- | --- |
| `foehncraft.vtkhdf` | the mesh for FoehnCraft (`--handoff vtu` writes `foehncraft.vtu` instead) |
| `report.json` | sizes, cell counts, layer thicknesses, volume and patch areas against the STL |
| `mesh-evidence.json` | the validation: closed cells, matching faces, no inverted face, no tangled cell (two faces of a cell passing through each other), digests of every file |
| `settings.json` | the settings of this mesh with every choice written out |
| `foehncraft.report.toml` | the run report for people and MurmelCraft ([below](#the-run-report)): per small feature what was done, the cells and the worst faces near it, poor places away from every feature, whether the wall follows each kept line |
| `plan.svg`, `plan.json` | with `--mesher auto`: the regions and the mesher each got ([below](#the-plan)) |
| `section.json`, `mesh.svg` | a part meshed in 2D: its section with the names of the boundaries, and the picture of the mesh ([below](#2d-parts)) |
| `blocks.json`, `blocks.svg`, `proposal.json` | with `--mesher block --plan` on a surface, instead of a mesh: the proposed blocks, their picture and the report ([below](#proposed-blocks---mesher-block---plan-then---confirm)) |

`--paraview` adds the ParaView files (`volume.vtu`, `walls.vtu`, `inlet.vtu`,
`outlet.vtu`, `mesh.vtm`, and with auto `plan.vtu`) and `--gmsh` adds `mesh.msh` (MSH 4.1; hexahedra
stay hexahedra, polyhedra are written as pyramids and tetrahedra from their
centroid). MurmelCraft opens `foehncraft.vtkhdf` directly.

`kofl mesh --help` lists every option in the terminal, `kofl --help` the other
commands.

**In the terminal** you read a short summary: the cells, the checks, the
patches, the layers at the openings and what to do next. The numbers are in
`report.json`. `--json` prints the whole result as JSON instead; a program
or a file that takes the output (`kofl … > result.json`) gets JSON anyway,
and `--text` gives it the summary. An error says what is wrong, where, and
what to do; in JSON these are `message`, `path` and `fix`.

**The output folder must be new.** `kofl mesh` looks at it first and stops
at once when it exists. `--overwrite` replaces the mesh in it:

```sh
kofl mesh pipe.stl mesh --settings mesh/settings.json --overwrite
```

The old mesh stays until the new one is finished, so a build that fails or
is stopped leaves it as it was. A folder that `kofl mesh` did not make, or
that holds other files as well (the results of a solver, notes), is never
replaced; the message names them. An assistant over MCP cannot overwrite.

**To change a mesh, edit its `settings.json` and run again with
`--settings`.** The file of the last run builds the same mesh again, so a
change is always one edit away from a mesh you know.

## Geometry

`kofl mesh` reads a closed STL, a MurmelCraft surface file (`.vtkhdf`,
the STL with the patches and roles you picked in MurmelCraft), a STEP
file (`.step`, `.stp`, [below](#step-files)) or a block
topology (`.json`, see [below](#block-topologies)). The patches (which
facets are inlet, outlet, wall or symmetry) come from, in this order:

1. `--patches FILE`, a patch map from the `patch.*` tools;
2. `<name>.patches.json` or `patches.json` beside the geometry, if it was
   made for it (its `source_sha256` matches);
3. the patches of a surface file, or the STL's solid names: a solid named
   `inlet…`, `outlet…` or `…wall…` gets that role.

A model may have several inlets and outlets and symmetry planes. Then the
wall layers run straight into every opening and symmetry plane, and each
opening gets layers along the flow instead (`layers.openings`); the
settings.json of the build lists the openings under `layers.none_on`
([details](nonconvex-duct.md#several-openings-and-symmetry-planes)).

Every patch needs a role. A patch without one is refused with the command
that gives it one (`kofl call patch.set_role`); for a bare STL,
`kofl call patch.propose` finds the openings, and the two cut faces of a
sector (proposed as symmetry planes). A domain without any opening
(a closed cavity, walls only) is fine.

### Broken surfaces

The mesher takes one closed shell wound outward. A surface that is one is
meshed as it is. One that is not gets the **safe repairs** first: points
closer than a millionth of the part's size are joined, duplicate
triangles and triangles without area are taken out, and every shell is
wound outward. When that makes it one closed shell it is meshed; the
answer lists the repairs under `healed`, and the healed surface lies
beside the mesh as `healed.vtkhdf`. Your file is never changed.

Holes, crossings, fins and loose pieces are not repaired without asking,
because the repair can change the shape. Then nothing is meshed, and the
error (`broken_surface`, MESH008) lists everything that is wrong at once,
each with its place:

```
kofl heal part.stl                         # the list
kofl heal part.stl healed.vtkhdf           # the safe repairs
kofl heal part.stl healed.vtkhdf --all     # also: fins and small loose pieces out, holes filled, crossings cut
```

With `--all` a flat hole is closed as an opening, a patch of its own
(`opening`) that waits for its role; a curved one is filled as wall. To
choose for one place, give its number from the list to `heal.repair`:
`{"surface": "part.stl", "output": "healed.vtkhdf", "items": [3],
"repair": {"repair": "fill_hole", "fill": "smooth"}}`. MurmelCraft reads
`healed.vtkhdf` with its patches and the list of repairs. A surface in
several closed pieces (a cavity is one too) is not meshed.

A closed surface that crosses itself is meshed, because the wall is made
anew at the cell size and small crossings of the triangles go; the
answer says where it crosses (`surface_note`), and so does the error when
the mesh fails.

### STEP files

A STEP file is meshed on its exact CAD faces (STP-05, route 2):

```sh
kofl call patch.propose --input propose.json   # {"surface": "part.step", "output": "part.patches.json"}
kofl call patch.set_role --input inlet.json    # name opening_1, role inlet, …
kofl mesh part.step out
```

- The faces are tessellated into a start mesh that stands in for the STL:
  the `patch.*` tools work on it, and its facet numbers are the same in
  every run, so a patch map stays valid for the file.
- How finely the faces are cut is the `resolution`: `coarse`, `normal`
  (without a choice) or `fine`, within 1/500, 1/2,000 and 1/10,000 of the
  model's size, turning at most 15°, 15° and 5° over one triangle. Own
  values go on top of a preset: `chord` (largest distance from the exact
  face, m), `angle_deg` (1 to 15) and `max_edge` (longest triangle edge,
  m). Give it where the patch map is made:
  `{"surface": "part.step", "output": "part.patches.json", "resolution":
  {"preset": "fine", "angle_deg": 3}}` for `patch.init`, `patch.propose`
  and `patch.detect_ports`. The map keeps it, and every tool that takes the
  map uses it; `kofl mesh --resolution fine` and the settings key
  `resolution` are for a file without a map, and are refused when they
  differ from the map's. MurmelCraft shows the same triangles at the same
  resolution.
- The cells do not get finer with it (that is `size`): the wall follows the
  exact faces at any resolution. It decides how well small roundings are
  seen when the cell sizes are chosen. `kofl mesh` starts from the normal
  resolution at least.
- Every CAD face goes whole to the patch most of its facets have, so a
  port is exactly its face, even when a map hands a stray facet elsewhere.
- The wall remesh projects every vertex onto the exact faces, follows the
  sharp CAD edges (kept by the block mesher's rules for the smallest wall
  cell) and the edges between patches on their exact curves, and refines
  until the wall is within the chord tolerance of the exact faces. The
  STL facet error does not raise the tolerance.
- `report.json` measures the wall against the exact faces:
  `scaffold.wall_deviation.measured_against` is `"the exact STEP faces"`.
- The cells of the polyhedral mesh have more wall corners than the surface
  mesh has vertices: the middle of every surface edge and the centre of
  every surface triangle. These lie on the exact faces too, and those of
  an edge along a CAD edge on its curve (the rim of a port, a sharp
  edge). Every layer row moves with its wall corner, and both sides of a
  contact between two bodies move alike. `scaffold.build.wall_corners`
  counts them (`corners`, `moved`, `moved_onto_edge_curves`,
  `kept_too_far`, `largest_move`, `mean_move`); `wall_corners` gives the
  points of the mesh that moved (`points_moved`) and the surface edges
  and triangles whose corners were put back onto the triangle because a
  cell would have folded (`put_back`: a flat cell under a curved wall has
  less room than the move). A mesh that does not pass its checks with the
  moves is built with flat wall faces and says why (`given_up`).
  `"advanced": {"flat_wall_faces": true}` leaves every corner on the
  triangles of the surface mesh, as an STL is meshed. Not with
  `mesher.core` `voronoi`, and not with layers on an opening
  (`layers.openings.count`) ([what it gains](../research/wall-corners-on-exact-faces.md)).
- A face the tessellator cannot mesh in its parameter plane, or a solid
  that is not closed, is refused with the face number or the count of
  open edges; `kofl call step.inspect` and the heal report list them.

### The flow space of a CAD part

A CAD file usually holds the metal: a housing, a valve body, a manifold.
The fluid inside it need not be drawn (FS-09 to FS-16, FS-18):

```sh
kofl flow find housing.step                       # its openings, each with a reason
kofl flow propose housing.step housing.flow.toml  # the likely ones, in a file
kofl flow check housing.flow.toml                 # what the file makes
kofl mesh housing.flow.toml out
```

- **The openings.** `find` gives every opening a rank and a reason: the
  ends of the largest passage are `likely`; a straight drilled hole beside
  a much larger passage (a bolt hole) is `unlikely`, unless it is the bore
  of a pipe that runs through that passage.
- **Several parts** are taken together: all the file shows, or those named
  with `--part NAME`, once for each. See the next section.
- **The file** lies beside the STEP file and names it with its BLAKE3; a
  changed STEP file is refused. It is TOML with comments, made to be read
  and changed:

  ```toml
  inside = []                 # a CAD face inside, where a part has two passages

  [[opening]]
  name = "water_inlet"
  role = "inlet"              # inlet, outlet, wall (closed) or symmetry
  extend_mm = 60.0            # a straight duct in front of it; 0 for none
  edges = [57]                # the CAD edges round it
  out = [0.0, 0.0, 1.0]       # the way out of the part

  [[patch]]                   # CAD faces under a name of their own
  name = "tube_side"
  role = "wall"
  faces = [31, 32]
  ```

  Edges and faces are the numbers of the CAD file, so the choices hold at
  every `[resolution]`. To add an opening `find` did not list, point at one
  of its edges or at the end face: `kofl flow find housing.step --edge 57`.
- **The walls** are the CAD faces the fluid touches, found by walking from
  the inside of the openings over shared edges. Every opening is closed by
  a cap: a plane where its edges are flat, the surface of the CAD file
  that closes it where there is one, else a smooth surface through the
  edges.
- **A leak is shown, not closed.** When one can still get outside, `check`
  and `kofl mesh` name every hole that is open and not marked, with its
  size and place. Mark it as an opening, or close it with the role `wall`.
- **A duct** (`extend_mm`) moves the inlet or outlet away from the part. It
  ends flat, also in front of a curved or slanted mouth. An opening that is
  not flat, such as a port cut into a round wall, needs one, about as long
  as it is wide. Its walls are the patch `<name>_duct`.
- The mesh is held to the volume and the areas of the exact faces. Opening
  layers are off (`layers.openings.count` turns them on; along short
  nozzles there is little room for them).
- A part with several spaces gives one mesh with a zone per space, and
  the metal can be meshed with them (both below). MurmelCraft makes the
  same file with the mouse.

### The flow spaces of an assembly

A heat exchanger, a valve or a pump is several parts, and the flow runs
along all of them (FS-15, FS-16). The same four commands take the parts
together:

```sh
kofl flow propose exchanger.step exchanger.flow.toml   # all parts the file shows
kofl flow check exchanger.flow.toml                    # the spaces, the gaps, the parts
kofl mesh exchanger.flow.toml both                     # every space, a zone each
kofl mesh exchanger.flow.toml water --space fluid_1    # or one of them alone
kofl mesh exchanger.flow.toml air --space fluid_2
```

- **Parts that touch** are cut along their contact and are one from there
  on: what lies between them is no wall, and the flow cannot pass. This
  holds for contacts on planes, cylinders, cones and spheres that agree
  within the tolerance the file states. Leave a part out with `--part` to
  see the flow without it.
- **Gaps are listed, never closed in silence.** Where two parts run along
  each other with play between them, the file has a `[[gap]]` with the two
  parts, its width and its place:

  ```toml
  [[gap]]
  parts = ["tank", "pipe"]
  state = "ask"               # ask, close (filled) or keep (the fluid is in it)
  width_mm = [0.1, 0.1]
  at_mm = [2.5, 20.0, 20.0]
  faces = [[5], [16]]
  ```

  Until you decide, `check` takes a gap for closed, so that the spaces show
  as they are most often meant; `kofl mesh` waits for the answer. `--gaps
  close` or `--gaps keep` answers for all at once. Listed is what is wider
  than the file's tolerance and up to 0.3 % of the size of all the parts,
  1.2 mm on a machine of 400 mm (`--gap-limit` in metres, `gap_limit_mm` in
  the file). Gaps between parallel planes and between cylinders on parallel
  axes can be closed; a gap of another kind is listed with the reason why
  not.
- **Several spaces.** Every opening says which space it leads into
  (`space = "fluid_1"`; where the CAD file names its caps `water_inlet` and
  `water_outlet`, the space is `water`). Rename them as you like. Two
  spaces with different names that meet are refused, with the way from one
  into the other. `kofl mesh` takes all spaces of the file into one mesh,
  each a cell zone with its own inlets and outlets (MD-08); they touch
  nowhere, the parts between them are left out. `--space NAME` picks one
  to mesh alone, for `bc.skeleton` too (`space`); `keep = ["water"]`
  writes the choice into the file.
- **The walls** of each part are a patch of their own, `<part>_wall`
  (`wall_per_part = false` makes one `wall` of them).
- **The parts** keep their name, kind and material in `[[solid]]`; the
  material is the one the CAD file names, where it names one. Every row
  says whether the part is meshed with the fluid: `meshed = false` leaves
  it out, and its faces are walls of the fluid; `meshed = true` makes it
  a region of the same mesh, for the heat transfer in the metal (see
  [the metal in the same mesh](#the-metal-in-the-same-mesh) below).
- **The table of regions** is the `[[solid]]` and `[[fluid]]` rows
  together (file version 1.3). `flow propose` gives every solid a
  `mesher` (`polyhedral`, or `thin_prisms` for a thin one that can be
  swept), its `thickness_mm` (measured; of a swept one the exact distance
  of its two faces) and a `note` with the reason, by the rules of
  [the table of regions](#a-step-assembly-the-table-of-regions) at the
  coarse sizes of `kofl mesh`; every space gets a `[[fluid]]` row with
  `material` (the name of the space where its openings name it) and
  `mesher = "polyhedral_layers"`. Change `kind`, `material` and `mesher`
  as you like; `thickness_mm` and `note` are written by the program and
  only read back. A part made a fluid takes `polyhedral_layers`. A fluid
  row is found by the name of its space: rename it with the space.
  `flow check` lists the rows (`solids`, `fluids`) and names fluid rows
  without a space. MurmelCraft reads and writes the same file. Files of
  version 1.0 to 1.2 are read; their solids have no `meshed` line and are
  left out, those of 1.0 and 1.1 have no mesher either.
- A part that touches nothing (a ball in a cage) floats in the space and is
  taken out of it.
- Refused, with the parts and the place: parts that run into each other (a
  press fit drawn with overlap), and a part that pokes out through an
  opening. Leave the part out or mend the CAD file. Parts that touch on a
  torus or a free-form surface are not joined there.

### The metal in the same mesh

The table of regions decides what `kofl mesh` builds from a flow space
file (MD-06, MD-26). A proposal leaves every solid out, so the first mesh
is the fluid alone. Switch a row on and the part is meshed with the fluid:

```toml
[[solid]]
name = "tube_center"
kind = "solid"
material = "copper"
meshed = true            # false: left out, its faces are walls of the fluid
mesher = "thin_prisms"   # the suggestion; polyhedral always works
```

```sh
kofl flow propose exchanger.step exchanger.flow.toml --solids   # all rows on
kofl mesh exchanger.flow.toml out                               # fluids and metal, one mesh
```

- **One mesh, one zone per row.** Every space the openings lead into and
  every part that is switched on is a cell zone with the name, the kind and
  the material of its row. Where two of them touch they share their faces
  (a conformal interface, as in a
  [STEP assembly](#a-step-assembly-the-table-of-regions)). No `--space` is
  needed: all spaces of the file are meshed; `--space NAME` or `keep`
  still takes one of them, with the parts that are switched on.
- **The mesher of a row is built.** `thin_prisms` gives a plate or a tube
  wall three cells through its thickness, `polyhedral` cells like the
  fluid's without wall layers. A row that asks swept prisms for a part that
  cannot be swept is refused with the face in the way; a swept solid the
  mesher has to give back is listed in the report
  (`scaffold.build.swept_surfaces`) and gets polyhedral cells.
- **A part that is left out** bounds the fluid as before: its faces the
  fluid touches are the wall patch the file names (`<part>_wall`, or a
  `[[patch]]` of yours). A meshed part that lies on it is cut where the
  two touch, and its face there is a wall of that part (`<part>_wall` of
  the meshed one).
- **Names and roles** of the openings are those of the file: `water_inlet`
  with `role = "inlet"` is the inlet patch of the zone `water`.
- **Regions need not hang together.** Two fluids with every part between
  them left out, or two tube walls with the block between them left out,
  are groups of regions that touch nowhere, and one mesh holds them all.
  The report lists the groups (`domains.groups`), and the answer of
  `kofl mesh` names them in its first sentence when there is more than
  one, so that a part left out by mistake shows.
- **A closed gap between two meshed parts** makes them touch: its
  filling is part of one of the two, and that one and the other share
  their faces there, so heat passes. The filling goes to the part whose
  faces at the gap are the smaller (the wall with the hole, not the pipe
  through it; the side wall, not the roof on it): the wall of that part
  then runs on over the ends of the filling, and no strip as narrow as
  the gap is left in the mesh. A part with a filling on it is not swept
  (`scaffold.build.swept_surfaces` in the report says so) and gets
  polyhedral cells; the other one keeps its swept prisms.
- **A closed gap beside a part that is left out** keeps the fluid in:
  the end of the gap is a narrow wall of the fluid, and a meshed part
  has a wall towards the gap.
- **A part that floats** in a space (a ball in a cage) is a region inside
  the fluid when it is switched on, and a hole in the fluid when it is
  not.
- **Sizes.** The mesh of an assembly is checked against its exact CAD
  faces: the volume and the patch areas of its outer boundary, and the
  volume of every zone against the volume of its body
  ([below](#every-zone-against-its-cad-volume)). Where a small round
  cap or a small round part misses
  `advanced.max_relative_geometry_error`, its own faces are meshed again
  at a finer tolerance, twice at most, and the other faces keep their
  triangles; where that is not enough, raise the limit (`"advanced": {"max_relative_geometry_error": 0.012}`), as in
  [the heat exchanger recipe](recipes/polyhedral.md#flow-assembly-solids).

Files written before version 1.3 have no `meshed` line: they mesh the
fluid alone, as they always did.

## Settings

Every key is optional; a missing key is chosen from the geometry. `{}` is a
complete settings file, and so is `{"size": {"level": "medium"}}`.

```json
{
  "format": "koflcraft.mesh-settings",
  "format_version": 3,
  "units": "mm",
  "resolution": { "preset": "normal" },
  "size":     { "level": "coarse", "min": 0.03, "max": 0.27, "sources": [] },
  "layers":   { "count": 3, "first_height": 0.0036, "growth": 1.4,
                "none_on": [], "yield_on": [],
                "openings": { "count": 3, "first_height": "cell", "growth": 1.2 } },
  "mesher":   { "default": "polyhedral", "core": "median_dual",
                "sweep": { "cells_around": 16, "core_fraction": 0.5 } },
  "shells":   [],
  "output":   { "handoff": "vtkhdf", "paraview": false, "gmsh": false },
  "advanced": { "tolerance": 0.0023, "rate": 0.4, "rim_size": 0.038 }
}
```

Values that do not fit are all named in one message before the mesh is
made. A default gives way to what you set, with a note; a value you set is
used as it is or refused, never changed.

| Key | What it sets |
| --- | --- |
| `units` | the unit of the numbers of the STL or surface file, and with it of every length in this file: `mm`, `cm`, `m` or `in` ([below](#units)) (`--units`) |
| `resolution` | STEP files only: how finely the exact faces are cut into the start mesh, `{"preset": "coarse"}`, `"normal"` or `"fine"`, with own values `chord`, `angle_deg` and `max_edge` ([above](#step-files)) (`--resolution` for a preset) |
| `size.level` | `coarse` (default), `medium` or `fine`; each is sqrt(2) finer than the one before |
| `size.min`, `size.max` | smallest and largest cell size, in the unit of the geometry (`--min-size`, `--max-size`) |
| `size.sources` | local sizes from datum objects and coordinate regions, as `grading.add` writes them ([below](#editing-the-settings-with-tools)); `size.frames` names their frames |
| `layers.count`, `layers.first_height`, `layers.growth` | the wall layers: how many, the height of the first cell at the wall, the growth from layer to layer |
| `layers.keep_first` | how many of the first layers keep their height where the stack does not fit (a narrow gap, a tight corner); the layers outside them take the loss. Default 0: every layer gets thinner by the same share. Must be below `layers.count` ([details](nonconvex-duct.md#layers-in-corners)) |
| `layers.none_on` | planar patches that grow no layers; the layers of the walls around run straight into them (symmetry-like side walls) |
| `layers.yield_on` | planar patches whose layers yield to the walls that cross them |
| `layers.openings.count`, `.first_height`, `.growth` | layers along the flow at the inlets and outlets: how many (default 3, 0 turns them off), the height of the first one, at the polyhedra (a length, or `"cell"`, the default: the average length of the cells there), the growth from there to the opening (default 1.2) ([below](#layers-at-the-openings)) |
| `layers.openings.patches.NAME` | the same three keys for one inlet or outlet; a key left out is the one for all |
| `mesher.default` | `polyhedral` (default): a polyhedral core with wall layers everywhere; `auto`: hexahedra where a sweep fits, polyhedra in the rest ([below](#mesher-auto)); `block` for a block topology, the only mesher it takes ([below](#block-topologies)), and with `--plan` for a surface whose blocks are to be proposed ([below](#proposed-blocks---mesher-block---plan-then---confirm)) (`--mesher`) |
| `mesher.core` | `median_dual` (default), `hex_core` (cubes in the bulk), `hex_cut` (experimental: cubes cut at the top of the wall layers) or `voronoi` |
| `mesher.sweep.cells_around` | `auto`: cells around a swept section, a multiple of 4; by level 16, 24, 32. A sweep raises it (at the same axial spacing) until the chord sag of its sections against the wall is within `advanced.max_wall_deviation`, as the polyhedral wall is; the report gives `cells_around`, `cells_around_requested` and `max_wall_sag` per sweep |
| `mesher.sweep.core_fraction`, `mesher.sweep.axial_size` | `auto`: share of the section radius in the core block (0.5); axial cell length (default: the wall spacing around the section) |
| `mesher.regions` | `auto`: the mesher of each region of the plan by its number, `sweep` or `polyhedral` (`{"1": "polyhedral"}`); only a pipe region can be swept |
| `mesher.layouts` | `block` on a surface (the proposed blocks): the section layout of a region of the proposal by its number, one of the region's alternatives (`{"0": "ogrid"}`) |
| `mesher.axis` | `block` on a surface (the proposed blocks): the axis of a part of revolution, named by hand, a point and a direction (`{"point": [0, 0, 0], "direction": [0, 0, 1]}`): in the symmetry plane of a half model, or the axis of a whole part without openings and symmetry faces; the part is blocked round it whatever share of its walls turns about it ([below](#proposed-blocks---mesher-block---plan-then---confirm)) |
| `mesher.block` | `block`: the grid algorithm, `{"kind": "variational"}` (default), `{"kind": "elliptic", "wall_sliding": true}` or `{"kind": "tfi"}` ([block-mesher.md](block-mesher.md#grid-algorithms)) |
| `shells` | zero-thickness baffles, plates and fins, as `shell.add` writes them ([below](#editing-the-settings-with-tools)) |
| `zones` | a rotor and a stator cell zone with a conformal interface between them, for FoehnCraft's MRF or sliding mesh ([below](#rotor-and-stator-zones)) |
| `dimension` | `2d` or `3d`: meshes a part in 2D or in 3D whatever `kofl mesh` finds out itself ([below](#2d-parts)) (`--dimension`) |
| `mesh2d` | the settings of the 2D mesher: layers by wall, a y+, zones, the extrude ([below](#settings-of-a-2d-mesh)) |
| `output.handoff` | `vtkhdf` (default) or `vtu` |
| `output.paraview`, `output.gmsh` | the viewer files (`--paraview`, `--gmsh`) |
| `output.full_part` | a block topology whose cut faces are a periodic pair turned by 360°/n: `true` writes the whole part, n turned copies of the sector welded at the cut faces, in place of the sector ([block-mesher.md](block-mesher.md#periodic-pairs)); not with `output.gmsh` |
| `advanced.*` | scaffold keys for experts: `tolerance`, `rate`, `rim_size`, `feature_angle`, `feature_lines`, `iterations`, `thickness`, `max_relative_geometry_error`, `max_wall_deviation`, `lloyd_iterations`, `wall_join`, `hex_core`, `merge_cells_above`, `plain_layer_growth` (wall layers along the wall normals only, [details](nonconvex-duct.md#layers-in-corners)), `flat_wall_faces` (STEP files: the wall corners of the cells stay on the triangles of the surface mesh, [above](#step-files)), `tolerance_of` (STEP assemblies: a tolerance of their own for single zones and patches, by name, [below](#every-zone-against-its-cad-volume)) |

Unknown keys are refused, so a typo never passes silently.

### Layers at the openings

An inlet or outlet without wall layers gets layers along the flow, so that
the solver sees even cells there. That is the case by itself in a part with
a symmetry plane or several inlets or outlets, and in any part whose
settings have `layers.openings`. The first layer lies at the polyhedra and
the layers grow towards the opening:

```
  polyhedra | first | second |  third   | opening
```

By default each opening gets 3 layers. The first is as high as the
polyhedra are long (`"cell"`), so the cells go on evenly, and each next one
is 1.2 times as high. Each polyhedron at the layers goes on as one column of
layer cells with the same outline (a polyhedron with a notch as two).

The same for all openings, five layers with a first one of 2 mm:

```json
{"units": "mm", "layers": {"openings": {"count": 5, "first_height": 2}}}
```

A long run-out at one outlet, none at one inlet, the default at the rest:

```json
{"units": "mm",
 "layers": {"openings": {"patches": {
   "outlet":    {"count": 5, "growth": 1.3},
   "inlet_hot": {"count": 0}}}}}
```

Another default for all, and one opening that differs in its height only
(it keeps the count and the growth of all):

```json
{"units": "mm",
 "layers": {"openings": {
   "count": 4, "growth": 1.1,
   "patches": {"inlet_cold": {"first_height": "cell"},
               "inlet_hot":  {"first_height": 1.5}}}}}
```

The summary of the run shows what each opening got:

```
  Layers at the openings, from the polyhedra outwards
    inlet_cold  3 layers, 4.461 to 6.424 mm, together 16.24 mm
    outlet      5 layers, 4.466 to 12.76 mm, together 40.39 mm, as set
    inlet_hot   2 layers, 2 to 2.4 mm, together 4.4 mm, as set
```

**When they do not fit.** Behind the layers the part must go on for about
twice their height, without a branch or another opening. What you set is
built as you set it or refused before the mesh is made, with values that
fit:

> the opening inlet_cold has no room for 15 layers with first_height 4.46
> and growth 1.2, 321 together (behind the layers the part must go on for
> twice their height); what fits: count 6, or first_height 0.69

Finding these values takes up to about a minute. Where you set nothing, the
default gives way: the layers get thinner, or the opening gets none, and
the summary says why. A first layer about as thin as `advanced.tolerance`
is refused too, with a height to try.

They do not work with `layers.yield_on`, shells, zones, several regions,
`mesher.core` `hex_core` and `voronoi`, `mesher.default` `auto` where a
sweep fills the part, and a patch map of the older form with `ports`.

**Older settings files.** With `"format_version": 2` or 1 the layers are
built as they were: the first one lies at the opening, they grow into the
part (growth 1 by default), about eleven thin cells stand on each polyhedron,
and layers that do not fit are thinned or left out. The mesh stays the same and the run says so. To get the new layers,
write `"format_version": 3`. A file without the line, and a run without a
file, get the new ones.

### Units

The mesh for the solver is always in **metres**. An STL holds numbers
without a unit, so `kofl mesh` takes the first of these that says one:

1. `units` in the settings, or `--units` on the command line: `mm`, `cm`,
   `m` or `in`;
2. the file itself: a STEP file and a flow space say their unit and are
   read in metres, a surface file may say it (attribute `length_unit`; one
   made from a STEP file is in metres);
3. settings with `"format_version": 1` and no `units`: the numbers stay as
   they are, as they did when these settings were written, so an old case
   gives its old mesh (and keeps its `scale` in FoehnCraft);
4. millimetres.

The result names the unit, where it is from and the size of the part in
metres (`units`), so a part that is 1000 times too large or too small shows
at once. `--units m` gives the mesh the numbers of the STL.

| In the unit of the geometry | In metres |
| --- | --- |
| every length you give: `size`, `layers`, `advanced`, `shells`, `zones`, the points of `domains` | the solver mesh (`foehncraft.vtkhdf` or `.vtu`) |
| `report.json` and the run report `*.report.toml`, which are shown on the STL; `report.json` says so in `units` | the viewer files (`volume.vtu`, the patch files, `mesh.msh`) |
| the proposed blocks (`blocks.json`), which say their unit (`"units": "mm"`, format 1.4) | `mesh-evidence.json`, and the grid of the blocks |

A STEP file with another unit than metres in `units` is refused: its
lengths and those of its settings are metres. A block topology without
`units` is in metres. The meshes of a motion bundle built from an STL
(`motion.build`) keep the numbers of the STL, because the laws of motion
are in metres: give that STL in metres.

### Where the sizes come from

Every size the settings leave open is a fixed fraction of one length: the
equivalent radius of the smallest opening, sqrt(A / pi), or, without an
opening, 3 V / A of the domain (the radius of a sphere, half the side of a
cube). At level `fine` the largest cell is about a quarter of that length,
the first layer about 1/312 of it; `coarse` doubles every size. The result's
`size_basis` names the length and where it came from.

The chord tolerance doubles too, and on a round pipe a coarse wall can then
miss the STL's volume or a patch area by more than the limit (0.2 %,
`advanced.max_relative_geometry_error`). The wall is then remeshed with the
tolerance divided by sqrt(2), at most twice, before the volume is built;
`size_basis.wall_tolerance` says why and with which tolerance, and the
written `settings.json` keeps it, so a build from it gives the same mesh.
Where the wall passes, nothing changes. With layers at the openings the wall
is remeshed twice, once for the whole part and once for the part between
those layers; both together are held to the limit.

At `--level fine` with no other setting, `kofl mesh` builds the mesh the
former `mesh.setup_duct` and `generate-duct … polyhedral` built (byte for
byte when they were removed). The polyhedral mesher behind it is described
in [nonconvex-duct.md](nonconvex-duct.md).

### Editing the settings with tools

The size sources and the shells have tools that read a settings file (or
none: all automatic) and write a new one, so an agent or an engineer adds
one by name without editing JSON:

```sh
echo '{"settings": "mesh/settings.json", "output": "probe.json",
       "source": {"kind": "datum", "name": "probe", "size": 0.25, "distance": 1,
                  "shape": {"type": "sphere", "centre": [0, 0, 12], "radius": 1}}}' > add.json
kofl call grading.add --input add.json     # grading.list, grading.remove
kofl mesh pipe.stl mesh-probe --settings probe.json
```

`shell.add`, `shell.list` and `shell.remove` do the same for `shells`;
`shell.list` with the STL as `geometry` shows the default shell sizes
([nonconvex-duct.md](nonconvex-duct.md#thin-shells-baffles-and-plates)).

## Rotor and stator zones

`zones` splits the fluid into a rotating zone and a still one, for
FoehnCraft's moving reference frame (`[[mrf]] zone = "rotor"`) or, later,
a sliding mesh. The rotor is a region of revolution: a meridian profile of
(r, z) points about an axis, open to the axis at the ends that touch it.

```json
"zones": {
  "rotors": [{ "name": "rotor", "origin": [0, 0, 0], "axis": [0, 0, 1],
               "profile": [[0, 0.0613], [0.06, 0.0613], [0.06, 0.1053],
                           [0, 0.1053]],
               "size": 0.002 }],
  "stator": "stator",
  "interface": "internal"
}
```

| Key | What it sets |
| --- | --- |
| `rotors[].name`, `stator` | the zone names in the hand-off (`zone_names`); the stator is the rest of the fluid, `stator` by default |
| `rotors[].origin`, `.axis` | the axis of revolution |
| `rotors[].profile` | the meridian, (r, z) along the axis from `origin`; r = 0 only at the ends; straight pieces, no self-crossing |
| `rotors[].size` | the cell size on the interface (default: the local size there); never coarser than the chord rule allows |
| `interface` | `internal` (default): one mesh, the interface faces are interior faces between the zones (MRF); `patches`: the two sides stay boundaries `stator_to_rotor` and `rotor_to_stator` with role `interface` (sliding mesh) |

How it is built: the interface is meshed as a surface of revolution, rings
round the axis with the local size, and goes into the tetrahedral scaffold
as an inner constrained surface, like a [shell](nonconvex-duct.md#thin-shells-baffles-and-plates).
Both sides get the same cells, wall layers grow on the walls of both zones,
and every cell is labelled by the side of the interface it lies on. In
`internal` mode the two sides are welded, so the hand-off has one interior
face between each pair of cells. The report's `zones` section gives the
cells per zone, the interface faces and area of each side (they agree to
round-off), and `frame_flux`: |S·(Ω×r)| / (|S| |Ω×r|) of the interface
faces, 0 on an exact surface of revolution. The faces are flat polygons on
a curved surface, so it is small but not zero (about 1e-3 on average); this
is what FoehnCraft's MRF003 warning measures.

An end of the profile that is not on the axis has to meet the boundary along
a patch edge: the interface takes the wall's points there. An end on the
axis whose last piece is crossed by a wall, a shaft through the top of the
rotor zone, moves out to where the piece meets a patch edge round the axis
(the outermost one), so the interface stops at the shaft: the STL splits
the shaft there, as the [stirred tank](applications.md#stirred-tank) does
(`shaft_wall` and `shaft_upper_wall`). Without that edge the interface runs
into the solid and the build fails.
Zones need the median-dual core and refuse `layers.yield_on` and the layers
of openings (`layers.openings.count` 0 when the model has inlets or outlets).
The Gmsh viewer file (`--gmsh`) still has one volume group.

## Several regions: fluids and solids

`domains` meshes several regions of one model in one mesh: fluids, solids
and porous bodies that touch, each a cell zone with its kind and material
for the solver (conjugate heat transfer: water, a metal wall, air). The
cells of two regions share their faces and points on the contact, so
nothing is interpolated there.

The STL is the outer hull of all regions together. Each region is named by
a point inside it, and each contact between two regions is a surface given
in the settings: a flat polygon or a surface of revolution.

```json
"domains": {
  "regions": [
    { "name": "water", "kind": "fluid", "material": "water", "point": [0, 0, 0.1] },
    { "name": "tube",  "kind": "solid", "material": "copper", "point": [0.0175, 0, 0.1] },
    { "name": "air",   "kind": "fluid", "material": "air", "point": [0.04, 0.04, 0.1] }
  ],
  "contacts": [
    { "shape": "revolved", "origin": [0, 0, 0], "axis": [0, 0, 1],
      "profile": [[0.015, 0], [0.015, 0.2]] },
    { "shape": "revolved", "origin": [0, 0, 0], "axis": [0, 0, 1],
      "profile": [[0.02, 0], [0.02, 0.2]] }
  ],
  "interface": "internal"
}
```

| Key | What it sets |
| --- | --- |
| `regions[].name` | the zone name in the hand-off (`zone_names`) |
| `regions[].kind` | `fluid` (default), `solid` or `porous` (`zone_kinds`) |
| `regions[].material` | a material name for the solver (`zone_materials`), optional |
| `regions[].point` | a point inside the region; it must not lie on a contact or a wall |
| `contacts[]` with `shape: plane` | `polygon`: the corners of a flat polygon; the contact is the part of it inside the model, so the polygon may reach past the walls |
| `contacts[]` with `shape: revolved` | `origin`, `axis`, `profile`: a meridian of (r, z) points about an axis, as for a [rotor](#rotor-and-stator-zones) |
| `contacts[].size` | the cell size on the contact (default: the local size there) |
| `interface` | `internal` (default): the contact faces are interior faces between the two zones, which a solver couples by itself; `patches`: the two sides stay boundaries `<a>_to_<b>` and `<b>_to_<a>` with role `interface` |

How it is built: every contact goes into the tetrahedral scaffold as an
inner surface, like a [shell](nonconvex-duct.md#thin-shells-baffles-and-plates)
or a rotor interface. The scaffold is then flooded from each region's
point: the contacts and the walls must close every region, a part that no
region claims and two regions in one part are refused with the place. Each
contact is named by the two regions the flood finds on its sides.

Wall layers grow in fluids and porous regions only. The fluid's side of a
contact with a solid is a wall with layers like every other wall, and the
layers turn the corner from the outer wall onto the contact. A solid gets
no layers, on its outer walls and on its contacts. Between two fluids the
contact gets no layers either, and the wall layers of both end on it.

Every cell is checked by the solver rules with the contact as the hand-off
joins it, and the finished mesh is checked against the settings: each zone
has cells, the two sides of every contact agree in faces and area, and the
interior faces between two zones lie on a contact between exactly those
two regions (no leak between regions that do not touch). The report's
`domains` section gives the cells per region, each contact's regions,
faces and area and the number of welded points; the evidence lists the
zones with volume, kind and material and the contacts between them.

The STL has to carry a patch edge where a contact meets the outer hull:
split the hull there (the end ring of a tube wall as its own solid, apart
from the two ports beside it), as for a rotor interface. Limits for now:
contacts are given by hand as planes and surfaces of revolution (a STEP
assembly brings its own, see below), flat
contacts must not touch each other, and `domains` needs the median-dual
core and does not combine with `zones`, `shells`, `layers.yield_on`, the
layers of openings (they are left off), the Voronoi or hex core, mesher
`auto` or blocks. A block topology has its own
[zones and materials](block-mesher.md#zones-and-materials).

### A STEP assembly: look at the bodies first

`kofl call domain.bodies` reads a STEP file with several bodies and lists
what a mesh with several regions starts from. It writes nothing.

```sh
echo '{"file": "exchanger.step"}' > bodies.json
kofl call domain.bodies --input bodies.json
```

- `solids`: every solid body with its volume, its surface area, its
  thickness, its box, the solids it touches (`touches`, with the area),
  the spaces it bounds and the area each of them wets (`wetted`).
  `thickness` is measured on the body's own surface: at a wall point it
  is the diameter of the largest ball inside the solid that touches the
  wall there and is stopped by the wall opposite; the number is the
  middle value over the surface and `thickness_range` the values a tenth
  of the surface lies below and above. It is the wall thickness of a
  plate or a tube and the side of a cube. `mean_thickness` is twice the
  volume over the area, which reads a plate with holes too thin. `sweep`
  says whether the solid can be swept from one face to the face opposite
  (see [the table of regions](#a-step-assembly-the-table-of-regions)):
  `shape` (`plate` or `tube`), the exact `thickness` between the two CAD
  faces, the `direction` (of a plate its normal, of a tube its axis) and
  how many CAD `faces` it starts from, ends on and runs along; or
  `refused` with the reason. `region` is the name of the body's cell zone
  in the mesh.
- `contacts`: every pair of solids that touch, with the area and the
  patch names the two sides get (`<a>_to_<b>`, `<b>_to_<a>`).
- `spaces`: every room closed by solids and caps, with its volume and
  the area of its wall on every solid (`walls`). These are the fluids. A
  space is named after the word its caps share: `water` for the caps
  `water_inlet` and `water_outlet`.
- `hull`: the volume and the outer area of the whole model.
- `caps`: the surface bodies of the file (faces over openings) with their
  area and the space they close.
- `problems`: bodies that run into each other, bodies that are not
  closed, faces that could not be joined. `summary.joined` is `false`
  when there is one. Nothing is moved or closed to make bodies touch.
- `notes`: for example that no space is closed because the nozzles have
  no caps.

The contacts are found on the CAD faces themselves: two faces on the same
plane, cylinder, cone or sphere are cut along each other's edges, and the
common area becomes one face with a solid on each side. Areas and volumes
are measured on triangles at `resolution` (`{"preset": "fine"}` for
closer numbers). Contacts on tori and free-form faces are not joined yet.

### A STEP assembly: the table of regions

`kofl call domain.propose` answers with the table of regions of a STEP
assembly: one row per cell zone the mesh will have, with what the mesher
would do with it and why. It writes nothing. Read it, change the rows
that are wrong, and save the list it returns as the settings of the
mesh.

```sh
echo '{"file": "exchanger.step"}' > table.json
kofl call domain.propose --input table.json
```

Each row of `regions` has:

| Key | What it says |
|---|---|
| `name` | the name of the cell zone: the body's name, or the space's (`water` after caps named `water_inlet` and `water_outlet`, also `water_outlet_a`; a second space of that word is `water_2`; else `space_1`) |
| `kind` | `fluid` for a space, `solid` for a body, unless changed |
| `material` | the material tag: of a body from the file, of a space the name its openings share; `material_from` says which |
| `mesher` | the suggested mesher: `polyhedral_layers`, `polyhedral` or `thin_prisms` |
| `meshed_as` | what `kofl mesh` builds for the row today |
| `layers` | the wall layers: 3 in a fluid, 0 in a solid |
| `interfaces` | the regions it touches, each with the area; all are `conformal` (shared faces) |
| `reason` | one sentence on why this mesher |
| `thickness`, `thickness_range`, `cells_across` | of a solid: its thickness as `domain.bodies` measures it, and how many cells of the largest and of the smallest size fit across |
| `sweep` | of a solid: how it can be swept (`shape`, `thickness`, `direction`, `faces`), or `refused` with the reason |
| `openings` | of a fluid: its caps |
| `changed` | whether an entry of `regions` in the input spoke for this row |

The rules are the defaults of the mesher menu:

- A fluid gets polyhedral cells with layers on its walls.
- A solid gets polyhedral cells without layers.
- A thin solid gets swept prisms with three cells across. A solid is thin
  when its thickness is under four cells of the largest cell size and
  under a quarter of its longest side. A cube that the sizes give three
  cells is coarse, not thin, and the reason says so.
- A solid that is thin between its walls but can only be swept along a
  long way (a block with bores, swept along the bores) gets swept prisms
  too, in rows along that way: as many as keep a row at most one and a
  half times as tall as the edges on the rim of its ends are long. Its
  reason names the way and says so. Three rows along such a solid would
  put needle faces on its sides, and the cells of its neighbours stand
  on those: the block of the test file `two_tubes_in_block.step` with
  its two tube walls had 56,005 faces above 70° that way and has 81 with
  33 rows.
- A thin solid gets swept prisms only when it can be swept: it lies
  between two faces that are copies of each other one thickness apart,
  and every other face runs along the sweep. Two shapes are found, on the
  CAD faces of the body as the file has them:
  - a **plate** between two parallel planes; its rim, its holes and its
    cut edges are planes and cylinders that stand upright on it;
  - a **tube wall** between two cylinders about one axis; its ends are
    planes across the axis, a cut along it is a plane through the axis.

  A thin solid with a step, a chamfer, a fillet or a branch, or one made
  of several walls (a housing with nozzles, a tank), cannot be swept in
  one go. It keeps polyhedral cells, and `reason` ends with the way that
  came closest and the CAD face that is in the way, for example "As a
  tube wall 6.00 mm thick it cannot be swept: CAD face 32 (a free-form
  face) is neither an end nor a cut through its axis." A smaller
  `size.max` resolves such a wall; cutting the body into a tube and its
  nozzles in the CAD system makes the pieces sweepable.

The sizes are `size.min` and `size.max` of the input, the same keys as in
the mesh settings; without them the table takes the sizes of `kofl mesh`
at `size.level` (default `coarse`). `size` in the answer says which sizes
were used, where they come from and below which thickness a solid counts
as thin (`thin_below`).

Swept prisms are built for plates and tube walls. Such a row has
`meshed_as: thin_prisms`, and the list under `settings` carries
`"mesher": "thin_prisms"` for it, so a mesh built from that list has
them. `cells_across` says how many polyhedral cells would fit across
the wall instead. `summary.thin` counts the rows with `thin_prisms`,
`summary.swept` those that are built so.

To change a row, give `regions` in the input: the same list the mesh
settings take as `domains.regions` (below), with a name or a pattern,
`kind`, `material` and `mesher`. `mesher` is your own pick for a row:
`polyhedral` for a thin plate or tube wall that shall be filled with
polyhedral cells, `thin_prisms` for a plate or tube wall the table does
not call thin. A mesher
that does not fit is refused: a fluid takes `polyhedral_layers` only,
and `thin_prisms` needs a body that can be swept.

```json
{
  "file": "exchanger.step",
  "size": {"min": 0.0015, "max": 0.0055},
  "regions": [
    {"name": "tube_*", "material": "copper"},
    {"name": "housing", "material": "steel"}
  ]
}
```

The answer is the table with the changes applied and, under `settings`,
the list for every region. Save `settings` as a file and mesh with it:

```sh
kofl mesh exchanger.step mesh --settings regions.json
```

`notes` says what still needs a look: the plates and tube walls that get swept prisms, a file that gives every body the same material (CAD exports
often lose the real ones), regions without a material. A file whose
bodies do not join is refused with the first problem; `domain.bodies`
lists them all.

### A STEP assembly: mesh the bodies

`kofl mesh` reads a STEP file with two or more solids as an assembly: the
bodies are the regions, and no settings are needed. One solid with
surface bodies beside it is an assembly too: a pipe with a cap on each
end is the pipe and the fluid its caps close.

```sh
kofl mesh exchanger.step mesh
```

- Every solid is a cell zone of kind `solid`, named after its body, with
  the material the file names for it.
- Every space the solids and caps close between them is a zone of kind
  `fluid`, named as `domain.bodies` names it: by the word its caps
  share. `water_inlet` and `water_outlet` close `water`; a cap may count
  its kind after the role (`water_outlet_a`, `water_outlet_2`: a T-piece
  with three caps is still `water`); a second space with the same word
  (the two sides of a closed valve) is `water_2`; a space whose caps
  share no word is `space_1`.
- Where two walls of a fluid meet at 45° or less (a plug that lies on
  its seat, the edge of a wedge), the wall layers along the tip are as
  high as the layers beside it on the wall: thinner than elsewhere, but
  never flat. A duct is meshed whatever that angle is (ducts with an
  edge of 20° to 90° were tried, 26 of them). Where such an edge ends at
  an inlet or outlet, three things hold on the opening: its rim is cut
  as fine as the wall beside it asks in the gap, not in even pieces of
  the rim size; the wall layers on the rim give way with the wall, so
  that the way of a rim point along the opening is no more than the
  share of the gap the layers take; and the points inside the opening
  move with their rim (no more than the mean of the shares around
  them). The wall beside the rim slides along with it. Before, every
  duct with an edge of 40.01° to 45° stopped with `MESH006` ("it needs
  more than 50000 extra points").
- Contacts are joined on planes, cylinders, cones and spheres. A ball in
  its socket, a pin with a round end in a round hole and the ball of a
  ball valve in its seat share their part of the sphere, also where the
  two faces cover the sphere all round. In a ball valve that is shut the
  water is two zones that end at the ball, and the bore of the ball, shut
  by the body, is a closed space and so a zone of its own (`space_3`).
- `domains.regions` in the settings changes the kind and the material of
  a region by its name (see below).
- Where two regions touch, their cells share faces and points
  (`interface: internal`). A contact is meshed once, on its exact CAD
  face, for both sides. Where a contact between two solids turns round
  an edge (a block in the corner of a bracket), the cell round the edge
  is split, one part per plane, so the edge stays sharp and the flat
  faces of the contact are exact.
- The outer boundary gets a patch per cap, named after the cap with the
  role its name says (`water_inlet` is an inlet), and a wall patch
  `<body>_wall` for the outside of every solid. A patch map made with the
  `patch.*` tools on the same file replaces these.
- Wall layers grow on the fluid's side of every wall between a fluid and
  a solid, and nowhere in a solid. Over a point of such a wall stands one
  polygon prism per layer, also under a very thin first layer (a column
  is cut only where a cell would fold). On an outer
  wall that bulges into the fluid (a tube left out of the mesh) and has a
  first layer much thinner than the triangles are curved, a column is cut
  into slices round its wall point: there the triangles stay faces of the
  mesh, each with its own distance to the centre of the cell, and the
  centre of a wide flat cell would lie behind some of them. It is cut
  into the fewest slices that keep each distance at a tenth of the
  cell's height or more, two to four in most cases
  ([how](../research/wall-column-slices.md)).
- A solid is filled with polyhedral cells at the local size. A thin
  plate can be built as swept prisms instead, three cells across, and
  more where it is thick beside the edges of its rim (see below).

The report's `domains` section and the evidence list the zones, their
volumes and the contacts as for `domains`.

<a id="every-zone-against-its-cad-volume"></a>
**Every zone against its CAD volume.** Each zone of an assembly is held
to the volume of its body in the CAD model, within
`advanced.max_relative_geometry_error` (0.2 %): `mesh-evidence.json`
gives every zone its `volume` as the solver measures the cells, its
`cad_volume` and the relative difference `volume_error`. The volume of
the whole model does not say this: a pin of 5 mm radius in a block is an
eighth of the two, and what the cells take from the pin on their round
contact they give to the block. Where a zone would miss the limit at the
set sizes, the faces of that zone are meshed again at a finer tolerance
(divided by √2, twice at most), before any cell is built, and so are the
faces of a patch of the outer boundary whose area would miss it. All
other faces keep their triangles. Volume and area are judged as the
cells will hold them, not by the triangles of the surface: the faces of
the cells have the middles of the triangles' edges as corners too, on
the exact CAD faces and edges, so the rim of a round cap has twice the
points of its triangles and the cap a quarter of their miss. A cap of
8 mm radius whose triangles are 0.26 % small is 0.07 % small in the
mesh and asks for nothing (the valve of the fixtures: 47,822 cells with
nothing meshed finer, 49,105 when the triangles of its caps decided,
64,227 when the whole surface was meshed finer for them; the same mesh
has 51,722 cells since the points inside stand closer to the wall).
`scaffold.build.wall_tolerance` in report.json names the zone or patch
that was furthest off and by how much, and lists under `finer` every
zone and patch with the tolerance it got. The volume inside the outer
boundary asks for nothing of its own: it is the sum of the zones.

The written `settings.json` keeps these tolerances by name, so a build
from it gives the same mesh without trying again:

```json
{"advanced": {"tolerance": 4.41e-05, "tolerance_of": {"pin": 2.21e-05}}}
```

The table is yours to edit. A name is a zone or a patch of the outer
boundary (a wrong one is refused with the names there are), a value is
at most `advanced.tolerance`, and a zone or patch named there keeps its
value: no finer one is tried for it. A zone that still misses ends the
run with its name and the difference: take a finer level, a smaller
`advanced.tolerance` or a smaller value for the zone in
`advanced.tolerance_of`, or allow more with
`advanced.max_relative_geometry_error`. Round parts lose a little and
the parts round them gain it (the pin of the fixtures −0.19 %, its block
+0.03 %); a thin tube gains from the fluid in its bore. With coarse
sizes the limit must fit them: the tube walls of the heat exchanger
recipe hold 0.9 % too little at its sizes, so its settings allow 1.2 %;
with 0.5 % the faces of the seven tubes are meshed finer twice (and
those of the four caps once) and the tubes come out 0.43 % small, in
about six minutes in place of three and a half; the tubes are most of
the round faces there, so the mesh is nearly as large as with every
face finer (421,435 cells against 434,753).

Check a new file with
`domain.bodies` first: bodies that do not join, a cap that closes
nothing and a surface body inside a fluid stop the build with the body's
name. Bodies that touch no other body are meshed all the same, as
groups of regions of one mesh: `domains.groups` of the report lists
which regions hang together, and with more than one group the answer of
`kofl mesh` begins with them ("The mesh holds 2 groups of regions that
touch nowhere: (left, right), (far)."). Where two of them should touch,
there is a gap between the bodies in the CAD file.

**Kind and material of a region.** CAD files rarely carry them right (an
export may call every body the same plastic), so the settings take a
list by name:

```json
{
  "domains": {
    "regions": [
      {"name": "tube_*", "material": "copper"},
      {"name": "tube_sheet_*", "material": "steel"},
      {"name": "housing", "material": "steel"},
      {"name": "water", "material": "water"},
      {"name": "coolant", "kind": "fluid", "material": "glycol"}
    ]
  }
}
```

- `name` is the name of a body or a space, as `domain.bodies` and the
  zones of a first run show them. `*` stands for any run of characters,
  so `tube_*` is every tube. The exact name goes before a pattern and a
  longer pattern before a shorter one (`tube_sheet_inlet` above is steel,
  not copper).
- `kind` (`fluid`, `solid`, `porous`) and `material` are both optional;
  what an entry leaves out, and every region no entry names, keeps what
  the file says: a body is a solid with the file's material, a space a
  fluid.
- A body made a `fluid` (a fluid volume that the CAD file holds as a
  solid body) grows wall layers on its walls and on its side of every
  contact with a solid.
- A name that no body has stops the run with the names there are. A
  region takes no `point`, and `contacts` are left out: the bodies and
  the faces they share are known from the file. `interface` works as for
  an STL (`internal`, or `patches` for two interface patches per
  contact).
- `settings.json` of every run lists all regions with their kind and
  material: copy that list, change it and pass it back with
  `--settings`.

**Thin plates and tube walls as swept prisms.** An entry of `domains.regions` may name
the mesher of a solid:

```json
{
  "domains": {
    "regions": [
      {"name": "baffle_*", "mesher": "thin_prisms"},
      {"name": "tube_sheet_*", "material": "steel", "mesher": "thin_prisms"}
    ]
  }
}
```

- `mesher` is `polyhedral` (the default of a solid) or `thin_prisms`; a
  fluid has `polyhedral_layers`. `domain.propose` writes the list with
  the mesher it suggests for every thin solid.
- A plate with `thin_prisms` gets three cells through its thickness,
  whatever the cell size: a column of prisms over every point of one of
  its two flat faces (the one with clearly more points on its rim,
  where they differ, so that the cells beside the other can follow it
  point by point). The other flat
  face carries the same triangles,
  the rim and the walls of its holes one strip per layer. The cells
  around it (a fluid with its layers, a solid, a tube through a hole,
  another swept plate) share its faces and points as at every contact.
- A tube wall with `thin_prisms` gets its three cells the same way: a
  column of prisms over every point of its outside, down to the bore,
  each row a little narrower around than the one before. The bore
  carries the triangles of the outside pressed together around the axis
  (by bore radius over outside radius), the two end rings one strip per
  layer.
- Where a tube passes through a swept plate, the strips of the plate's
  hole are part of the tube's outside, and the tube's cells stand on
  them. A strip is as wide as the edge of the hole it stands on, and
  such an edge can be a fifth of its neighbours. The corners the cells
  share on a strip lie close to the middle of each of its
  quadrilaterals, so the tube's cells there are bricks with faces
  square to their neighbours, also where the strip is much narrower
  than its row is high (over the very narrowest a column is still cut
  into sectors, `columns_cut`). The bore of the tube carries the image
  of the strips, rings of right-angled triangles narrower than they
  are high, and the points inside the fluid follow them: beside a wall
  triangle the interior is spaced at 0.8 of the triangle's mean edge,
  and at 1.2 times its shortest edge where that is less (never below
  half the mean edge). Spaced by the mean edge alone, one inner point
  faced a dozen wall points over such rings, its cell passed through
  itself and was split, and the pieces had steep faces: on the heat
  exchanger at default sizes 166 and 297 water cells inside the two
  swept tube sheets, 9 inside a sheet that is not swept. Now they are
  70 and 52. The narrowest strips are gone as well: where a rim edge
  of a plate's hole has to be split beside a close point of the tube,
  it is split as near to its middle as that point allows, not right
  beside it, which left pieces a fifth to a third as long as their
  neighbours.
- A plate with two free ends that is refused from one of them is tried
  from the other. The faces beside the far end of a plate take the
  points of the sweep, and where one of them folds over that on one
  side of the plate, the other side may do. `from` in the row of the
  plate in `swept_surfaces` says which end it started from.
- The fluid in a swept tube pays for it. Its wall is no longer meshed
  for itself: the bore has the triangles of the outside, narrower
  around the axis than along it, and the cells over such triangles have
  faces that stand askew. So that the bore does not carry that alone,
  the side a tube wall is swept from is meshed with edges a little
  shorter along the axis than around it; the row of the tube in
  `swept_surfaces` gives the aim as `start_edges` (`along_axis` 0.9
  and `round_axis` 1 on the tubes of the heat exchanger: nine tenths of
  the free length along the axis). The cells of that fluid are still
  more and less regular than with a bore meshed for itself (heat
  exchanger of the fixtures: 2.1 % of the water cells have a face above
  70 degrees, against 1.4 % with polyhedral cells in the tube walls;
  it was 3.7 % before the start side was meshed so). To keep the bore's
  own mesh, give the tubes `"mesher": "polyhedral"`.
- The body must be a plate or a tube wall as the sweep check of the
  table finds it (`sweep` of its row); thin it need not be. A body that
  cannot be swept is refused with the CAD face in the way.
- A solid is given back to the polyhedral cells when its surface cannot
  be swept as the cells need it, when the tetrahedra behind a contact
  changed a triangle of its faces, or when the tetrahedra cannot keep
  its two ends alike without more extra points than its start end has;
  the build then goes on without it.
- The report says what became of every solid asked.
  `scaffold.build.swept_surfaces` has a row per solid: `swept: true`
  with the triangles of its start face, its rim edges and its layers,
  or `swept: false` with `why`. `swept_cells` has a row per solid that
  is built: `region`, `cells`, `volume`,
  `maximum_inner_non_orthogonality` (degrees, at the faces between its
  own cells), `inner_faces_above_70` (how many of those faces are above
  70 degrees; a face is all the pieces two cells share, as in the
  solver file), `corners_left_flat` (corners of its faces that stay on
  the flat triangle because the neighbour's cells could not follow the
  exact CAD face there), and `columns_cut` with `cells_from_cuts`: a
  column of prisms is cut from its point into sectors, each a column of
  its own, where one of its cells, or the cell of a neighbour across
  it, would break a solver rule in the solver file. That file holds one
  face between two cells, so the pieces two cells share are judged as
  the one polygon they become there: a column is cut where that polygon
  would fold over on a curved wall or would be no single polygon, and at
  a tube wall point whose triangles leave a corner turned in.
  `scaffold.build.mirrored_splits`,
  `mirrored_flips` and `turned_ties` count what the tetrahedra needed to
  keep the two ends of the swept solids alike: edges split together
  with their image, pairs of edges turned together, and strip diagonals
  turned back.
- The regions of an STL have no CAD faces to sweep between:
  `thin_prisms` there is refused.

**Sizes of a large assembly.** Sizes follow `size` and the curvature as
for one body, so a model with many small tubes gives a large mesh at the
default level. The shell and tube heat exchanger of the fixtures has
about 310,000 surface triangles there and 777,000 cells; the build takes
about ten minutes and holds 4.7 GB at the peak, and
with these sizes every zone is within 0.2 % of its CAD volume with no
setting ([note](../research/mesher-memory.md)). For a
first look, raise `size.min`, `size.max` and `advanced.tolerance`
([recipe](recipes/polyhedral.md#heat-exchanger)); with a tolerance above
the default, the checks `advanced.max_wall_deviation` and
`advanced.max_relative_geometry_error` must be raised with it, and the
run says by how much.

Limits for now: the median-dual core only; no `zones`, shells,
`layers.yield_on`, opening layers or mesher `auto` with an assembly; a
region cannot be renamed, and the openings of a body made a fluid are
part of its wall patch (give them patches with the `patch.*` tools); a
file with one solid is meshed as before, as one region, whatever caps it
has; a wall thinner than a cell gets one cell across unless it is
swept.

## 2D parts

A part that is **one section pushed straight through a thickness**, and
thinner than that section is wide, is meshed in 2D: triangles in the
section, layers of quads at its walls, and that mesh pushed through the
thickness. FoehnCraft gets prisms and hexahedra, one cell thick with a
symmetry plane on either side unless you ask for more.

```sh
kofl mesh channel.step mesh                    # found to be 2D; the answer says so
kofl mesh channel.stl mesh-m --level medium    # the same from triangles
kofl mesh channel.step quads --cells quads     # quads only: hexahedra for the solver
kofl mesh duct.step section --dimension 2d     # the section of a part that is not thin
kofl mesh plate.stl mesh-3d --dimension 3d     # a thin part in 3D after all
```

`kofl mesh` takes the 2D route by itself when all of this holds:

- the file is a **STEP file of one body or an STL without names** (one
  solid; no patch map given with `--patches`, and no `NAME.patches.json`
  or `patches.json` beside the file);
- the part has two flat parallel faces and between them only walls that
  run straight across, in whatever plane it lies;
- the thickness is below the width of the section at its narrowest (the
  smallest distance between two parallel lines that hold its outline).
  A plate is thin; a straight duct, which is one section along its length
  too, is not, and stays with the 3D meshers.

The answer's `mesher.why` says what was found and names the switch.
`--dimension 2d` meshes the section of any part that is one; a part that
is not is refused with the reason (a face that is neither flat nor along
the push, several bodies in one file). `--dimension 3d` keeps the 3D
meshers. A flat part without thickness (a face in a STEP file, flat
triangles) is its own section; `mesher.why` says so, and the mesh is then
one largest cell thick, or `mesh2d.extrude.thickness`
([recipe 320](recipes/2d.md#flat-face)).

A STEP file gives the lines and arcs of the outline exactly. In an STL the
outline is a polygon: runs of four or more corners on one circle become
arcs, the rest stays straight, and the report gives how far the facets'
corners (`corner_error`) and the facets themselves (`facet_error`, the
sag of the STL) are from the outline that is meshed. The flue gas channel
of `test-fixtures/flue-gas-channel` gives the same 16 lines and 13 arcs
from either file.

### Names of the boundaries

The names are proposed, with the reason for each (`why`):

| Name | What gets it |
| --- | --- |
| `inlet` | the narrowest open end. An open end is a straight edge of the outline with a wall leaving it at right angles on either side, each longer than the end is wide |
| `outlet` | every other open end (`outlet_1`, `outlet_2` when several) |
| `walls` | the rest of the outline |
| `tube`, `tube_1` … | a hole that is a full circle |
| `vane_1`, `vane_2` … | holes of one shape that come several times, from left to right |
| `body`, `body_1` … | any other hole |

`kofl mesh` meshes with the proposed names at once and says that they were
not confirmed. To look first, or to change them:

```sh
kofl section propose channel.step channel.section.json    # + channel.section.svg, the picture
kofl section set channel.section.json named.section.json \
    --rename walls=duct --moving vane_1 --moving vane_2
kofl mesh named.section.json mesh
```

| `kofl section set` | `section.set` change | What it does |
| --- | --- | --- |
| `--rename OLD=NEW` | `{"rename": {"from", "to"}}` | another name |
| `--role NAME=ROLE` | `{"role": {"name", "role"}}` | `wall`, `inlet`, `outlet` or `symmetry` |
| `--moving NAME`, `--fixed NAME` | `{"moving": {"name", "moving"}}` | marks a body that will be moved between runs (the mark is kept in the section file and the report; moving itself comes with a later step) |
| `--join NEW=A,B` | `{"join": {"names", "to"}}` | several boundaries become one |
| `--split NAME` | `{"split": {"name"}}` | one boundary for each connected stretch: `NAME_1`, `NAME_2` … |
| `--pick NAME=X,Y` | `{"pick": {"at", "to"}}` | the edge nearest to the point becomes (part of) the boundary `NAME`; x and y in the plane of the section, as in the picture |

The changes apply in the order given; the new file is confirmed. Every
edge keeps exactly one boundary. A section file beside the part
(`channel.section.json` next to `channel.step`) is used by `kofl mesh
channel.step` when it was made from that very file; otherwise the answer
says that it was not used.

The **section file** (`"format": "koflcraft.section"`) holds the plane
(`origin`, `u`, `v`, `normal`), the thickness, the unit, the loops as
lines, arcs and curves through points, the boundaries with name, role,
`moving` and their edges, and the digest of the file it came from. Its
picture shows every boundary in its own colour with its name.

### Settings of a 2D mesh

Lengths are in the unit of the part: **metres for a STEP file**, the unit
of the STL (millimetres unless `units` says otherwise) for an STL. x and
y of a zone are the coordinates in the plane of the section.

```json
{
  "dimension": "2d",
  "size":   { "level": "medium", "min": 0.00018, "max": 0.0088 },
  "layers": { "count": 7, "first_height": 0.00035, "growth": 1.2, "none_on": [] },
  "mesh2d": {
    "walls":  { "vane_1": { "count": 12, "first_height": 0.0001 },
                "outlet": { "count": 0 } },
    "y_plus": { "target": 1, "speed": 10, "fluid": "air" },
    "zones":  [ { "shape": "wake", "behind": "vane_3", "direction": [0, -1],
                  "length": 0.2, "size": 0.004 } ],
    "cells": "triangles",
    "cells_per_circle": 34, "cells_across_gap": 6, "growth": 1.2,
    "fan_above": 60,
    "extrude": { "layers": 1, "sides": "symmetry" }
  }
}
```

| Key | What it sets | When absent |
| --- | --- | --- |
| `size.level` | `coarse`, `medium`, `fine`; each √2 finer (`--level`) | `coarse` |
| `size.max` | the largest cell | an eighth of the narrowest open end at `coarse` (without an open end: of 4 × area / perimeter of the section) |
| `size.min` | the smallest cell the size rules may ask for | a fiftieth of the largest |
| `layers.count`, `layers.first_height`, `layers.growth` | the layers of every wall | 5, 7, 10 by level; the largest cell / 25; 1.2 |
| `layers.none_on` | boundaries without layers, by name | inlets, outlets and symmetry edges have none |
| `mesh2d.walls.NAME` | `count`, `first_height`, `growth` or `y_plus` of one boundary; `count: 0` grows none; a boundary that is no wall gets layers when it is named here | the values of `layers` |
| `mesh2d.y_plus` | the first height from a y+: `target` (for every wall without its own), `speed` in m/s, and `fluid` (`air` or `water` at 20 °C) or `density` and `viscosity`; `length` is the run of the flow along the wall | not used |
| `mesh2d.zones` | zones with their own cell size: `box` (`min`, `max`), `circle` (`centre`, `radius`), `line` (`from`, `to`, `width`), `wake` (`behind` a boundary, along `direction`, default +x, for `length`; `width` defaults to 1.5 times the body); each with `size` | none |
| `mesh2d.cells` | `triangles` (with quad layers at the walls) or `quads` (quads only, [below](#quads-only)); `--cells` | `triangles` |
| `mesh2d.quads` | with `cells: quads`, how the inside is made: `blocks` (along its centre lines, free quads only in the places where a block fails) or `free` (free quads at once) | `blocks` |
| `mesh2d.layout` | with `quads: blocks`, what the blocks are laid from: `centre_lines` or `cross_field` ([the two layouts](#two-layouts-of-the-blocks)) | `centre_lines` |
| `mesh2d.cells_per_circle` | cells on a full circle: the size at a curved wall | 24, 34, 48 by level |
| `mesh2d.cells_across_gap` | cells across a gap between two walls, beside their layers | 4, 6, 8 by level |
| `mesh2d.growth` | the factor from one cell to the next, away from small cells | 1.2 |
| `mesh2d.fan_above` | a corner of a wall that points into the flow and turns by more than this angle (degrees) gets a fan of layer columns round it | 60 |
| `mesh2d.extrude.layers` | cell layers over the thickness | 1 |
| `mesh2d.extrude.sides` | `symmetry` (a 2D flow) or `walls` (the flow of the part with its real thickness); the two patches are `front` and `back` | `symmetry` |
| `mesh2d.extrude.thickness` | the thickness, in place of the part's own | the part's; one largest cell for a flat part |
| `mesh2d.extrude.first_height` | with `sides: walls` and 3 layers or more: the height of the cells at the two sides, growing to the middle | layers of one height |

A y+ gives the first height from the friction of a turbulent flat plate
(c_f = 0.026 / Re^(1/7)), with the centre of the wall cell at the y+
asked. It is an estimate: the report lists the numbers behind it
(`y_plus`), and the y+ of the solved flow decides.

Keys of the 3D meshers (`mesher`, `shells`, `zones`, `domains`,
`size.sources`, `layers.yield_on`, `layers.openings`, `resolution`,
`advanced`) are refused by name for a 2D part, and so are `--patches`,
`--mesher` and `--confirm`. `--plan` goes with a mesh of quads in blocks
only ([Look at the blocks first](#look-at-the-blocks-first)); with
triangles or free quads it is refused, with the switch to add. `mesh2d`
with a part that is meshed in 3D is refused too, with the reason why the
part is not 2D, and so is `--cells`.

### What the layers do

- **A narrow gap** keeps every layer: all layers of a column are squeezed
  by one factor until two stacks, or a stack and a wall, leave room for
  each other. `squeezed` in the report lists every stretch of wall where
  it happened with the place, the first height there and the share of the
  height that is left. The
  factor changes slowly along the wall where the wall cells are flat, so
  that a solver sees no skewed cell at the wall.
- **A sharp corner that points into the flow** (the tail of an airfoil, the
  edge of a step) gets a fan of columns; a corner turning by less than
  `fan_above`, and every corner that points into the wall, gets one column
  on its bisector. `corners` in the report lists the corners of the
  layered walls with their turn and the sectors of their fan.
- **At an open end or a boundary without layers** the stack ends on that
  edge, each layer at its height. Where such an edge runs on along the
  wall (more than 135° between them: a symmetry line in front of a plate,
  a wall that ends at a corner into the flow), the stack ends square on
  the wall instead and its side is shared with the triangles, which start
  as small as the layers there. To carry the layers on along such an
  edge, give it layers with `mesh2d.walls`.
- **On a curved wall under thin layers** the wall edges get shorter than
  `cells_per_circle` asks, down to √(2 × first height × radius): a wall
  edge is straight, and a solver needs the bend it cuts off to stay small
  against the first cell. This costs cells at small radii when a y+ of 1
  is asked.

### Quads only

```sh
kofl mesh channel.step quads --cells quads
```

`--cells quads`, or `"mesh2d": { "cells": "quads" }` in the settings, gives
a mesh without triangles: quad layers at the walls as before and quads in
the rest, hexahedra when pushed through the thickness. Sizes, layers, zones,
names and the extrude are set as for the mixed mesh.

The inside is meshed **in blocks**. The tool finds the centre lines of what
the wall layers leave (the lines half way between two walls), lays blocks
along them, and joins them to the layers node to node, so every wall and
every body keeps its own ring of layers and the grid lines run from wall to
wall. Every cell is then split once and the inside is smoothed without
folding a cell.

- **Checked cell by cell.** Every cell is measured after the smoothing. A
  cell of the blocks between 0.2 and 0.4 is flagged: `quads.blocks.flagged`
  lists the place, the least value and the count for each stretch of
  blocks, and a note says so.
- **Free quads only where a block fails.** The blocks are tried stretch by
  stretch along the centre lines. Blocks that are laid with folded cells
  (a gap thinner than the cells) are untangled first and stay when every
  cell of them comes out good. A stretch that cannot be built, cannot be
  joined to the wall layers, or leaves a cell that is folded or below 0.2
  is taken out, and its place is filled with free quads between the blocks
  that stay: triangles at twice the size, joined in pairs, and split once
  with all other cells, so the mesh is quads only and one piece. The
  report then names `blocks and free quads` as the method and lists every
  such place under `quads.free_quads`: why the blocks were given up there
  and where, its cells, its area, its share of the area of the section and
  its least scaled Jacobian. A note and the answer of the command say the
  same in a line, and `mesh.svg` shows these cells in orange.
- **Free quads for the whole part** are the last resort, when no block is
  left or the blocks cannot be joined to the layers at all (layers that end
  with their side open to the inside): the report names `free quads` as the
  method and gives the reason and the place (`quads.backup` and a note),
  and the answer of the command repeats the reason.
- **Free quads on request.** `"mesh2d": { "cells": "quads", "quads": "free" }`
  skips the blocks. `settings.json` of a run holds the key (`blocks` by
  default), so changing one word and running `kofl mesh` again with
  `--settings` gives the other mesh to compare.
- **Irregular nodes.** `quads.irregular_nodes` in the report counts the
  inner nodes with three or five cells in place of four and gives beside
  them the fewest any quad mesh of the section could have
  (`fewest_possible`: 20 for the flue gas channel; a node with six cells
  counts as two, so a mesh with such nodes can lie below it). In blocks the
  channel has 22 at every level; with free quads 253 to 379.
- **The layers are the ones asked for**: first height, growth and count,
  with every wall node on its curve. They are built two at a time, so an
  **odd count gets one layer more**, at the same first height and the same
  thickness (a smaller growth: 5 layers at 1.2 become 6 at 1.086). The
  report says so in `notes` and gives both under the boundary's `layers`
  (`asked` beside what was built). Ask for an even count to get exactly
  your numbers.
- **A wall is as fine as its sizes ask.** A block has the same count of
  cells on its two walls; where they ask differently, the finer one
  decides. A block mesh therefore has somewhat more cells than free quads
  (the channel about 10 % more), and beside a fine wall the cells of the
  inside are narrower than their size.
- **A sharp corner into the flow keeps its fan.** The cells at the tip are
  kites, with sectors of 30° to 45°, so their scaled Jacobian is 0.5 to
  0.71.
- The quads next to the layers are as long as the wall edges and as high.
  With few layers the step from the last layer to them is larger than with
  triangles (`quality.max_area_ratio`); more layers or a larger growth
  close it.

The flue gas channel gets 8,140, 14,468 and 24,980 cells at the three
levels in 75 to 78 blocks (7,428, 13,259 and 22,844 with free quads, 11,242,
19,802 and 36,034 with triangles), every cell at a scaled Jacobian of 0.59
or more, in less than a second.

### Look at the blocks first

```sh
kofl mesh channel.step plan --cells quads --plan
```

`--plan` with `--cells quads` shows the blocks and writes no mesh
(requirement PL-22). The folder gets four files, and the answer names the
picture to open and the command that meshes these blocks:

| File | What it holds |
| --- | --- |
| `blocks.svg` | the picture, with the two layouts below each other ([below](#two-layouts-of-the-blocks)); of each the edges of the blocks as dark blue lines over the cells, in every block its cells along its two directions (`18×16`; for a block beside a wall, along the wall × away from it), a dot at every inner node where three (green) or five (red) cells meet, a numbered marker in every place with free quads, the wall layers light blue, and the boundaries in their colours with their names. The lines below the picture give the counts and, for each place with free quads, its share of the area and the reason |
| `blocks.json` | the same to read by a program: every corner, edge and block, the layers of each wall, the places with free quads (below) |
| `section.json` | the outline and the names of the boundaries, as for a mesh |
| `settings.json` | every setting written out; it meshes exactly these blocks |

```sh
kofl mesh channel.step quads --settings plan/settings.json
```

The blocks shown are those of a mesh that was made with these settings and
thrown away, so the picture is exact and not an estimate: the mesh of the
second command has the same blocks, node for node. Looking first costs the
time of two meshes, one per layout (1.6 to 2.4 s for the channel). To change the
blocks, change the sizes, the layers or the zones in `settings.json` and
run `--plan` again into a new folder. The blocks cannot be edited one by
one yet (PL-23).

A mesh of blocks writes `blocks.svg` and `blocks.json` beside `mesh.svg`
as well, and the answer of the command points to them (`blocks`), so the
blocks of a finished mesh can be looked at in the same way. They hold the
layout that was meshed only; the comparison is made by `--plan`.

#### Two layouts of the blocks

`--plan` lays the blocks in two ways, each as a whole mesh with the same
wall layers and the same check of every cell (PL-19):

- **`centre_lines`**: along the centre lines between the walls. It is what
  every mesh gets unless you pick, so a mesh does not change its layout by
  itself, for example between the levels of a grid study. The one exception
  is a part whose centre lines give no block at all, such as a disc: it gets
  the blocks of the cross field, and the report says so.
- **`cross_field`**: between the lines of a cross field, the smooth field
  of directions that follows the walls. It has fewer blocks on most parts.

The answer gives the numbers of both (blocks, cells, the worst cell,
irregular nodes) and names the better one with the reason. Better means, in
this order (PL-20):

1. the worst cell: its grade first (good from a scaled Jacobian of 0.4,
   flagged from 0.2, poor below), then its value when the two differ by more
   than 0.05;
2. less of the area with free quads;
3. fewer blocks;
4. fewer inner nodes where not four cells meet.

To take the other layout, change one word in `plan/settings.json` and mesh
as before:

```json
{ "mesh2d": { "layout": "cross_field" } }
```

| Flue gas channel | Centre lines: blocks, cells, worst cell | Cross field | Better |
| --- | --- | --- | --- |
| `coarse` | 75, 8,140, 0.59 | 43, 6,580, 0.69 | cross field (worst cell) |
| `medium` | 75, 14,468, 0.66 | 42, 12,328, 0.60 | centre lines (worst cell) |
| `fine` | 78, 24,980, 0.60 | 41, 22,072, 0.55 | cross field (fewer blocks) |

The better one can change with the level, as here: for a grid study pick one
layout and keep it. Some parts have no layout from the cross field: a
rectangle and a ring between two circles (none of its lines starts
anywhere), a corner far from a right angle, and gaps finer than the field.
The proposal then says why in place of the numbers. With `cross_field`
picked, such a part is refused with that reason, and nothing is written.

A section without a corner (a disc, an ellipse, a slot with two round ends,
a rounded square) is an O-grid with the cross field, without free quads,
where the centre lines leave free quads at the rounded ends. On a disc the
centre lines give no block at all, so it gets the O-grid without the key;
the others need it ([recipe 342](recipes/2d.md#blocks-in-round-sections)).
`settings.json` holds the layout that was laid. With `centre_lines` picked
such a part keeps its free quads, and `--plan` is refused.

`blocks.json` (`"format": "koflcraft.section-blocks"`, version 2; lengths
in the unit of the part, x and y in the plane of the section):

| Key | What it holds |
| --- | --- |
| `state` | `proposal`, or `changed` when the blocks came from a blocks file |
| `section` | the section with its names, as in `section.json`: the file can be meshed by itself |
| `layout` | what laid the blocks: `centre_lines` or `cross_field` |
| `alternatives` | of a plan, the other layout: its `layout`, `laid`, and its `summary` with the same keys as below, or `why_not` when it cannot be laid; empty beside a mesh |
| `better` | of a plan, the better of the two: `layout` and `why`; `null` beside a mesh |
| `summary` | the counts: `blocks`, `flagged_blocks`, `flagged_cells` (cells below a scaled Jacobian of 0.4), `corners`, `edges`, `cells` with `cells_in_blocks`, `cells_in_wall_layers` and `cells_in_free_quads`, `free_quads` (`places`, `share_of_area`), `irregular_nodes` as in the report, `least_scaled_jacobian` |
| `corners` | every corner of a block: `at`, the `cells` that meet there, `on_boundary`. A corner also lies where a side of one block ends on the side of another (a T) |
| `edges` | every piece of a block side between two corners: its `corners`, its `cells`, the `blocks` it belongs to, what lies `across` it (`block`, `wall layers`, `free quads` or `boundary`) and its `points` from corner to corner |
| `blocks` | every block: its four `corners` (counter-clockwise), its `sides` (the edges of each of the four sides, in the order of the corners), its `cells` along sides one and three and along sides two and four, its `pattern` (`along` or `across` the centre line, or `along the lines of the cross field`), its `part` (`beside a wall`, `kite`, or `patch` of the cross field), the `stretch` of the centre lines it belongs to, its `least_scaled_jacobian` and its `grade` (`good` or `flagged`) |
| `wall_layers` | per boundary with layers: `count`, `first_height`, `growth`, `height`, and `asked` when the count was changed |
| `free_quads` | every place with free quads, numbered as in the picture: `why`, `at`, `also`, its box (`from`, `to`), `cells`, `area`, `share_of_area`, `least_scaled_jacobian` |

The flue gas channel at the level `coarse`: 75 blocks with 124 corners
and 203 edges, 4,864 of the 8,140 cells in blocks and 3,276 in the wall
layers, no free quads. The slot with a rounded end of
`test-fixtures/slot-rounded-end`: 4 blocks and one place with free quads
on 8.8 % of the area, at the rounded end
([recipe 325](recipes/2d.md#block-proposal)).

**Set the cells of single blocks by hand.** The file can be given back:

```
kofl section set-blocks plan/blocks.json plan2 --cells 4=40x4   # look at plan2/blocks.svg
kofl mesh plan2/blocks.json out
```

`4=40x4` gives block 4 of the picture 40 cells along its text and 4 across;
`--cells` can be given several times. Blocks that share an edge share its
cells, so the number runs through the whole row of blocks, and the answer
lists every block that changed. The numbers are even; an odd one gets one
cell more. A block given the cells it has already is held at them. `plan2` is a plan like the first one, and `plan` stays as it is.
A change is refused, and nothing written, when a block would get a folded
cell or one below the quality limit, or when the number does not fit the
corners of the walls; the answer says which block and why.

**Move a corner by hand.** The corners have blue numbers in the picture,
and a ruler is below it:

```
kofl section set-blocks plan/blocks.json plan2 --move 28=-0.01,0.005
```

moves corner 28 by -0.01 in x and 0.005 in y, in the unit of the part, from
where the picture shows it. A corner inside is held exactly there; the
smoothing moves everything around it. A corner on a wall slides along the
wall to the nearest place and stays between the corners beside it; it can end
a little further on, where the wall layers have a node. One that lies in a
corner of the wall stays. The blocks keep their cells (`--cells` changes them,
also in the same command), and the answer says under `moved` where each corner
went. A move that would spoil a block is refused like a number of cells.

**Split a block, or delete one.**

```
kofl section set-blocks plan/blocks.json plan2 --split 4=across --delete 14
```

`4=across` cuts block 4 in two by a line across its text in the picture,
`4=along` by one along it, in the middle or at a share of the length
(`4=across:0.3`), always at the nearest second line of its cells, so each part
has two cells at least. The cut ends on the sides of the block; the blocks
beside it stay whole. `--split-row 4=across` runs the cut on through every
block of the row, until it meets a wall, a place with free quads or a corner
where a line of the blocks goes on already. The first part keeps the number and the second gets the
next one after all others. The mesh stays the same until the parts get cells
or corners of their own. `--delete` takes a block out: free quads fill its
place, and the blocks after it move up by one number. All numbers of one
command are those of the picture it starts from; the answer lists the parts
under `split`.

The sizes and wall layers are those of the `settings.json` beside the
file, or of `--settings FILE`. With other sizes (`--max-size`, or the
settings edited) the blocks keep their lines: the cells set by hand stay,
all others follow the sizes. In the file, `by_hand` of a block holds its
numbers set by hand, `start` of the corners, edges and blocks is where the
mesher lays them from (at twice the size of the cells, before the mesh is
smoothed), `asked` the cells the sizes asked for along an edge, `held`
whether an inner corner was moved by hand and `on_wall` whether a corner lies on the wall layers or the boundary. These
keys are the mesher's own: change the blocks with the command. Files of
version 1 are not read; write them again with `--plan`.

### What the report says

`report.json` of a 2D mesh (`"mesher": "2d"`), lengths in the unit of the
part:

| Key | What it holds |
| --- | --- |
| `section` | plane, thickness, loops, where the outline came from (`recognised` for an STL), and every boundary with name, role, `moving`, length and its layers |
| `sizes` | the largest and smallest cell and what they were taken from (`basis`) |
| `cells` | `triangles` or `quads`, as asked |
| `quads` | of a mesh of quads only: the `method` that made the inside (`blocks`, `blocks and free quads` or `free quads`); the `layout` of the blocks (`centre_lines` or `cross_field`); `blocks` with their `count`, the `stretches` of centre line they lie along and the `flagged` stretches (place, least scaled Jacobian, cells); `free_quads` when some places of a block mesh have free quads: their `share_of_area`, their `cells`, and the `regions`, the largest first, each with `why` and `at` (the first reason found there; further ones under `also`), the box it lies in (`from`, `to`), its `cells`, `area`, `share_of_area`, `least_scaled_jacobian` and the `stretches_taken_out`; `backup` with `why` and `at` when the blocks were tried and the whole inside got free quads; the pairs of triangles joined and the triangles left single before the split (free quads), `irregular_nodes` (inner nodes with three, five or another number of cells, their `total`, and the `fewest_possible` for this section) and what the smoothing did; `null` otherwise |
| `mesh` | cells, triangles and quads in the section, the area meshed, the cells of the pushed mesh |
| `extrude` | layers over the thickness, the sides, the thickness |
| `quality.gate` | `passed`, `passed with flagged cells` or `poor cells` |
| `quality.quad_scaled_jacobian`, `quality.triangle_shape` | per kind of cell: the least value with its place, the mean, and how many cells are good (0.4 and above), flagged (0.2 to 0.4) and poor (below 0.2). The triangle shape is 1 for an equilateral triangle |
| `quality.min_triangle_angle_deg` | the smallest angle of any triangle |
| `quality.max_non_orthogonality_deg`, `…_at` | the largest angle between the line joining two cell centres and the normal of the face between them, as a solver measures it, with its place |
| `quality.max_wall_non_orthogonality_deg`, `…_at` | the same at the wall faces of the layer cells: the line from the cell centre to the face centre against the wall normal |
| `quality.max_skewness`, `…_at` | how far that line misses the middle of the face, against the distance of the centres |
| `quality.max_area_ratio` | the largest ratio of the areas of two neighbouring cells |
| `squeezed`, `corners`, `y_plus`, `notes` | where layers were squeezed, the corners with their fans, the numbers behind a y+, and what to know about the choices |

A mesh with a folded cell is never written: the build stops and names the
place. An outline that does not close, or that crosses itself, is refused
with the place as well.

`mesh.svg` shows the mesh with the layer cells tinted and every boundary
in its colour; in a mesh of blocks the free quads of the places where a
block failed are orange, with a line below the picture that says so, and
`blocks.svg` shows the blocks themselves
([Look at the blocks first](#look-at-the-blocks-first)).
MurmelCraft opens `foehncraft.vtkhdf`.

### Limits of this step

- The blocks of a mesh of quads are laid by the tool alone. They can be
  looked at before a mesh is made (`--plan`) and picked from two layouts;
  the editing of single blocks is not built yet (requirement PL-23), so
  the blocks of a layout change only with the sizes, the layers and the
  zones. The proposal is two meshes made and thrown away: it is exact, and
  it takes as long as they do. Places that get free quads today: a
  rounded end of a region (the closed end of a slot), blocks between bodies
  so close that they are thinner than a cell at twice the size and do not
  come out good when untangled (above the slat of a wing), and a place the
  layout leaves without a block (under the main element of that wing). The
  whole part gets free quads where layers end with their side open to the
  inside (a plate on a symmetry line). A blocking that fails is not laid a
  second time with finer centre lines (PL-21): measured, that leaves the
  same places failing, and untangling is what is tried instead.
  Moving bodies (move, turn, reshape with the mesh following) and the
  combined mode are later steps (PL-16, PL-25 to PL-33).
- A mesh of quads only takes an even count of layers; an odd count gets
  one more.
- A sharp tip gets a fan; the split into two stacks is not built. The
  thin first cells of a fan reach a skewness of 0.8 to 0.9 in the mixed
  mesh.
- `front` and `back` are symmetry planes or walls; a periodic pair is not
  built, and neither are periodic or interface roles in the section.
- One fluid region. Names of an STL with several named solids, or of a
  MurmelCraft surface file, are not carried into the section: such a file
  goes to the 3D meshers unless `--dimension 2d` is given, and then the
  names are proposed anew.
- An STL outline that is neither line nor arc stays the polygon of its
  facets.
- DXF files and lists of points are not read yet.

## Mesher auto

`--mesher auto` (`"mesher": {"default": "auto"}`) meshes the pipes of a
domain with hexahedra and the rest with polyhedra, in one conformal mesh:

1. the domain is split into regions along the flow from the inlets to the
   outlets (as `regions.propose` does, see
   [research/sweep-fill.md](../research/sweep-fill.md)); a region that is a
   pipe of one section (round, rectangular, or a transition between them)
   is a sweep;
2. each sweep is filled with an O-grid (an H-grid for rectangular sections)
   along the flow, with `mesher.sweep.cells_around` cells around and the
   wall layers of `layers`; a sweep that meets the rest of the domain ends
   at a flat cut;
3. the rest (boxes, junctions, the parts behind the cuts) is meshed with
   polyhedra and the sizes of `size` and `advanced`, as a polyhedral mesh
   is; the cut faces keep the pipe's spacing, and the two meshes share
   their points there.

The whole mesh has one layer stack, the one of `layers`. When no part of
the domain fits a sweep, or the polyhedra cannot be built or joined, the
whole domain is meshed polyhedral and the result says why
(`mesher.made`, `mesher.why`); `kofl mesh` never hands over a part of a
mesh. A domain without an inlet and an outlet has no flow to sweep along
and is meshed polyhedral.

### The plan

Every auto run writes its plan beside the mesh, and `kofl mesh GEOMETRY
OUT --plan` writes only the plan (no mesh; on the Manifold 12 s instead of
20 s):

- `plan.svg`, a picture of the domain from four sides: blue regions get
  hexahedra, orange ones polyhedra, each with its number, and a line per
  region with its share of the volume and, for a pipe region that is not
  swept, why;
- `plan.json`, the same as a table (`regions`: number, kind, volume share,
  centre, mesher, hexahedra);
- `settings.json` with `mesher.regions` filled in for every region.

To change the plan, edit `mesher.regions` in that `settings.json` (a pipe
region `sweep` or `polyhedral`) and run `kofl mesh GEOMETRY NEW_OUT
--settings OUT/settings.json`. Unchanged, these settings build the same
mesh as auto without them. A number the plan does not have, or `sweep` for
a region that is not a pipe, is refused. With `--paraview` the plan also
comes as `plan.vtu` (the surface with the cell data `Region` and
`Hexahedra`) for MurmelCraft or ParaView. `--plan` does not mesh the
polyhedra, so whether they join is checked when meshing.

`auto` does not take `shells`, `layers.none_on`, `layers.yield_on`, a core
other than `median_dual`, or the Voronoi and hex-core keys of `advanced`
yet; they are refused with their key. The estimate (`--check`) counts the
polyhedral mesh of the whole domain.

## Block topologies

A block topology (`koflcraft.block-topology`, written by `block.template`
and changed with the `block.*` tools, [block-mesher.md](block-mesher.md))
is a geometry of its own: it holds the blocks, their cell counts and
spacings, and the patches with their roles. `kofl mesh` meshes it with the
block mesher:

```sh
kofl call block.template --input template.json   # writes elbow.json
kofl mesh elbow.json mesh                        # foehncraft.vtkhdf and the JSON files
kofl mesh elbow.json mesh-2 --settings mesh/settings.json
```

The default grid is variational (maintainer card, 2026-12-05):
transfinite interpolation, then the fold-free variational smoother, which
moves every node off the boundary, block corners and edges included,
toward orthogonal cells with the edge spacing and orthogonal grid lines
with the first spacing kept at the walls
([research/block-smoother-benchmark.md](../research/block-smoother-benchmark.md)).
`mesher.block` picks another algorithm, for example
`{"mesher": {"block": {"kind": "elliptic", "wall_sliding": true}}}` for
the elliptic grid of the [gallery](gallery/block.md) or
`{"mesher": {"block": {"kind": "tfi"}}}` for a quick look. When the
default grid cannot be built (a folded cell), the grid is TFI, the result
says why (`mesher.why`) and `settings.json` names TFI; an algorithm that
`mesher.block` names is never replaced. `--paraview`
adds `volume.vtu` and `--gmsh` adds `mesh.msh`. A topology without a wall
patch has no wall spacing to keep: its default grid is variational
without the wall terms, and the result says so. A sector whose cut faces
are a periodic pair is written as one sector; `{"output": {"full_part":
true}}` writes the whole part instead (`full_part` in the report).

A smoother that runs longer than half a minute prints a progress line on
standard error every 30 seconds (the MCP server does not):

```text
progress: smoothing step 250 of at most 1000 (25 %), 10 min so far, at most 30 min to go, no corner folded
progress: smoothing done after 1000 steps in 28 min
```

"At most" because the smoother may stop before `mesher.block.max_iterations`
(20,000 unless set) once its energy settles. Standard output keeps only the
result, so `kofl mesh head.json mesh 2> progress.log` puts the progress in a
file that `tail -f progress.log` follows.

The settings of a topology take only `mesher` and `output`. To change the
cells, edit the topology (`kofl call block.set_count`,
`block.set_distribution`, `block.move_vertex`) and its patches
(`block.set_patch`); `--level`, `--min-size`, `--max-size`, `--patches`,
`--plan` and the keys `size`, `layers`, `shells` and `advanced` are refused
for a topology, naming the tool that sets them.

### Proposed blocks: `--mesher block --plan`, then `--confirm`

You do not have to write the topology of a pipe-like part by hand.
`--mesher block` on a surface (a closed STL or a MurmelCraft `.vtkhdf`
with an inlet and an outlet, or a closed tube without openings) proposes
the blocks, and you confirm them
before anything is gridded (automatic rough blocking, BS-22 to BS-36,
[research/automatic-rough-blocking.md](../research/automatic-rough-blocking.md)):

```sh
kofl mesh duct.stl plan --mesher block --plan    # proposes, writes no mesh
# open plan/blocks.svg
kofl mesh plan/blocks.json mesh --confirm        # confirms and grids
```

The first command writes the plan folder:

- `blocks.svg`, the picture to look at: the part from four sides with the
  block edges drawn on it (solid where in view, dashed behind the
  surface), each region with its number and a line under the views: its
  blocks, its layout, its quality, the other layouts it could have, or why
  it is not blocked. Blue is blocked, yellow is blocked but below the good
  quality limit (flagged for you), orange is not blocked;
- `blocks.json`, the block topology with the state `proposal`
  (`confirmed: false`);
- `proposal.json` (`koflcraft.block-proposal`), every number: per region
  the layout, its alternatives, where the blocks break (start and end of a
  bend, every 30° of it, start and end of a change of section) and the
  numbers of the quality gate;
- a copy of the surface and `patches.json`, which the topology's wall
  surface reads, so the folder can be moved as a whole;
- `settings.json` with every choice written out.

Each region is checked on a trial grid that is not written (`block.check`,
the variational smoother without a folded cell, the smallest scaled
Jacobian: 0.4 and above is good, 0.2 to 0.4 is kept and flagged, below 0.2
the layout is not kept). Today pipes are blocked: straight pipes, bends,
reducers, square to round transitions and square ducts with a mitre,
pipes with any other section that keeps its sharp corners along the way
(a half round, a quarter round, an L-shape, a slot), a tube that
closes on itself (a ring, a coil), which has no inlet and no outlet,
a sector of a part of revolution between two symmetry planes, and one
passage of a vaned wheel whose two cut faces are a turned periodic pair
(a ring round the vane, H blocks beside it, stacked from hub to shroud;
`patch.propose` pairs its cut faces from the bare surface). The hub and
the shroud of the passage may be straight (an axial wheel) or curved from
along the axis to outward (a radial wheel, whose outlet on the rim
`patch.propose` offers as an opening); its cut faces are planes through
the axis or curved faces that follow a swept-back vane. From hub to
shroud the passage has at least as many cells as from cut face to cut
face past the vane, and with `layers.first_height` it gets wall layers on
the vane, the hub and the shroud: the ring round the vane takes the cells
that grow from the first height through its thickness, the lines that
leave the ring go on from its last cell, and the edges from hub to shroud
grow from both ends ([meshing guide](meshing-guide.md)).

A region's section layouts are:

| Layout | What it is | For |
|---|---|---|
| `ogrid` | the O-grid of the pipe template: a core block and four ring blocks | round sections, and a square that rounds off |
| `h_block` | one block | sections with four sharp corners |
| `cross_field` | the blocks a boundary-aligned cross field cuts the section into (singular points where three or five blocks meet, lines from them to the wall) | every section whose sharp corners stay the same along the pipe; the only layout where the two templates have none |

Every layout a region can have is measured on the trial grid, and the one
with the best quality is recommended. A template (`ogrid`, `h_block`)
keeps its place unless `cross_field` is better by more than 0.05: a round
pipe keeps the O-grid of the pipe template (0.81; the cross-field layout
reaches 0.85, inside the margin), a slot gets the cross-field layout,
whose core is as long as the slot (0.80 against 0.50). The lines of a
cross field bend beside a curved wall, and the block edges follow them as
curves. Junctions other than a round T, chambers and bodies in the
flow are not blocked yet; they are listed with the reason, the picture
shows them orange, and the result says that the proposal is not a whole
blocking (`mesher.made`, `mesher.why`).

**A coil or a ring without openings.** A part whose patch map has walls
only (`kofl call patch.propose` writes such a map for a bare STL without
openings) is blocked when it is one closed tube. Its line in the picture
reads `pipe that closes on itself`: the blocks run once round the loop
and the last ones end on the first, so the mesh has the wall as its only
boundary. Inside, the part's scaffold is cut open at one section, the
flattest of 24 sections of the loop, and the stations start and end
there; `proposal.json` has the cut under `closed_loop` (`section_area`,
`cut_tetrahedra`) and marks the region `closed`. A coil that does not
lie in a plane would close its O-grid with a twist; the twist is spread
evenly along the loop (`loop_turn_deg`: 175° on a coil of five lobes
that is 35 diameters long, half a degree per station, which leaves the
quality of the pipe template, 0.81). A part without openings that has no
loop, such as
a pipe whose caps are walls, is refused at once: set an inlet and an
outlet with `patch.set_role`. `--mesher auto` and `regions.propose` still
need an inlet and an outlet.

**A round T-junction.** Two round pipes, a main pipe that runs straight
through and a branch that meets it at a right angle, are blocked whole by
a template (`tee_ogrid`; recipe 293), as a full part or as a half model cut by the
plane through both axes (its cut face has the role `symmetry`). The radii
and the axes are read from the rims of the three openings (two inlets and
an outlet, or an inlet and two outlets). The half has 27 blocks, the full
part 54: an O-grid with an H-core in every arm, the core of the branch
standing on the core of the main pipe. The corners at the wall are moved
onto the wall of the surface, so the edge between the pipes may be sharp or
rounded, up to half a branch radius. `proposal.json` has the axes, the radii
and `half_model` under `tee`; the region's kind is `tee`. A T with a step or a
taper, an oblique branch, a branch wider than the main pipe or square pipes
keep the region route: their straight arms are blocked, the junction is not.

**A sector of a part of revolution.** A part cut out of a body of
revolution between two planes through its axis (a bowl, a chamber), with
its two cut faces given the role `symmetry` and no inlet or outlet, is
blocked round its axis. On a bare STL `kofl call patch.propose` finds
the two cut faces and writes them as `symmetry_1` and `symmetry_2`
(recipe 187). The axis is the line the two cut planes meet in.
The stations are the meridional sections at equal angles from one cut
face to the other; they may change round the axis (a bowl with bumps on
its wall) as long as they keep the same sharp corners. The layout of the
first section (one block for four corners, else the cross-field layout)
is carried round the axis in pairs of segments that turn at most 90°
together. Where the section touches the axis, each block there is split
into a kite at the axis and two blocks outside it, so that no block
collapses on the axis; every cell is a hexahedron. The cells along the
turn are counted on the outer arc. Its line in the picture reads `sector
blocked round its axis`; `proposal.json` has the axis and the angle under
`sector`, and the region `section` (`corners`, `on_axis`). Each cut face
ends on its symmetry patch (one patch for both works too, but a flow
solver wants a symmetry boundary flat). A fillet counts as a corner of the section (a
turn of more than 60° within 5 % of the perimeter, its anchor where half
the turn is reached): the section is laid out as if the fillet were the
sharp corner where the straight walls beside it meet, and the wall gets
no clustering of cells along it. Such a section also gets the layout
`cross_field_ring`, a ring of thin blocks along the wall whose inner side
has the cell spacing of its wall side, so that the wall spacing holds on
the fillet too. With `layers.first_height` set, a layout whose tallest
wall cell is more than 2 times smaller than another's is recommended
before it; that is the ring on a filleted bowl (tallest wall cell 0.020
for 0.01 asked, against 0.22 for the plain layout). A section that rounds
off completely (two fillets that meet) gets no layout and is listed as
not blocked with the reason. A half model of a part of revolution (one
cut face through its axis, role `symmetry`) is blocked the same way
through half a turn: the axis is the line in the cut plane that its
walls turn about, found from the walls, and `proposal.json` names it
(`sector.half_model`, `sector.axis_point`, `sector.axis_direction`,
`sector.revolved`, the share of the walls that is a surface of
revolution about it). A part that is a half model all the same but
whose walls are round about the axis for less than half (bumps or
pockets over most of the wall) is refused, and the refusal gives the
best line it found; name the axis in the settings instead,
`"mesher": {"axis": {"point": [0, 0, 0], "direction": [0, 0, 1]}}`, a
line in the cut plane (within 1° and 1 % of the part's size; it is laid
into the plane), and the part is blocked round it (`sector.axis_from`:
`settings`; recipe 206). A whole part of revolution (no opening, no
symmetry face, no hole through it: a bowl, a tank) is blocked the same
way through a whole turn that closes on itself (`sector.whole_part`,
`closed` and no `ends` in its region): its axis is the line its walls
turn about, anywhere in space, under the same rule of half the walls, or
the line `mesher.axis` names (a ball, deep bumps, a pocket on one side
that pulls the walls' line off; recipe 209). A ring or a coil stays a
closed tube and refuses the key. A sector or a half of a ring, whose section does
not reach the axis, is blocked the same way (`section.on_axis` is
`false`); a section without corners, a round one, gets the O-grid of a
round pipe. `patch.propose` does not find the cut faces of a ring: give
them the role `symmetry` with `patch.set_role` (recipe 204).

**The confirm step.** `kofl mesh plan/blocks.json mesh` refuses a proposal
nobody has confirmed (BLOCK002) and names its picture. `--confirm` is your
confirm: it grids the proposal and leaves `blocks.json` as it was. A
proposal that blocks only part of the domain is not gridded by `--confirm`
(its grid would be a mesh with holes); mesh such a part with `--mesher
auto`. `kofl call block.confirm` writes a confirmed copy of the topology
instead, which `kofl mesh` grids without the flag and which you can edit
first with the `block.*` tools like any topology; with `incomplete: true`
it also confirms a partial proposal, whose mesh then says that it holds
the blocked regions alone.

**Another layout.** Where a region has a real choice, its line in the
picture names the other layouts with the quality each reached (`other
layouts: cross_field (0.85)`). Set it in the plan's settings and propose
again; a layout set there is taken as set, and no other is measured:

```sh
# in plan/settings.json: "mesher": {"layouts": {"0": "ogrid"}}
kofl mesh duct.stl plan-2 --plan --settings plan/settings.json
```

The settings keys of a proposal are `size.level` (or `--level`: 16, 24 or
32 cells around a section), `mesher.sweep.cells_around` and
`core_fraction`, `layers.first_height` with `layers.growth` (the wall
spacing of the block edges; uniform edges without), `mesher.layouts` and
`mesher.axis` (the axis of a half model or a whole part of revolution,
named by hand).
In a sector the block at the axis takes cells as long as the cells
beside it, and `core_fraction` is only its largest share of a side.
Keys and flags of a mesh (`size.min`, `output`, `--gmsh`, …) are refused
for a proposal, naming where they belong; pass them when gridding.

**The wall spacing a region got.** The wall spacing is set on the block
edges that leave the wall, and the grid generator holds it on every grid
line between them: each line keeps the spacing the interpolation gave
it, mapped smoothly so that its cell at the wall is the edges' one, so a
block that is thicker in its middle than at its ends (under the arc of a
half round, along the flat sides of a slot) keeps the first cell as
asked. With a wall spacing asked for, `proposal.json` gives per
region what the trial grid reached (`gate.wall_spacing`: `asked`,
`median`, `largest`; for 0.005 the half-round duct's wall cells are
0.0049 to 0.0051 tall), and the region's line in the picture says so when
a wall cell is more than 1.5 times as tall as asked (`wall cells up to
… tall (… asked)`). An edge from wall to wall has the two-sided law,
which makes both end cells as asked (the L-shaped duct: median 0.0050,
largest 0.0055 after the variational smoother, for 0.005).

**Skewed cells.** `proposal.json` also gives per region the largest
skewness of the trial grid as a flow solver measures it
(`gate.max_skewness`: how far the line between two cell centres misses
the centre of the face between them, over their distance; the number
`foehn mesh` reports) and the largest growth from a cell to its
neighbour (`gate.max_growth`). They do not change the verdict. The
region's line in the picture ends with `skewness up to … (a solver warns
above 0.9)` when a face is above 0.9. Thin wall cells that are much
longer along the sweep or the turn than they are tall are the usual
cause; a finer level (`--level medium`, `--level fine`) shortens them.

## From an assistant

The MCP server has the same command as the tool `mesh.build`: `geometry`,
`output`, and optionally `patches`, `settings`, `level`, `mesher`,
`min_size`, `max_size`, `handoff`, `paraview`, `gmsh`, `plan` and
`confirm` ([tools.md](tools.md)). An assistant proposes a blocking
(`block.propose`, or `mesh.build` with `mesher: block` and `plan`) but
does not confirm it on its own: before `block.confirm` or a `mesh.build`
with `confirm` runs, the server asks you through the client; a client that
cannot ask gets TOOL009 with the command you run yourself
([m1-usage.md](m1-usage.md#approvals-ag-15), policy `confirm_blocking`).

## Merging cells across poor faces

A face whose two cell centres lie almost in its plane (non-orthogonality
near 90 degrees) is hard on a finite-volume solver. With

```json
{"advanced": {"merge_cells_above": 80}}
```

`kofl mesh` merges the two cells of every interior face above 80 degrees
into one polyhedron, worst face first, where that makes the faces around
them better; no point moves. A merge that would make a cell fail the
solver rules, or a face worse than the worst before, is not kept; a cell
next to the pair that makes a merge fail may join it, up to four cells in
one. Two wall layer cells are never merged with each other. The setting
is off by default and works with the median dual and hex cores
(`mesher.core: voronoi` refuses it).

- The report lists the outcome under `merged_cells`: merges and cells
  removed, the interior faces above the angle and the worst angle before and
  after, the refusals, and the 20 worst faces left with their place.
- Merging removes poor faces; it does not move them. Where a pocket is
  full of squeezed cells (a narrow dead-end gap), faces above the angle can
  remain; the report says where.

## Feature lines: follow only the lines worth keeping

By default the wall mesh follows every edge of the surface sharper than
`advanced.feature_angle` (30 degrees). On a surface with facet noise, narrow
rings or chamfers that is too many lines, and the build stops. With

```json
{"advanced": {"feature_lines": true}}
```

`kofl mesh` first proposes which lines to keep (sharp, long and connected;
see requirements FE-01 to FE-06) and follows only those, the borders of the
openings and the borders between patches. Every other line is meshed over.
The setting is off by default.

To look at the lines first and mark some by hand, prepare the surface
file with the `edge.*` tools ([feature-lines.md](feature-lines.md)); a
prepared file is meshed with its own marks and needs no setting.

- The report lists the outcome under `scaffold.build.feature_lines`: the
  number of candidate and kept lines, every relaxed line with its reason, and
  the small features (short lines, narrow faces, thin gaps, thin walls) with
  the action taken.
- A thin gap narrower than a cell that ends blind (a clearance groove at a
  valve stem guide, a blind slot) is capped: a flat wall closes its mouth
  before meshing, so no cells of a fraction of its width are needed
  (`capped_gaps` in the report: place, width, removed and cap area). A gap
  open at both ends is never capped. `feature.small` with `relax` keeps a
  gap open.
- Other thin gaps get three cells across. A gap thinner than three of the smallest
  cells stops the run before any meshing and is named with its number, its
  size and the cell size that would resolve it. Allow that size with
  `advanced.thickness.min_size`, or close the gap in the geometry.
- A narrow ring between sharp lines (a chamfer, a valve seat, a step
  narrower than a cell but at least as wide as the smallest cell allowed in
  gaps) keeps its lines: the wall there gets cells of the ring's width and
  the wall layers taper to 5 percent of the width at the ring's lines, so
  they do not fan into the corner of a small step (`resolved_ring_edges`,
  `narrowest_resolved_ring` and `layers_limited_at_rings` in the report).
- Across a relaxed sharp line the wall mesh cuts the corner by up to half a
  local cell; the wall deviation check allows that much with this setting.
- An opening up to 0.01 percent of its size out of plane (single-precision
  STL) is laid flat for every build.

## The run report

Every polyhedral run writes one TOML file a person can read (FE-10,
FE-11, HEAL-10). A built mesh has it beside the solver mesh as
`<mesh>.report.toml` (`foehncraft.report.toml`); a run that fails writes
`OUT.report.toml` beside the output directory `OUT` (which is not
created), replacing the report an earlier failed run left there. Block
meshes and the sweeps of `--mesher auto` write no run report yet.

| Key | What it says |
| --- | --- |
| `outcome`, `surface_blake3`, `marks` | meshed or failed; the BLAKE3 of the input file; where the lines came from (the surface file, the automatic proposal, or every edge over the feature angle) |
| `[mesh]` | cells, interior faces, worst non-orthogonality and skewness, faces over 70° and 80° |
| `[[small_features]]` | by number (the surface file's when the file lists them) and place: kind, size, action and cell size, set by hand or not; `cell_size_reached` (median cube root of the core cell volumes within the feature's size), `wall_layers` there, and `near`: the cells within two cell sizes, their worst non-orthogonality and skewness and faces over 70° and 80° |
| `[[poor_places]]` | up to 20 places with faces over 70° farther than two cell sizes from every small feature, worst first |
| `[[lines]]` | per marked line: a kept line `follows` when its points and segment middles lie within twice the chord tolerance of a mesh edge; a relaxed line gets the largest distance of the mesh boundary from it |
| on failure | `code`, `message`, `after_stage` (the last stage that finished), the place the message names (`at`) and the `nearest_small_feature` and `nearest_line` by number, with all small features of the file |
