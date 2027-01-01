# Polyhedral meshes

Part of the [Recipes](../recipes.md): short command sequences for the
polyhedral mesher of `kofl mesh` and the tools around it. The command and
its settings are described in [mesh.md](../mesh.md), the mesher in
[nonconvex-duct.md](../nonconvex-duct.md);
pictures of complete cases are on the gallery page
[Polyhedral and layered meshes](../gallery/polyhedral.md). `kofl` is
`target/release/kofl`; every tool reads one JSON file, and outputs must
not exist yet (IO005: rename or delete
the old one, or add `--overwrite`).

| # | Recipe |
|---|---|
| 30 | [Mesh a closed STL with two pipe ends](#bare-stl) |
| 57 | [Name walls and keep flush openings](#named-walls) |
| 60 | [Choose how layers meet a flat wall](#layer-ends) |
| 62 | [Propose patches and write a FoehnCraft skeleton](#propose) |
| 64 | [Refine where you say](#grading) |
| 70 | [Add a baffle or a plate](#shells) |
| 146 | [Give a rotor its own cell zone](#zones) |
| 247 | [Mesh a fluid and a solid in one mesh](#domains) |
| 249 | [See how the bodies of a STEP assembly touch](#bodies) |
| 252 | [Mesh a STEP assembly of solids and fluids](#assembly) |
| 253 | [Mesh the flow inside a housing drawn as metal](#flow-space) |
| 254 | [Mesh a shell and tube heat exchanger with its materials](#heat-exchanger) |
| 256 | [Mesh the air side and the water side of an assembly](#flow-assembly) |
| 290 | [Keep the wall layers when you refine the inside](#same-layers) |
| 352 | [Check that the wall layers kept their height](#layer-heights) |
| 362 | [Set the layers at each inlet and outlet](#opening-layers) |
| STEP | [Mesh a STEP part on its exact faces](#step) |

---

<a id="bare-stl"></a>
## 30. Mesh a closed STL with two pipe ends

```
echo '{"surface": "part.stl", "output": "ports.json"}' > detect.json
kofl call patch.detect_ports --input detect.json
kofl mesh part.stl mesh --patches ports.json
```

Look at `result.detection.candidates` first: the two best caps become
inlet and outlet; pass `"inlet"` and `"outlet"` (candidate ids) to swap or
pick others. The default level `coarse` is for a first look; `--level
medium` or `fine` refines, and `layers.count`, `layers.first_height` and
`layers.growth` in a settings file set the layers. `kofl --check mesh
...` gives the estimate (cells, memory, files) without building. Gallery [30](../gallery/polyhedral.md#bare-stl).

<a id="named-walls"></a>
## 57. Name walls and keep flush openings

A patch map may hold any number of wall patches, one inlet and one
outlet. Make one from the STL's solids with `patch.init`, then move facets
with `patch.select_plane`, `patch.select_box`, `patch.select_normal` or
`patch.grow`, and set roles with `patch.set_role`. An inlet or outlet
flush with its wall (a burner disc) grows layers like the wall. Every name
reaches FoehnCraft as its own boundary. Gallery
[57](../gallery/polyhedral.md#furnace).

<a id="layer-ends"></a>
## 60. Choose how layers meet a flat wall

In the settings, for a planar wall patch:

```
{"layers": {"none_on": ["sides"]}}    // no layers there; the other walls' layers run into it
{"layers": {"yield_on": ["sides"]}}   // its layers stay; crossing layers run through them
```

A patch can't be in both. Without either, the layers of two walls mitre
at their corner. Gallery [60](../gallery/polyhedral.md#furnace-variants).

<a id="propose"></a>
## 62. Propose patches and write a FoehnCraft skeleton

```
kofl call patch.propose --input propose.json    # {"surface": "part.stl", "output": "proposed.json"}
kofl call patch.rename --input rename.json      # {"surface": ..., "patches": "proposed.json", "from": "opening_1", "to": "inlet", "output": ...}
kofl call patch.set_role --input role.json      # {"surface": ..., "patches": ..., "name": "inlet", "role": "inlet", "output": ...}
kofl call bc.skeleton --input skeleton.json     # {"surface": ..., "patches": "patches.json", "output": "case.toml"}
```

`patch.propose` splits the STL at feature edges, says what each face is
(plane, cylinder, ...) and lists in `needs_role` the patches still
without a role. The two cut faces of a sector (a bowl cut to one eighth
round its axis) come out as `symmetry_1` and `symmetry_2` with the role
symmetry ([recipe 187](block.md#propose-sector)). `case.toml` has one `[boundary.<patch>]` per patch with
its FoehnCraft type and a TODO for each value. Gallery
[70](../gallery/polyhedral.md#pipe-shells).

<a id="grading"></a>
## 64. Refine where you say

```json
{"settings": "mesh/settings.json", "output": "graded.json",
 "source": {"kind": "datum", "name": "probe", "size": 0.25, "distance": 1,
            "shape": {"type": "sphere", "centre": [0, 0, 32], "radius": 1}}}
```

```
kofl call grading.add --input probe.json     # grading.list, grading.remove by name
kofl mesh part.stl mesh-graded --settings graded.json
```

A `datum` (point, segment, plane, box, slab, sphere, cylinder, cone) holds
`size` within `distance` and grows away at the build's rate; a `region`
(box, slab, cylinder) holds `size` inside. Without `settings` the tool
starts from none (all automatic). The build report's `grading`
object gives the achieved cell sizes per source.

<a id="shells"></a>
## 70. Add a baffle or a plate

```json
{"output": "baffle-settings.json",
 "shell": {"name": "baffle", "polygon": [[-9, -9, 24.3], [0.7, -9, 24.3], [0.7, 9, 24.3], [-9, 9, 24.3]]}}
```

```
kofl call shell.add --input baffle.json      # shell.list, shell.remove by name
kofl mesh pipe.stl mesh-baffle --settings baffle-settings.json
```

A planar convex polygon; the part inside the fluid is meshed, and it may
reach past the wall. Each shell becomes two wall patches, `<name>` and
`<name>_back`. Optional `size` and `edge_size` set its cell size and the
size along its free edges. Gallery [70](../gallery/polyhedral.md#pipe-shells).

<a id="zones"></a>
## 146. Give a rotor its own cell zone

Add `zones` to the settings: the rotor as a meridian profile, (r, z) about
the axis, from the axis round the impeller and back to the axis or out to
a patch edge.

```json
{"zones": {"rotors": [{"name": "rotor", "origin": [0, 0, 0], "axis": [0, 0, 1],
                       "profile": [[0, 0.061], [0.06, 0.061], [0.06, 0.105], [0, 0.105]]}]}}
```

```
kofl mesh tank.stl mesh-tank --settings zones.json
```

The hand-off has the zones `stator` and `rotor` and no interface patch: the
interface faces are interior faces, ready for `[[mrf]] zone = "rotor"` in
FoehnCraft. `"interface": "patches"` keeps the two sides as the boundaries
`stator_to_rotor` and `rotor_to_stator` for a sliding mesh. The report's
`zones` section has the cells per zone and the interface area of each side.
A profile end away from the axis must meet a patch edge of the STL (split
the patch there). A shaft that leaves the zone through its top: split the
shaft wall in the STL at the zone's top; the interface stops there. Application [A4](../applications.md#stirred-tank);
settings in [mesh.md](../mesh.md#rotor-and-stator-zones).


<a id="domains"></a>
## 247. Mesh a fluid and a solid in one mesh

For conjugate heat transfer the water, the metal and the air are cell zones
of one mesh that share the faces of their contacts. The STL is the outer
hull of everything, split into patches where a contact meets it (the end
ring of a tube wall apart from the ports beside it). Add `domains` to the
settings: a point inside each region, its kind and material, and each
contact as a flat polygon or a surface of revolution.

```json
{"domains": {
  "regions": [
    {"name": "water", "kind": "fluid", "material": "water", "point": [0, 0, 0.1]},
    {"name": "tube", "kind": "solid", "material": "copper", "point": [0.0175, 0, 0.1]},
    {"name": "air", "kind": "fluid", "material": "air", "point": [0.04, 0.04, 0.1]}],
  "contacts": [
    {"shape": "revolved", "origin": [0, 0, 0], "axis": [0, 0, 1], "profile": [[0.015, 0], [0.015, 0.2]]},
    {"shape": "revolved", "origin": [0, 0, 0], "axis": [0, 0, 1], "profile": [[0.02, 0], [0.02, 0.2]]}]}}
```

```
kofl mesh tube-in-box.stl mesh-cht --settings domains.json
```

The hand-off has the zones `water`, `tube` and `air` with kind and
material, and the contacts are interior faces between them; the evidence
lists each contact with its two zones, faces and area. Wall layers grow in
the water and the air, also on the tube wall, and not in the tube. A flat
contact is `{"shape": "plane", "polygon": [[1, -1, -1], [1, 2, -1], [1, 2, 2], [1, -1, 2]]}`;
the polygon may reach past the walls. `"interface": "patches"` keeps each
contact as two boundaries, `water_to_tube` and `tube_to_water`. If a region
is not closed off, the message names the two regions that run into each
other. Settings in [mesh.md](../mesh.md#several-regions-fluids-and-solids).


<a id="bodies"></a>
## 249. See how the bodies of a STEP assembly touch

Before a mesh with several regions, check what the CAD file holds: which
solids touch, where the fluids are, and whether anything overlaps. The
heat exchanger of the fixtures has 13 solids and four caps over its
nozzles.

```json
{"file": "test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step"}
```

```
kofl call domain.bodies --input bodies.json
```

`summary` says 13 solids, 4 caps, 40 contacts, 2 spaces, `joined: true`.
`spaces` lists `water` (closed by `water_inlet` and `water_outlet`, 1.47
litres, round the tubes' bores and the two headers) and `air` (closed by
`air_inlet` and `air_outlet`, 1.17 litres, round all 13 solids).
`contacts` has one entry per pair, for example a tube in a tube sheet
with 395 mm². A problem reads like "the bodies a and b run into each
other"; fix it in the CAD. Without caps (`SHELL_TUBE_HX.step`) there is
no space, and `notes` says that the openings need caps. Reference in
[mesh.md](../mesh.md#a-step-assembly-look-at-the-bodies-first).


<a id="assembly"></a>
## 252. Mesh a STEP assembly of solids and fluids

A STEP file with two or more solids needs no settings for its regions:
the bodies are the regions. One solid with caps (a pipe with a surface
over each end) is read the same way: the pipe and its fluid. The test duct has four plates round a channel
and a cap over each end (`water_inlet`, `water_outlet`).

```
kofl mesh test-fixtures/step-assemblies/duct.step mesh-duct
```

The hand-off has the zones `floor`, `roof`, `south` and `north` (kind
`solid`) and `water` (kind `fluid`, named after its caps). The contacts
are interior faces: four walls between the water and a plate, four
between two plates. The boundary has the patches `water_inlet` (inlet),
`water_outlet` (outlet) and `<plate>_wall` for the outside of every
plate. Wall layers grow in the water only. `domains` in report.json lists
the zones and contacts, the evidence their volumes and areas, each zone
with the volume of its body in the CAD model (`cad_volume`) and the
difference from it (`volume_error`, within 0.2 %). Look at a
new file with recipe 249 first; a body that does not join or a cap that
closes nothing stops the build with its name. Kind and material of a
region are set as in recipe 254. Reference in
[mesh.md](../mesh.md#a-step-assembly-mesh-the-bodies).

Small assemblies with round parts to try it on (a shaft in a sleeve, pipes
with caps, a tube in a block, a tube through a plate, flanges with a
gasket, a finned tube across a duct, a valve open and closed, a T-piece,
a ball in a socket, a ball valve open and shut) are in
[test-fixtures/step-assemblies](../../test-fixtures/step-assemblies/README.md),
with what each one gives today. The closed valve
(`kofl mesh test-fixtures/step-assemblies/valve_closed.step out`, 47,019
cells in half a minute) has its water in two zones, `water` at the inlet
and `water_2` at the outlet, each ending in a wedge of 45° between plug
and seat; the wall layers run into the tip of the wedge. The areas and volumes of an assembly are
checked against its exact CAD faces: where a round wall or a small round
cap misses `advanced.max_relative_geometry_error` (0.2 %), its faces are
meshed again at a finer tolerance, up to two times, so small ports need
no looser limit. Every zone is held to the volume of its own body the
same way: `mesh-evidence.json` gives each zone its `cad_volume` and the
difference `volume_error`, and a small round part asks for the finer
surface itself (the pin of `round_pin_in_hole.step`, an eighth of the
model: 0.37 % small on the first surface, 0.19 % on the one that is
meshed, 4,565 cells in place of 2,225). Only the faces of what asks are
meshed finer, and `settings.json` of the run keeps the tolerances by
name, to build the same mesh again or to change one: `"advanced":
{"tolerance_of": {"pin": 2.21e-05}}`. A cap or a wall patch is judged by
the faces its cells will have, whose corners on the rim are twice as
many as those of the surface triangles: the open valve, with a stem end
of 3 mm radius and two caps, asks for nothing and has 51,722 cells
(a third more when the whole surface was meshed finer for the three).


<a id="flow-space"></a>
## 253. Mesh the flow inside a housing drawn as metal

The housing of the heat exchanger (`test-fixtures/heat-exchanger/`) is one
solid of an assembly; the flow inside it is not in the file. Copy
`SHELL_TUBE_HX.step` to a folder of its own as `housing.step`.

```
kofl flow propose housing.step housing.flow.toml --part housing
kofl flow check housing.flow.toml
```

The file lists four openings: two nozzles of 40 mm and two of 30 mm. The
widest is taken for the inlet. Change the names and roles in the file to
what they are, and give the outlets some room:

```toml
[[opening]]
name = "outlet"
role = "outlet"
extend_mm = 60.0
```

`check` says that 11 of the CAD faces touch the fluid and that the space
holds 3.11 litres (without ducts). Then

```
kofl mesh housing.flow.toml mesh-housing --level coarse
```

makes about 93,000 cells. The starter case for FoehnCraft takes its names
and roles from the same file; fill in its TODO lines, then `foehn flow`:

```
kofl call bc.skeleton --input skeleton.json     # {"surface": "housing.flow.toml", "output": "case.toml", "mesh": "mesh-housing/foehncraft.vtkhdf"}
```

Delete one `[[opening]]` and `check` answers with
the hole: its size, its place and its edges. To mark an opening by hand, ask
for the edge or the end face you see in the CAD program or in MurmelCraft:
`kofl flow find housing.step --part housing --edge 57`. Reference in
[mesh.md](../mesh.md#the-flow-space-of-a-cad-part).


<a id="heat-exchanger"></a>
## 254. Mesh a shell and tube heat exchanger with its materials

The heat exchanger of the fixtures has 13 solids (seven tubes, housing,
two tube sheets, three baffles) and a cap over each of its four nozzles.
The file calls every body the same plastic, so the settings say what the
regions are made of, by name; `*` stands for any run of characters, and
the longer pattern wins (`tube_sheet_inlet` is steel). The sizes are
coarse, for a first look in under three minutes and 1.3 GB. Without
`size` and `advanced` the default sizes are used: 777,000 cells, every
zone within 0.2 % of its CAD volume, in about ten minutes and 4.7 GB:

```json
{
  "size": {"min": 0.0015, "max": 0.0055},
  "advanced": {"tolerance": 0.00027, "max_wall_deviation": 0.0006,
               "max_relative_geometry_error": 0.012},
  "domains": {"regions": [
    {"name": "tube_*", "material": "copper"},
    {"name": "tube_sheet_*", "material": "steel"},
    {"name": "baffle_*", "material": "steel"},
    {"name": "housing", "material": "steel"},
    {"name": "water", "material": "water"},
    {"name": "air", "material": "air"}
  ]}
}
```

```
kofl mesh test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step mesh-hx --settings hx.json --paraview
```

The mesh has 216,808 cells in 15 zones: `water` (the tube side with both
headers) and `air` (the shell side) as fluids with three wall layers,
and every solid as its own zone. The corners of the cells on walls and
contacts lie on the exact cylinders and planes of the CAD file. The 63 contacts are interior faces
shared by both zones. The boundary has `water_inlet`, `water_outlet`,
`air_inlet`, `air_outlet` and `housing_wall`. `mesh-hx/settings.json`
lists all 15 regions with kind and material: edit that list to change
one (`"kind": "fluid"` makes a body a fluid). The model is in
millimetres in the file and in metres in the mesh. Every zone is held
to the volume of its body in the CAD file, and `mesh-evidence.json`
gives the difference zone by zone (`volume_error`); at these coarse
sizes the tube walls hold 0.9 % too little, which is why the settings
allow 1.2 %. With `"max_relative_geometry_error": 0.005` the faces of
the tubes are meshed finer twice and the tube walls come out 0.43 % small. Finer sizes follow
the tubes more closely (the default tolerance is 0.06 mm) and need more
memory; numbers and what is open are in
[research/assembly-surface-mesh.md](../../research/assembly-surface-mesh.md#the-heat-exchanger-end-to-end-step-3).


<a id="region-table"></a>
## 259. Set kinds and materials of an assembly with the table of regions

The table of regions shows what the mesher will do with every body and
every fluid of a STEP assembly before anything is built. For the heat
exchanger of the fixtures:

```json
{"file": "test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step"}
```

```
kofl call domain.propose --input table.json
```

`regions` has 15 rows: the 13 solids, then `water` and `air`. The two
fluids get `polyhedral_layers` with three layers and the material their
caps name. Every solid is thin at these sizes (`size.thin_below` is
28.7 mm): the tubes are 3.0 mm thick, the housing, the tube sheets and
the baffles 6.0 mm, each measured on its own surface. The seven tubes
(`sweep.shape: tube`, from the bore to the outside) and the five plates
(`plate`, from one flat face to the other, round their holes) get
`thin_prisms` and are built so (`meshed_as: thin_prisms`): three cells
through the 6 mm of a plate and through the 3 mm of a tube wall. The housing
with its two nozzles cannot be swept in one go: it keeps `polyhedral`,
and its `reason` names the CAD face in the way. `notes` says
that the file gives every body the material `Kunststoff`.

Give the real materials by name, with `*` for any run of characters, and
the cell sizes the mesh will have:

```json
{
  "file": "test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step",
  "size": {"min": 0.0015, "max": 0.0055},
  "regions": [
    {"name": "tube_*", "material": "copper"},
    {"name": "tube_sheet_*", "material": "steel"},
    {"name": "baffle_*", "material": "steel"},
    {"name": "housing", "material": "steel"}
  ]
}
```

The rows come back with the materials (`changed: true`), and `settings`
holds the list for all 15 regions, with `"mesher": "thin_prisms"` for
the thin solids. Save `settings` as `regions.json`, add the sizes of
recipe 254 to it, and build:

```
kofl mesh test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step mesh-hx --settings regions.json
```

The report of that build lists the swept solids under `swept_cells`
(the seven tube walls with about 7,100 to 7,500 cells each, the two tube
sheets about 1,700, the three baffles 1,200 to 1,280) and, under
`scaffold.build.swept_surfaces`, every solid asked with what became of
it. The mesh has about 269,000 cells (217,000 with polyhedral cells in
all solids) and takes about two minutes.
The swept tube walls cost quality in the water: the bore of a swept
tube carries the triangles of its outside, narrower around the axis
than along it. The outside is therefore meshed with edges a little
shorter along the axis (`start_edges` in the row of a tube: `along_axis`
0.9), which shares the squeeze between the two sides: 1,094 of 100,591
water cells have a face above 70 degrees, against 838 of 80,379 with
polyhedral cells in all solids. To keep
the plates swept and fill the tube walls with polyhedral cells, add
`{"name": "tube_*", "mesher": "polyhedral"}` to `regions` (a longer
pattern wins, so `tube_sheet_*` stays as it is).

A row made a fluid (`"kind": "fluid"`) gets layers. Reference in
[mesh.md](../mesh.md#a-step-assembly-the-table-of-regions).


<a id="flow-assembly"></a>
## 256. Mesh the air side and the water side of an assembly

The same heat exchanger with open nozzles, drawn as metal only: 13 solids
and no fluid. Copy `test-fixtures/heat-exchanger/SHELL_TUBE_HX.step` to a
folder of its own as `exchanger.step`.

```
kofl flow propose exchanger.step exchanger.flow.toml
kofl flow check exchanger.flow.toml
```

The parts are joined where they touch, and two spaces are left between
them: `fluid_1` (1.484 litres, through the seven tubes and both headers)
and `fluid_2` (1.167 litres, round the tubes). Give them and their openings
the names they have for you: change `space = "fluid_1"` to `space =
"water"` and `fluid_1_inlet` to `water_inlet`, and so on. The file from the
CAD program with caps named `water_inlet`, `air_outlet`
(`SHELL_TUBE_HX_closed_fluid_domains.step`) gives these names by itself.
At its end the file holds the table of regions: the 13 parts with kind,
material, the mesher suggested for each and why, and a row for each fluid.

```toml
[[solid]]
name = "tube_center"
kind = "solid"
material = "copper"
mesher = "thin_prisms"
thickness_mm = 3.0
note = "A thin solid: about 2.99 mm thick, ... A tube wall: swept from the bore to the outside."

[[fluid]]
name = "water"
material = "water"
mesher = "polyhedral_layers"
```

Set the materials there. A fluid row goes by the name of its space, so
rename `fluid_1` in it too. Every solid row says `meshed = false`: the
metal is left out, and recipe 269 switches it on.

Then mesh each fluid. With these coarse sizes (`hx.json`)

```json
{
  "size": {"min": 0.0015, "max": 0.0055},
  "advanced": {"tolerance": 0.00027, "max_wall_deviation": 0.0006,
               "max_relative_geometry_error": 0.012}
}
```

```
kofl mesh exchanger.flow.toml mesh-water --settings hx.json --space water
kofl mesh exchanger.flow.toml mesh-air --settings hx.json --space air
```

the water side has 91,360 cells and the air side 193,366, in about a
minute each. The walls of every part are a patch
(`tube_center_wall`, `baffle_1_wall`), so FoehnCraft can hold the tubes at
another temperature than the housing. The starter case of one fluid is
`bc.skeleton` with `"surface": "exchanger.flow.toml", "space": "air"`.

Both fluids in one mesh: leave `--space` away.

```
kofl mesh exchanger.flow.toml mesh-both --settings hx.json
```

The mesh has two cell zones, one per fluid, each with its inlet and its
outlet, and 235,000 cells in under two minutes (79,919 on the water
side, 155,081 on the air side). The two touch nowhere, because the
metal between them is left out; the answer says so in its first sentence
("The mesh holds 2 groups of regions that touch nowhere") and the report
lists the groups under `domains.groups`. FoehnCraft reads the mesh back
as valid.

This exchanger has no gaps. Where two parts have play between them, the
file lists it as a `[[gap]]`: write `state = "close"` or `state = "keep"`
into each, `kofl mesh` waits for it. Try it with
`test-fixtures/flow-assemblies/loose_pipe.step`. Reference in
[mesh.md](../mesh.md#the-flow-spaces-of-an-assembly). To mesh the metal and
both fluids in one mesh, see recipe 269 (this file) or recipe 254 (the
CAD file with caps).

<a id="flow-assembly-solids"></a>
## 269. Mesh the metal and both fluids from the flow space file

The heat exchanger of recipe 256 again, with open nozzles and no caps in
the CAD file, now with its 13 parts in the same mesh as the two fluids.
The table of regions in the flow space file says which parts: every
`[[solid]]` row has a line `meshed`. `--solids` writes `true` into all of
them:

```
kofl flow propose exchanger.step exchanger.flow.toml --solids
kofl flow check exchanger.flow.toml
kofl mesh exchanger.flow.toml mesh-all --settings hx.json
```

with the `hx.json` of recipe 256. No `--space`: every space of the file
is meshed. The mesh has 15 cell zones, the 13
parts and `fluid_1` and `fluid_2`, and 268,553 cells in about three
minutes. The seven tube walls and five plates are swept prisms,
three cells across, as their rows say (`mesher = "thin_prisms"`), and the
housing has polyhedral cells. Inlets and outlets carry the names and
roles of the file. FoehnCraft reads the mesh back as valid.

To leave a part out, write `meshed = false` into its row: its faces are
then walls of the fluid (`housing_wall`), and a meshed part that lies on
it gets a wall there. To set the material of a zone, write it into the
row. A proposal without `--solids` starts with every part left out, which
is the mesh of recipe 256. Reference in
[mesh.md](../mesh.md#the-metal-in-the-same-mesh).

Parts with play between them are meshed the same way: close the gaps
(`state = "close"`) and the parts touch in the mesh. With
`test-fixtures/flow-assemblies/loose_pipe.step`, `--solids`, all three
gaps closed and `"advanced": {"max_relative_geometry_error": 0.012}`,
tank, both pipes, the float and the two fluids are six zones in 126,250
cells, in about a minute.


<a id="same-layers"></a>
## Keep the wall layers when you refine the inside

A solver with wall functions needs a first cell of a certain thickness
(y⁺ of 30 or more). To compare a coarse and a finer mesh, halve `size` and
leave `layers` alone. The lengths are in the unit of the STL (millimetres
unless `units` says another one, [mesh.md](../mesh.md#units)):

```json
{
  "format": "koflcraft.mesh-settings",
  "format_version": 3,
  "size": { "min": 1.2, "max": 2.5 },
  "layers": { "count": 2, "first_height": 1.2, "growth": 1.2 }
}
```

```
kofl --check mesh part.stl mesh_fine --settings mesh_fine.json   # about how many cells
kofl mesh part.stl mesh_fine --settings mesh_fine.json
```

`--level medium` and `--level fine` instead refine everything that the
settings leave open. The [quick start](../quickstart.md) explains this for a pipe
junction, and FoehnCraft solves both meshes ([gallery 290](../gallery/polyhedral.md#quickstart-t-junction)).

<a id="opening-layers"></a>
## 362. Set the layers at each inlet and outlet

The T-junction of the quick start, with a longer run-out at the outlet and
two thin layers at the hot inlet:

```
cat > openings.json <<'EOF'
{"format": "koflcraft.mesh-settings", "format_version": 3, "units": "mm",
 "size": {"min": 2.0, "max": 5.0},
 "layers": {"count": 2, "first_height": 1.2, "growth": 1.2,
            "openings": {"patches": {
              "outlet":    {"count": 5, "growth": 1.3},
              "inlet_hot": {"count": 2, "first_height": 2}}}},
 "advanced": {"tolerance": 0.1, "max_wall_deviation": 0.15,
              "max_relative_geometry_error": 0.006}}
EOF
J=test-fixtures/quickstart-junction
kofl mesh $J/t_junction.stl junction --patches $J/patches_ready.json --settings openings.json
```

About 20 seconds, 21,467 cells. Read "Layers at the openings" in the
summary: `inlet_cold` has the default (3 layers from 4.5 to 6.4 mm), the
other two what is set. Too many layers are refused with a count and a first
height that fit; try `"count": 15`. All keys:
[Layers at the openings](../mesh.md#layers-at-the-openings).

<a id="layer-heights"></a>
## 352. Check that the wall layers kept their height

Where the layers do not fit (a narrow gap, a tight corner) they get thinner
on their own. The report of every mesh says how much:

```
kofl mesh part.stl mesh
python3 -c "import json; print(json.dumps(json.load(open('mesh/report.json'))['layer_growth'], indent=1))"
```

- `mean_share` near 1: the layers have the height you asked for.
- `mean_share` clearly lower, or many `squeezed` of `wall_vertices`: ask for
  fewer or thinner layers (`layers.count`, `layers.first_height`), or a
  larger `size` so that the gaps hold them.
- `non_orthogonality.beside.above_70`: faces between neighbouring layer
  cells that a solver may complain about.

- `first_thinner` of `squeezed`: where the stack is squeezed the first cell
  is thinner too. To keep the first cell at its height there, set
  `{"layers": {"keep_first": 1}}`; the outer layers take the loss.

To compare with layers along the wall normals only, set
`{"advanced": {"plain_layer_growth": true}}`. Gallery
[352](../gallery/polyhedral.md#layer-corners).

<a id="heal"></a>
## Repair a broken STL and mesh it

```
kofl heal part.stl                       # what is wrong, and where
kofl heal part.stl healed.vtkhdf --all   # repaired into a new file
```

`mesher_takes_it` in the answer says whether the new file is one closed
shell. Look at it in MurmelCraft, where a flat hole is now the patch
`opening`; give it a role there or with `patch.set_role`, and mesh it:

```
kofl mesh healed.vtkhdf mesh-part
```

A file that only has duplicate triangles, points almost on each other or
wrong winding needs no such step: `kofl mesh part.stl mesh-part` repairs
that itself and says so. Details in [mesh.md](../mesh.md#broken-surfaces).

<a id="step"></a>
## Mesh a STEP part on its exact faces

The test elbow (`test-fixtures/block-bench/elbow.step`, a pipe bend with
two flat ends). Name its patches on the STEP file itself, as for a bare
STL:

```json
{"surface": "elbow.step", "output": "proposed.json"}
```

```
kofl call patch.propose --input propose.json
kofl call patch.set_role --input inlet.json
kofl call patch.set_role --input outlet.json
kofl mesh elbow.step mesh-elbow --patches elbow.patches.json
```

with `inlet.json` = `{"surface": "elbow.step", "patches": "proposed.json",
"name": "opening_1", "role": "inlet", "output": "inlet-set.json"}` and
`outlet.json` the same for `opening_2` into `elbow.patches.json`. The mesh
has 19,279 cells at coarse, none failing the solver rules; the wall lies
within the chord tolerance of the exact CAD faces (`report.json`:
`scaffold.wall_deviation`, `measured_against` "the exact STEP faces"), the
corners of the cells' wall faces lie on the exact faces
(`scaffold.build.wall_corners`), and the ports keep the area of their
faces. Each CAD face goes whole to one
patch. For small roundings or a map to look at in MurmelCraft, make the map
at a finer resolution: add `"resolution": {"preset": "fine"}` to
`propose.json`; the map keeps it, and the later calls need nothing more.
Details in [mesh.md](../mesh.md#step-files).
