# Application gallery

Real engineering geometries meshed by KoflCraft, each answering how well
the mesher copes with a part as it comes from CAD. Every entry stops at
the mesh: what it checked, what it did not, and the commands that make it
again. The features one by one are in the [Example gallery](gallery.md);
short command sequences are in the [Recipes](recipes.md).

All commands run from the repository root, with `kofl` built by
`cargo build --release -p mesh-cli` (`target/release/kofl`); outputs go to
`out/` and must not exist yet. The pictures are the meshes opened in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft) (headless
`export.image`). The whole page is made again with
`MURMEL=/path/to/murmel python3 tools/gallery/app_gallery.py target/release/kofl target/gallery`
([tools/gallery](../tools/gallery/README.md)); times are from a 4-core
cloud machine.

| # | Application | Mesher | Cells, time |
|---|---|---|---|
| A1 | [Shell side of a shell-and-tube heat exchanger](#heat-exchanger) | polyhedral duct, from a STEP file | 179,946, 78 s |
| A2 | [A seven-tube furnace](#furnace-7) | polyhedral duct, FoehnCraft's gallery 259 | 223,340, 80 s |
| A3 | [A three-element airfoil](#airfoil) | block-structured hexahedra | 3,432, < 1 s |
| A4 | [A stirred tank with a rotor zone](#stirred-tank) | polyhedral duct with rotor and stator zones | 221,294, 221 s |

---

<a id="heat-exchanger"></a>
## A1. Shell side of a shell-and-tube heat exchanger

<img src="figures/applications/app_heat_exchanger.jpg" alt="Left: the air side of a shell-and-tube heat exchanger as a mesh surface: a round shell with two side nozzles, seven tube holes in the end, the air outlet cap in blue. Middle: the mesh cut flat along the axis, the tubes as columns, the tube sheets and three baffles as gaps, the left nozzle at the top. Right: a close-up of the cut, cells packed along the tubes and a baffle window." width="800" height="250">

The maintainer's STEP model ([fixture](../test-fixtures/heat-exchanger/README.md):
a housing, seven tubes, two tube sheets and three baffles, in mm). The
fluid is the empty space of the model, and the air flows between the tube
sheets, around the tubes and through the windows of the baffles, in at
the nozzle at x = −100 and out at x = +100.

KoflCraft has no STEP reader yet (STP-01 to STP-13), so
[make_shell_side.py](../examples/gallery/applications/heat-exchanger/make_shell_side.py)
prepares the fluid with Gmsh as a separate process (`pip install gmsh`):
it closes the housing's inner surface with a disc over each nozzle
opening, fills it, cuts away the tubes, sheets and baffles, keeps the
piece that touches both air nozzles and writes its surface as an STL.
From there on it is KoflCraft: `patch.detect_ports` finds the two nozzle
caps, `patch.rename` gives them the names of the STEP file's cap faces
(`air_inlet`, `air_outlet`) and `kofl mesh` meshes with the sizes of
`settings.json` (four times coarser than the sizes of level `fine`, twice
as coarse as the default level).

```
mkdir -p out/heat-exchanger && cd out/heat-exchanger
python3 ../../examples/gallery/applications/heat-exchanger/make_shell_side.py \
  ../../test-fixtures/heat-exchanger/SHELL_TUBE_HX.step shell_side.stl
cp ../../examples/gallery/applications/heat-exchanger/*.json .
kofl call patch.detect_ports --input detect.json     # air_inlet and air_outlet are the two caps found
kofl call patch.rename --input rename-inlet.json
kofl call patch.rename --input rename-outlet.json    # -> patches.json
kofl mesh shell_side.stl mesh --patches patches.json --settings settings.json --handoff vtu
```

Check:
- The STL has 259,086 triangles and every edge is shared by two (a closed
  shell); its volume, 1,167,972 mm³, matches Gmsh's 1,166,661 mm³.
- Both caps score 0.999 and the next candidate 0.26 (margin 0.74); their
  centres, (−100, 28, 23) and (100, 266, −23), are those of the STEP
  file's `air_inlet` and `air_outlet`. Which is inlet and which outlet is
  a guess the maintainer's file settles.
- The mesh has 179,946 cells, 136,826 of them in the wall layers (the
  baffles and tubes leave 6 and 9 mm gaps, so most of the fluid is within
  a few layers of a wall). No inverted face, no tangled cell, 0 of 179,946 cells fail the
  solver rules, and the wall stays within 0.12 mm of the STL both ways.
  The mesh volume is 1,169,648 mm³, 0.14 % above the STL's.
- The cell sizes were not tuned: this is the coarse first mesh.

What this entry is not: the tube side (water) and the solid parts are not
meshed, and the interfaces between the fluids and the tubes (conjugate heat
transfer, MD-06 to MD-18) need the multi-domain mesher, which is not built.
Nor was the STEP file read by KoflCraft: Gmsh did that.

<a id="furnace-7"></a>
## A2. A seven-tube furnace

<img src="figures/applications/app_furnace_7.jpg" alt="Left: a box furnace cut open, seven horizontal tubes under the roof, the burner disc in the front wall, coloured by patch. Right: a close-up of three of the tubes, each in a ring of thin hexahedral layers, polyhedral cells between them." width="800" height="250">

FoehnCraft's radiation furnace, gallery 259 there: a chamber 4 m long, 2
m deep and 2.5 m high, seven horizontal tubes of 0.16 m diameter under the
roof, a burner disc of 0.5 m diameter in the front wall and a rectangular
opening in the back wall, both flush with their walls. Five layers (first
2 mm, growth 1.2) grow on every wall except the two side walls the tubes
pass through, where the tube layers run straight into the wall
(`"layers": {"none_on": ["sides"]}`). The geometry and patches (`walls`, `front`,
`tubes`, `sides`, `burner`, `outlet`) come from the fixture's Gmsh script
([fixture](../test-fixtures/furnace/README.md)); entry 57b on the
[polyhedral page](gallery/polyhedral.md#furnace-7) is the same mesh.

```
mkdir -p out/furnace-7-input && cd out/furnace-7-input
sed 's/"Mesh.MeshSizeFromCurvature", 24/"Mesh.MeshSizeFromCurvature", 48/' \
  ../../test-fixtures/furnace/make_furnace.py > make_furnace7.py
python3 make_furnace7.py furnace-7.stl 7
kofl mesh furnace-7.stl ../furnace-7 --patches furnace-7.patches.json \
  --settings ../../examples/gallery/polyhedral/furnace-7/settings-7.json --handoff vtu
```

Check: 170,542 STL facets; 223,340 cells, 156,405 of them in the layers;
no inverted face, no tangled cell; volume 19.7209 m³ against 19.7191 m³ of the STL
(+0.009 %); the wall within 0.00075 m of the STL both ways.

<a id="airfoil"></a>
## A3. A three-element airfoil

<img src="figures/applications/app_airfoil.jpg" alt="Left: a block-structured mesh around a slat, a NACA 0012 main element and a flap, cut flat, coloured by non-orthogonality from 0 to 65 degrees; thin cells along the walls and the cell lines bending through the gaps. Right: a close-up of the same mesh, the slat gap on the left, the main element in the middle and the flap on the right." width="800" height="250">

A slat (NACA 4410, 25°), a NACA 0012 main element and a flap (NACA 4412,
30°) in a hexahedral mesh of 40 blocks: a six-block wall ring around each
element, a cove behind the main element and blocks between them, laid out
by the layout optimiser so the cells in the gaps stay near-orthogonal. The
picture shows each cell's non-orthogonality (the angle between the line
joining two cell centres and the face normal), cut flat through the one
layer of cells the 2-D mesh is extruded in. The exploded view of the same
blocks is [gallery 67](gallery/block.md#multi-element).

```
cd examples/gallery/block/multi-element
kofl call block.template --input template.json
kofl mesh three.json three-mesh --settings settings.json --paraview   # elliptic
```

Check: 40 blocks, 3,432 cells; the layout optimiser brings the largest
non-orthogonality from 90.0° to 60.5°, the cells above 70° from 44 to 0 and
the folded corners from 8 to 0 (the numbers of
[gallery 67](gallery/block.md#multi-element), measured on the layout
before and after the optimiser).

<a id="stirred-tank"></a>
## A4. A stirred tank with a rotor zone

<img src="figures/applications/app_stirred_tank.jpg" alt="Left: a stirred tank cut through its axis, the stator cells light blue, the rotor zone orange: a disc round the four-blade impeller, the shaft leaving it through its top into the stator; the two baffles in the cut plane dark grey. Right: the same mesh cut at the impeller plane, seen from above: the orange rotor disc with the four blades and the hub, the light blue stator with the four flat baffles at the wall." width="800" height="400">

The 12 L tank of Lugo-Hinojosa et al. (2025), *Chem. Eng. Process.
Process Intensif.* 216, 110466
([doi:10.1016/j.cep.2025.110466](https://doi.org/10.1016/j.cep.2025.110466),
CC BY 4.0): a flat-bottom vessel T = H = 0.25 m, four flat baffles T/10
wide, and a four-blade 45° pitched-blade turbine of D = 83.3 mm at
C = T/3 on a shaft to the liquid surface. The rotor zone is a disc of
radius 0.06 m from C - 22 mm to C + 22 mm round the impeller, its profile
closed on the axis ([`zones`](mesh.md#rotor-and-stator-zones)); the shaft
leaves it through its top. The STL splits the shaft there into
`shaft_wall` (in the rotor) and `shaft_upper_wall` (above it, in the
stator), and the interface stops at that patch edge. FoehnCraft found the
earlier zone, which ran up the shaft as a 12 mm column to the liquid
surface, unstable where the interface met the surface next to the shaft
(its commit 1f4b905). `make_tank.py` builds the geometry with Gmsh from the paper's
dimensions (values the paper does not give, such as the blade thickness and
the hub, are marked ASSUMED there) and also writes the tank with 4, 8 or 12
tubular baffles (`--baffles tubes4`); `tubes4.json` adds a size source on
each 6.3 mm tube (1.5 mm: 13 facets round a tube; at 2.5 mm the
layers stop with MESH006 where the tubes meet the bottom, because the
facets of a tube turn by more than the layers follow). The tank with
tubes needs more than 12 GB of memory at these sizes: the 5 mm gaps between
the tubes and to the wall are filled with small cells over the whole
height. On a 15 GB cloud machine its volume mesh was built but the
hand-off ran out of memory, so it has no picture or numbers here yet.

```
cd examples/gallery/applications/stirred-tank
python3 make_tank.py --baffles flat ../../../../out/tank_flat.stl     # pip install gmsh
kofl mesh ../../../../out/tank_flat.stl ../../../../out/tank-flat --settings flat.json
python3 picture.py ../../../../out/tank-flat/foehncraft.vtkhdf ../../../../out/tank.png   # pip install pyvista
```

Check: 96,794 STL facets; 221,294 cells, 71,437 in the rotor and 149,857
in the stator, three wall layers on the walls of both zones; no inverted
face, no tangled cell; the interface 119,088 faces a side, the two sides
equal in area to 4e-14, welded into interior faces, and within 2e-5 of the
area of the surface of revolution. The interface faces are flat pieces of
a curved surface: |S·(Ω×r)| / (|S| |Ω×r|) is 4.4e-5 on average and 0.010
at most, the size of what FoehnCraft's MRF003 warns about. Rotor 0.4874 L,
the disc less hub, blades and shaft about 0.4867 L. Volume 12.163 L against
12.174 L of the STL (-0.09 %). The shaft has 48 facets round it: on a
24-gon its wall layers left the interface 0.15 % larger than the surface
of revolution, over the 0.1 % check. The whole
check, with the tests: `python3 tools/checks/rotor_zones.py`.

