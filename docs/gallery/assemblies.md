# STEP assemblies and flow spaces

Part of the [Example gallery](../gallery.md): CAD files with several
bodies, and metal parts whose flow space is not drawn. Fluids and solids
come out as one mesh whose cells meet node to node at every contact, with
the wall layers in the fluids. The corners of the wall cells lie on the
exact CAD faces. Pictures: [MurmelCraft](https://github.com/chiefenne/MurmelCraft), coloured by zone or by patch and cut open.
Recipes: [polyhedral meshes](../recipes/polyhedral.md).

Every entry runs from the repository root. `kofl` is `target/release/kofl`
(`cargo build --release -p mesh-cli`), outputs go to `out/` and must not
exist yet. The pictures are made again with
`MURMEL=/path/to/murmel python3 tools/gallery/feature_gallery.py target/release/kofl target/gallery`
([tools/gallery](../../tools/gallery/README.md)); times are from a 4-core
cloud machine.

| # | Example | What it shows | Cells |
|---|---|---|---|
| 252 | [A finned tube across a duct](#finned-tube) | two fluids, three kinds of metal part | 69,219 |
| 252b | [A ball valve](#ball-valve) | bodies that touch on a sphere | 42,354 |
| 253 | [The flow space of a valve body](#flow-space) | `kofl flow propose` | 24,486 |
| 254 | [A shell and tube heat exchanger with its materials](#heat-exchanger) | materials by name | 216,765 |

---

<a id="finned-tube"></a>
## 252. A finned tube across a duct

<img src="../figures/gallery/assembly_finned_tube.jpg" alt="A duct cut open, with a tube and three fins across it. Each body is a zone with its own colour: duct, tube, fins, the air around them and the water inside." width="800" height="250">

No settings: every body of the STEP file is a zone, and a surface over an
opening closes a fluid. Water runs in the tube, air round the fins.

```
kofl mesh test-fixtures/step-assemblies/finned_tube.step out/finned-tube --handoff vtu
```

Check: 69,219 cells in 7 zones, 33 s. Recipe
[252](../recipes/polyhedral.md#assembly).

<a id="ball-valve"></a>
## 252b. A ball valve

<img src="../figures/gallery/assembly_ball_valve.jpg" alt="A ball valve cut open: the body, the ball in its seat and the water through both, each in its own colour." width="800" height="250">

The ball sits in the body on a sphere; the water goes through both.

```
kofl mesh test-fixtures/step-assemblies/ball_valve.step out/ball-valve --handoff vtu
```

Check: body 15,408, ball 8,924 and water 18,022 cells, 30 s. More small
assemblies to try: [test-fixtures/step-assemblies](../../test-fixtures/step-assemblies/README.md).

<a id="flow-space"></a>
## 253. The flow space of a valve body

<img src="../figures/gallery/assembly_flow_space.jpg" alt="The flow space inside a metal block: a straight channel with a branch, its openings and walls in different colours; on the right cut open to show the wall layers." width="800" height="250">

The CAD file has only the metal. `kofl flow propose` finds the three
openings and writes them to a small text file; change names and roles
there, then mesh the space inside.

```
mkdir -p out/flow-space && cp test-fixtures/flow-parts/valve_body.step out/flow-space/ && cd out/flow-space
kofl flow propose valve_body.step valve_body.flow.toml     # finds the three openings
kofl flow check valve_body.flow.toml
kofl mesh valve_body.flow.toml mesh --handoff vtu
```

Check: 24,486 cells, 11 s; 13,660 mm³ of fluid, 13,665 in the CAD
model. The screw hole stays out of the flow. Recipe
[253](../recipes/polyhedral.md#flow-space).

<a id="heat-exchanger"></a>
## 254. A shell and tube heat exchanger with its materials

<img src="../figures/gallery/assembly_heat_exchanger.jpg" alt="A shell and tube heat exchanger cut open along its axis: seven tubes through two tube sheets and three baffles in a round housing, water in the headers and tubes, air in the shell, each zone in its own colour." width="800" height="250">

13 solids, water and air. The settings give the materials by name:
`tube_*` is copper, the rest steel. The tubes and plates are thin, so
they get rows of prisms through their thickness.

```
kofl mesh test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step out/hx \
  --settings examples/gallery/assemblies/heat-exchanger.json --handoff vtu
```

Settings: [heat-exchanger.json](../../examples/gallery/assemblies/heat-exchanger.json).
Check: 216,765 cells in 15 zones, 131 s at these coarse sizes. Recipe
[254](../recipes/polyhedral.md#heat-exchanger). The air side on its own, from
its surface: [Application gallery](../applications.md#heat-exchanger).
