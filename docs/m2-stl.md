# STL input, size sources and boundary patches

`kofl mesh` reads a single connected, closed shell in ASCII or binary STL,
convex or not ([mesh.md](mesh.md)). The importer uses the facet vertex
order to determine winding, welds vertices with exactly identical
coordinates, and checks shell connectivity, winding and positive signed
volume. The numbers of an STL are millimetres unless `--units`, the settings or
the file say another unit, and the mesh is written in metres
([mesh.md](mesh.md#units)). This page describes the patch names an STL brings, the size
sources and the `patch.*` tools that name the boundary.

The convex STL mesher of milestone M2 (`generate-stl`, `inspect-stl`, the
MCP tools `generate_stl_mesh` and `inspect_stl_domain`) went with the one
meshing command (AG-22, 2026-11-30): `kofl mesh` meshes every STL with the
polyhedral mesher ([nonconvex-duct.md](nonconvex-duct.md)).

## Patch names from the STL

ASCII `solid` labels supply patch names; a solid ends with `endsolid` or, as some exporters write it, `end solid`, with its name or without. Binary facets and unnamed ASCII solids default to `surface`. To supply or override them, make a patch map with the `patch.*` tools ([below](#boundary-patches)).

## Size sources

`kofl mesh` takes datum objects and coordinate regions in `size.sources`
(and their frames in `size.frames`), as `grading.add` writes them
([mesh.md](mesh.md#editing-the-settings-with-tools)). Each source has a
unique `name`; the field is the minimum over all sources, clamped to the
build's `size.min` and `size.max`, and grows away from a source at the
build's `advanced.rate` (GRD-05). The polyhedral mesher sizes its wall
itself: curvature by the chord tolerance, narrow gaps by `thickness`.

| Field | Meaning |
|---|---|
| `frames` | Named coordinate systems: `name`, `origin`, `x_axis`, `y_axis` (`z = x × y`); `global` is predefined |
| `sources` | Datum objects and coordinate regions, each with a unique `name` |

A **datum** (`"kind": "datum"`, GRD-02) has a `shape`, a `size`, an optional `distance` within which the size holds (default 0), an optional `growth` ratio beyond it (default and cap: 1 + `advanced.rate`) and an optional `frame`. Shapes: `point` (`point`), `segment` (`start`, `end`), `plane` (`point`, `normal`; two-sided), `box` (`min`, `max`), `slab` (`axis` x/y/z, `min`, `max`), `sphere` (`centre`, `radius`), `cylinder` (`start`, `end`, `radius`) and `cone` (`start`, `end`, `start_radius`, `end_radius`). Bodies are solid. A **region** (`"kind": "region"`, GRD-03) is a `box`, `slab` or `cylinder` in a frame with a `size` inside it.

```json
{"kind": "datum", "name": "probe", "shape": {"type": "point", "point": [0.5, 0.2, 0.0]}, "size": 0.02, "distance": 0.05}
```

The build report gives each source's achieved cell sizes (GRD-08). Distances are Euclidean, not measured through the domain.

The convex STL mesher also had sizes derived from the STL (curvature, gap and feature-edge sources, GRD-04) and a seeded centroidal Voronoi placement; both went with it on 2026-11-30, and a settings file that names one is refused with the kinds there are. The design notes stay as records: [m2-size-control.md](../research/m2-size-control.md), [grd-04-geometry-sizing.md](../research/grd-04-geometry-sizing.md).

## Boundary patches

The `patch.*` tools (BC-01, BC-02) name the boundary faces after import, so an agent or a person can define the patches of a FoehnCraft case without editing the STL. They work on any closed shell, convex or not. Each call reads the STL and a patch map, applies one operation and writes a **new** patch map (`koflcraft.patch-map` 1.0, 1.1 when it holds a [periodic pair](#periodic-pairs), or 1.2 when it belongs to a STEP file at another [resolution](mesh.md#step-files) than the normal one): the STL's SHA-256, the facet count, the patches with `name`, `role`, an optional `source_name` and, for a periodic patch, `periodic`, and `facet_patch`, the patch index of every facet in file order. Every read checks that the map belongs to the STL and gives every facet exactly one patch with a unique name (BC-06). Names are FoehnCraft boundary names (1 to 64 ASCII letters, digits, `_`, `-`), so MSH 4.1, the FoehnCraft VTU and OpenFOAM carry the same names.

| Tool | What it does |
|---|---|
| `patch.init` | A map from the STL solids: one patch per solid (`west inlet` becomes `west_inlet`, binary STL gives `surface`), roles from the names |
| `patch.list` | The check and the evidence of each patch: role and FoehnCraft type, facets, area, mean normal and its largest deviation, bounds, regions, neighbouring patches |
| `patch.select_plane` | Facets with all corners on a plane (`point`, `normal`, optional `tolerance`) |
| `patch.select_box` | Facets in a box (`min`, `max`; by centroid, or `contain: all_corners`) |
| `patch.select_normal` | Facets whose outward normal is within `max_angle_deg` of `direction` |
| `patch.grow` | Feature-angle region growing from `seed_facet` or the facet nearest to `seed_point`, across edges with a dihedral angle up to `feature_angle_deg` |
| `patch.split` | A patch into its regions (separated by edges sharper than `feature_angle_deg`, or by connectivity), named `names` or `<patch>_1`, … |
| `patch.merge` | The patches in `merge` into `name` |
| `patch.rename`, `patch.set_role` | Rename (the new name must be free); set the role: wall, inlet, outlet, symmetry, interface or unspecified ([mapping](foehncraft.md#patch-names-and-roles-fc-04)), or periodic with its `partner` ([periodic pairs](#periodic-pairs)) |

A selection moves the facets it picks into the patch `name` (created when new, with `role` or the role its name suggests), from any patch or only from the patches in `within`. Patches it empties are dropped; the result lists `change.created`, `change.removed` and `change.facets_changed` with the new summary. An operation that selects or changes nothing writes no file and fails with PATCH004. A rename keeps the role.

```sh
cat > init.json <<'JSON'
{"surface": "test-fixtures/unit-box.stl", "output": "mesh-output/p0.json"}
JSON
cat > inlet.json <<'JSON'
{"surface": "test-fixtures/unit-box.stl", "patches": "mesh-output/p0.json", "output": "mesh-output/p1.json",
 "name": "inlet", "role": "inlet", "point": [0, 0, 0], "normal": [1, 0, 0]}
JSON
cat > walls.json <<'JSON'
{"surface": "test-fixtures/unit-box.stl", "patches": "mesh-output/p1.json", "output": "mesh-output/p2.json",
 "merge": ["south_wall", "north_wall", "floor", "ceiling"], "name": "walls", "role": "wall"}
JSON
echo '{"surface": "test-fixtures/unit-box.stl", "patches": "mesh-output/p2.json"}' > list.json
target/debug/kofl --journal mesh-output/patches.jsonl call patch.init --input init.json
target/debug/kofl --journal mesh-output/patches.jsonl call patch.select_plane --input inlet.json
target/debug/kofl --journal mesh-output/patches.jsonl call patch.merge --input walls.json
target/debug/kofl --journal mesh-output/patches.jsonl call patch.list --input list.json
target/debug/kofl mesh test-fixtures/unit-box.stl mesh-output/patched --patches mesh-output/p2.json
```

`kofl run --script mesh-output/patches.jsonl` replays the steps. With `--patches` (tool `mesh.build`: `patches`), `kofl mesh` takes the names and roles from the map instead of the solids, and every file it writes carries them; every patch needs a role. Over MCP the patch tools accept up to 200,000 facets (`max_patch_facets`). The method and its checks are in [research/m2-patch-tools.md](../research/m2-patch-tools.md).

### Periodic pairs

A sector of a revolved part repeats round its axis, and its two cut faces are a periodic pair (BC-04). `patch.set_role` with `"role": "periodic"` and `"partner"` makes the patch `name` and its partner a pair: both get the role periodic, `name` gets the `motion` that carries it onto the partner, and the partner gets the motion back. For two plane patches the motion is found from the planes: a translation between two parallel planes that face apart, else a turn about the line the two planes meet in, by a positive angle about the axis it names. For any other pair, give `motion` as `{"translation": [x, y, z]}` or `{"rotation": {"point": [x, y, z], "axis": [x, y, z], "angle_deg": a}}`.

```sh
cat > pair.json <<'JSON'
{"surface": "test-fixtures/unit-box.stl", "patches": "mesh-output/p1.json", "output": "mesh-output/paired.json",
 "name": "floor", "role": "periodic", "partner": "ceiling"}
JSON
target/debug/kofl call patch.set_role --input pair.json
```

The floor gets `"periodic": {"partner": "ceiling", "motion": {"translation": [0, 0, 1]}}`, the ceiling the translation back. Every read of the map checks that a pair repeats: the motion carries the patch's centroid onto the partner's and its area vector onto the partner's turned round (one faces out where the other faces in), the two areas are the same, and the partner's motion brings it back, each within 1e-5 of the part's size or of the area. A pair that does not repeat is refused with what is off, and so is a periodic patch without a partner or a partner that does not name it back. A map with a pair is version 1.1; a map without one stays 1.0, which earlier builds read.

Setting another role on a paired patch ends the pair, and so does a selection or merge that changes one of its patches or a split of one: the other side, and the pieces of a split, get the role unspecified, and the result lists them in `change.unpaired`. A rename keeps the pair.

`bc.skeleton` writes `type = "periodic"` with the partner on both patches and the motion on the first of the two in the map only, as FoehnCraft takes it from one side: a translation as `translation = [...]`, and a turn as `rotation_origin`, `rotation_axis` and `rotation_angle` (degrees, right-handed), every number to its last digit, because FoehnCraft matches the turned faces within 1e-6 of their size (FC-13). Like the mesh, the translation and the origin are in metres: `units` names the unit of the surface, millimetres when nothing says one ([mesh.md](mesh.md#units)); give `"units": "m"` for a mesh made with settings of version 1. FoehnCraft pairs a turn for steady laminar flow and passive scalars so far, and refuses a sector that reaches its axis (its cell at the axis corner would be its own neighbour across the pair: mesh the whole part instead). `kofl mesh --mesher block --plan` carries the pair into the proposed blocks, whose grid matches the two faces node for node ([block-mesher.md](block-mesher.md#periodic-pairs)). The other meshers of a surface and the motion bundle refuse periodic patches, because they do not make faces that match across the pair; give the cut faces the role symmetry to mesh the sector with mirror planes.

## MCP

Launch the server with read and write roots as in the [M1 workflow](m1-usage.md). Place the STL below a read root before calling the tools.

| Tool | Arguments |
|---|---|
| `mesh.build` | `geometry` (the STL), new `output` directory, optional `patches` map and `settings` ([mesh.md](mesh.md#from-an-assistant)) |
| `patch.*` | `surface`, `patches` and new `output` filenames and the operation's fields ([tools](tools.md)) |

To chain patch calls over MCP, make the write root a read root too, so a call can read the map the previous one wrote. The CLI uses the same engine and accepts the STL path as an explicit argument.

## Verification

`cargo test --release --locked -p mesh-engine --test patches` checks the patch tools against the Manifold ports recorded by hand, the exact evidence on the boxes, the map checks and the names and roles in every file of a `kofl mesh` build. `cargo test --locked --test stl_import` imports the unit box, verifies binary STL with explicit labels and exercises malformed surfaces. `cargo m1 --require-gmsh` includes these tests in the workspace regression suite.

The [Manifold pipe-and-box case](../test-fixtures/manifold/README.md) checks its inlet, outlet and wall labels through the same import.
