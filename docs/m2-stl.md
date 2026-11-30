# STL input, size sources and boundary patches

`kofl mesh` reads a single connected, closed shell in ASCII or binary STL,
convex or not ([mesh.md](mesh.md)). The importer uses the facet vertex
order to determine winding, welds vertices with exactly identical
coordinates, and checks shell connectivity, winding and positive signed
volume. This page describes the patch names an STL brings, the size
sources and the `patch.*` tools that name the boundary.

The convex STL mesher of milestone M2 (`generate-stl`, `inspect-stl`, the
MCP tools `generate_stl_mesh` and `inspect_stl_domain`) went with the one
meshing command (AG-22, 2026-11-30): `kofl mesh` meshes every STL with the
polyhedral mesher ([nonconvex-duct.md](nonconvex-duct.md)).

## Patch names from the STL

ASCII `solid` labels supply patch names. Binary facets and unnamed ASCII solids default to `surface`. To supply or override them, make a patch map with the `patch.*` tools ([below](#boundary-patches)).

## Size sources

`kofl mesh` takes datum objects and coordinate regions in `size.sources`
(and their frames in `size.frames`), as `grading.add` writes them
([mesh.md](mesh.md#editing-the-settings-with-tools)); the polyhedral
mesher sizes its wall itself and refuses the derived kinds below
(curvature, gap, feature edges). The rest of this section describes the
size field as the convex STL mesher used it ([example](../test-fixtures/stl-size-field.json)): the sources are the same,
the field's limits and the derived kinds were its own. The size h is the edge of the equivalent cube, cbrt(cell volume).

| Field | Meaning |
|---|---|
| `min_size`, `max_size` | Bounds of h; `max_size` is also the size where no source applies |
| `gradation` | Largest neighbour size ratio; the field's slope is capped at `gradation - 1` |
| `relaxation_iterations` | Lloyd (CVT) iterations, default 20 |
| `frames` | Named coordinate systems: `name`, `origin`, `x_axis`, `y_axis` (`z = x × y`); `global` is predefined |
| `sources` | Datum objects, coordinate regions and geometry-derived sources, each with a unique `name` |

A **datum** (`"kind": "datum"`, GRD-02) has a `shape`, a `size`, an optional `distance` within which the size holds (default 0), an optional `growth` ratio beyond it (default and cap: the gradation) and an optional `frame`. Shapes: `point` (`point`), `segment` (`start`, `end`), `plane` (`point`, `normal`; two-sided), `box` (`min`, `max`), `slab` (`axis` x/y/z, `min`, `max`), `sphere` (`centre`, `radius`), `cylinder` (`start`, `end`, `radius`) and `cone` (`start`, `end`, `start_radius`, `end_radius`). Bodies are solid. A **region** (`"kind": "region"`, GRD-03) is a `box`, `slab` or `cylinder` in a frame with a `size` inside it.

Three sources are derived from the STL itself (GRD-04, [note](../research/grd-04-geometry-sizing.md)). Each takes the optional `distance` and `growth` of a datum; sizes below `min_size` are held at it and reported.

| Kind | Fields | Size near the wall |
|---|---|---|
| `curvature` | `angle` (degrees, at most 90), optional `feature_angle` (default 30) | `angle` / κ_max: one cell spans at most `angle` of the wall normal's turn. κ_max is the largest principal curvature of each facet from the normal-cycle tensor over its smooth vertex ring; edges sharper than `feature_angle` are features and do not count |
| `gap` | `cells_across` (at least 1), optional `wedge_angle` (degrees, default 45, at most 90) | local thickness / `cells_across`, held across the whole gap. The thickness at a wall point is the diameter of the largest ball touching the wall there that the opposite walls leave free; walls count as opposite when they face each other or meet at an interior angle below `wedge_angle`, so a box's 90° edges are not gaps |
| `feature_edges` | `size`, optional `feature_angle` (default 30) | `size` along every edge whose facet normals turn more than `feature_angle` |

```json
{"kind": "gap", "name": "slot", "cells_across": 4}
```

Per derived source the `sizing` block adds `derived`: the method, the number of facets, facet pieces or edges that ask for a size, how many of them are held at `min_size`, and for a gap the cells crossed along the inward wall normal at up to 2,000 wall samples (quantiles), the samples counted and those below `cells_across`. A source's `cells` are the cells within one cell size of the wall (plus `distance`). The result lists held pieces and samples below the target as limitations.

The field is the minimum over all sources, clamped to `[min_size, max_size]`. The seed count is the volume integral of h⁻³; `kofl --check` and `mesh.estimate` report it exactly. Seeds are drawn from the field with the config's `seed` (default 0) and relaxed into a density-weighted centroidal Voronoi tessellation; the choice and its benchmark are in [research/m2-size-control.md](../research/m2-size-control.md). The artifact stores the placed sites, so checks and exports work as with explicit sites.

The result and the artifact carry a `sizing` block: the field as given, the seed count, the iterations, the size ratio cbrt(V)/h and the neighbour size ratio (quantiles), the interior faces whose neighbour ratio exceeds the gradation, and per source the target, the achieved sizes and the number of cells it governs (GRD-08). The gradation bounds the field, not each pair of cells: about one face in ten exceeds it on the fixture, and the result lists that as a limitation.

Limits: datum objects from STL surfaces are open. The derived sources use Euclidean distances and a closed-form thickness, exact for the convex domains of M2; nonconvex domains (M4) need distances through the domain. On a tapering gap a few per cent of the wall samples get one cell fewer than asked, because cells are discrete. Each cell is clipped by its nearest sites only (ALG-04, [note](../research/alg-04-neighbour-clipping.md)), so a relaxation iteration costs about O(N log N); a field may ask for at most 200,000 seeds, and the MCP site limit applies to the seed count.

## Boundary patches

The `patch.*` tools (BC-01, BC-02) name the boundary faces after import, so an agent or a person can define the patches of a FoehnCraft case without editing the STL. They work on any closed shell, convex or not. Each call reads the STL and a patch map, applies one operation and writes a **new** patch map (`koflcraft.patch-map` 1.0): the STL's SHA-256, the facet count, the patches with `name`, `role` and an optional `source_name`, and `facet_patch`, the patch index of every facet in file order. Every read checks that the map belongs to the STL and gives every facet exactly one patch with a unique name (BC-06). Names are FoehnCraft boundary names (1 to 64 ASCII letters, digits, `_`, `-`), so MSH 4.1, the FoehnCraft VTU and OpenFOAM carry the same names.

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
| `patch.rename`, `patch.set_role` | Rename (the new name must be free); set the role: wall, inlet, outlet, symmetry, interface or unspecified ([mapping](foehncraft.md#patch-names-and-roles-fc-04)) |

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

## MCP

Launch the server with read and write roots as in the [M1 workflow](m1-usage.md). Place the STL below a read root before calling the tools.

| Tool | Arguments |
|---|---|
| `mesh.build` | `geometry` (the STL), new `output` directory, optional `patches` map and `settings` ([mesh.md](mesh.md#from-an-assistant)) |
| `patch.*` | `surface`, `patches` and new `output` filenames and the operation's fields ([tools](tools.md)) |

To chain patch calls over MCP, make the write root a read root too, so a call can read the map the previous one wrote. The CLI uses the same engine and accepts the STL path as an explicit argument.

## Verification

`cargo test --release --locked -p mesh-engine --test patches` checks the patch tools against the Manifold ports recorded by hand, the exact evidence on the boxes, the map checks and the names and roles in every export. `cargo test --release --locked -p mesh-engine --test size_field` builds graded meshes on both fixtures and checks the achieved sizes, determinism, the estimate and the evidence digest. `cargo test --locked --test stl_workflow` compares each unit-box STL cell with the analytic reference, checks boundary patch areas, verifies binary STL with explicit labels, and exercises the skewed fixture plus malformed surfaces. `cargo m1 --require-gmsh` includes these tests in the workspace regression suite.

The [Manifold pipe-and-box case](../test-fixtures/manifold/README.md) checks its inlet, outlet and wall labels through the same import.
