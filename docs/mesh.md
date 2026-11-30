# `kofl mesh`: one command for every mesh

`kofl mesh` builds a mesh from a geometry file. How it meshes is a matter of
settings, not of the command: there is one command and one settings file.

```sh
kofl mesh pipe.stl mesh                           # all automatic, level coarse
kofl mesh pipe.stl mesh-fine --level fine         # finer: medium and fine, each sqrt(2) finer
kofl mesh pipe.stl mesh-2 --settings mesh/settings.json
kofl --check mesh pipe.stl mesh                   # the estimate only: cells, memory, files
```

The output directory holds what a solver needs:

| File | What it is |
| --- | --- |
| `foehncraft.vtkhdf` | the mesh for FoehnCraft (`--handoff vtu` writes `foehncraft.vtu` instead) |
| `report.json` | sizes, cell counts, layer thicknesses, volume and patch areas against the STL |
| `mesh-evidence.json` | the validation: closed cells, matching faces, no inverted face, digests of every file |
| `settings.json` | the settings of this mesh with every choice written out |

`--paraview` adds the ParaView files (`volume.vtu`, `walls.vtu`, `inlet.vtu`,
`outlet.vtu`, `mesh.vtm`) and `--gmsh` adds `mesh.msh` (MSH 4.1). MurmelCraft
opens `foehncraft.vtkhdf` directly.

**To change a mesh, edit its `settings.json` and run again with
`--settings`.** The file of the last run builds the same mesh again, so a
change is always one edit away from a mesh you know.

## Geometry

Today `kofl mesh` reads a closed STL; MurmelCraft surface files and block
topologies follow. The patches (which facets are inlet, outlet or wall) come
from, in this order:

1. `--patches FILE`, a patch map from the `patch.*` tools;
2. `<name>.patches.json` or `patches.json` beside the STL, if it was made
   for this STL (its `source_sha256` matches);
3. the STL's solid names: a solid named `inlet…`, `outlet…` or `…wall…`
   gets that role.

Every patch needs a role. A patch without one is refused with the command
that gives it one (`kofl call patch.set_role`); for a bare STL,
`kofl call patch.propose` finds the openings. A domain without any opening
(a closed cavity, walls only) is fine.

## Settings

Every key is optional; a missing key is chosen from the geometry. `{}` is a
complete settings file, and so is `{"size": {"level": "medium"}}`.

```json
{
  "format": "koflcraft.mesh-settings",
  "format_version": 1,
  "size":     { "level": "coarse", "min": 0.03, "max": 0.27, "sources": [] },
  "layers":   { "count": 3, "first_height": 0.0036, "growth": 1.4,
                "none_on": [], "yield_on": [] },
  "mesher":   { "default": "polyhedral", "core": "median_dual" },
  "shells":   [],
  "output":   { "handoff": "vtkhdf", "paraview": false, "gmsh": false },
  "advanced": { "tolerance": 0.0023, "rate": 0.4, "rim_size": 0.038 }
}
```

| Key | What it sets |
| --- | --- |
| `size.level` | `coarse` (default), `medium` or `fine`; each is sqrt(2) finer than the one before |
| `size.min`, `size.max` | smallest and largest cell size, in model units (`--min-size`, `--max-size`) |
| `size.sources` | local sizes from datum objects and coordinate regions, as `grading.add` takes them ([nonconvex-duct.md](nonconvex-duct.md#local-sizes-datum-objects-and-coordinate-regions)); `size.frames` names their frames |
| `layers.count`, `layers.first_height`, `layers.growth` | the wall layers: how many, the height of the first cell at the wall, the growth from layer to layer |
| `layers.none_on` | planar patches that grow no layers; the layers of the walls around run straight into them (symmetry-like side walls) |
| `layers.yield_on` | planar patches whose layers yield to the walls that cross them |
| `mesher.default` | `polyhedral`: a polyhedral core with wall layers everywhere. Hexahedra where a sweep fits (`auto`) follow |
| `mesher.core` | `median_dual` (default), `hex_core` (cubes in the bulk) or `voronoi` |
| `shells` | zero-thickness baffles, plates and fins, as `shell.add` takes them |
| `output.handoff` | `vtkhdf` (default) or `vtu` |
| `output.paraview`, `output.gmsh` | the viewer files (`--paraview`, `--gmsh`) |
| `advanced.*` | scaffold keys for experts: `tolerance`, `rate`, `rim_size`, `feature_angle`, `iterations`, `thickness`, `max_relative_geometry_error`, `max_wall_deviation`, `lloyd_iterations`, `wall_join`, `hex_core` |

Unknown keys are refused, so a typo never passes silently.

### Where the sizes come from

Every size the settings leave open is a fixed fraction of one length: the
equivalent radius of the smallest opening, sqrt(A / pi), or, without an
opening, 3 V / A of the domain (the radius of a sphere, half the side of a
cube). At level `fine` the largest cell is about a quarter of that length,
the first layer about 1/312 of it; `coarse` doubles every size. The result's
`size_basis` names the length and where it came from.

At `--level fine` with no other setting, `kofl mesh` builds exactly the mesh
of `mesh.setup_duct` with its defaults followed by `generate-duct …
polyhedral` (same partition, same files).

## From an assistant

The MCP server has the same command as the tool `mesh.build`: `geometry`,
`output`, and optionally `patches`, `settings`, `level`, `min_size`,
`max_size`, `handoff`, `paraview` and `gmsh` ([tools.md](tools.md)).
