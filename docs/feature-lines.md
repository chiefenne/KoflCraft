# Feature lines: prepare a surface for meshing

A feature line is a line on the surface the mesh must follow: a rim, the
curve where two pipes meet, the edge of a valve seat. KoflCraft keeps only
the lines marked `keep` and meshes over every other one (requirements
FE-01 to FE-16). The marks live in the **surface file** (`.vtkhdf`), the
same file MurmelCraft opens, shows and edits.

## The steps

| Step | Tool | What it does |
|---|---|---|
| 1 Detect | `edge.detect` | finds the lines (chains of sharp edges, open or closed) and stores them unmarked |
| 2 Keep or relax | `edge.propose` | proposes a class for every line for the cell size of the mesh and lists the small features |
| look | `edge.list`, `feature.small` | every line with class, who set it, reason, length, turn and place; every small feature with what the mesh does |
| by hand | `edge.set`, `feature.small` with `relax`, `resolve` + `cell_size` or `auto` | marks lines keep, relax or back to automatic; lets the mesh go over a small feature, or gives a thin gap or wall a cell size of your choice |
| 3 Mesh | `kofl mesh prepared.vtkhdf out` | follows exactly the kept lines of the file |

```sh
echo '{"surface": "part.stl", "patches": "ports.json", "output": "proposed.vtkhdf", "cell_size": 3}' > propose.json
kofl call edge.propose --input propose.json
echo '{"surface": "proposed.vtkhdf"}' > list.json
kofl call edge.list --input list.json
echo '{"surface": "proposed.vtkhdf", "output": "prepared.vtkhdf", "class": "keep", "lines": [17]}' > set.json
kofl call edge.set --input set.json
kofl mesh prepared.vtkhdf mesh
```

`edge.propose` detects first when the input has no lines, so step 1 is
only needed to look at the lines before any proposal or to change the
angles (`strong_deg` 40, `weak_deg` 20).

## The rules

- **Kept automatically:** a line the surface turns 40 degrees or more
  across on average, at least 2 cells long, with both ends at a corner or
  another kept line. Open borders and borders between two patches are
  always kept and cannot be relaxed.
- **Relaxed automatically**, each with its reason: short stubs, shallow
  lines, the lines between the facets of a curved face, the weaker line
  beside a sliver narrower than a cell, lines shorter than the cells,
  lines that end in the open.
- **Marks by hand always win.** They are stored on the surface's points,
  so a new proposal with another cell size or a new detection with other
  angles keeps them. The lines that depend on a mark are proposed again,
  so line numbers can change after `edge.set`: read them from `edge.list`.
- **A narrow ring is resolved.** A face narrower than a cell between
  sharp lines (a chamfer, a valve seat, a small step) keeps all its lines
  when it is at least as wide as the smallest cell (`min_size`) and at
  least four cells long. It is listed as a narrow face with the action
  `resolve` and its width: `kofl mesh` gives the wall there cells of that
  width, and the wall layers taper to 5 percent of the width at the
  ring's lines, growing back to their height along the wall. A narrower or shorter face (a sliver)
  gives up its weakest line, so the mesh goes over it; keep that line by
  hand and both lines stay.
- **Small features:** short lines, sharp lines with a loose end and
  slivers are relaxed; narrow rings are resolved (above). A thin gap
  narrower than one cell that ends blind (a clearance groove, a blind
  slot) is `cap`: `kofl mesh` closes it with a flat wall across its mouth
  before meshing (the wall around it is split where the cap meets it, the
  cap takes the patch of that wall; `capped_gaps` in the report). A gap
  open at both ends (a passage of the flow) is never capped. Any other
  thin gap or wall gets three cells across
  (`resolve` with the cell size). A gap thinner than three of the
  smallest cells (`min_size`, a sixth of the cell size unless given) is
  `stop`: `kofl mesh` stops before meshing and names it. Then allow
  smaller cells (`advanced.thickness.min_size`), close the gap in the
  geometry, or let the mesh go over it:
  `{"surface": "a.vtkhdf", "output": "b.vtkhdf", "relax": [26]}` for
  `feature.small`, or resolve it with a cell size of your choice:
  `{"surface": "a.vtkhdf", "output": "b.vtkhdf", "resolve": [26],
  "cell_size": 0.05}` (thin gaps and walls only).

`kofl mesh` of a prepared file takes from it (HEAL-07, HEAL-09):

- the smallest gap cell `feature_settings.min_size`: the smaller of it
  and the settings' (`advanced.thickness.min_size`) is used, and the
  report names both with a warning when they differ
  (`scaffold.build.feature_lines.gap_min_size`);
- the zones `feature_settings.min_size_zones` (a ball or box with its own,
  smaller smallest cell): a gap inside a zone is compared with the zone's
  size;
- a cell size set by hand on a thin gap or wall: the gap no longer stops
  the run, and the box around its walls gets that cell size in the wall
  and the volume (the gap is matched by place, so a remesh of the file
  finds it again).

A file with marked lines is meshed with these marks; no setting is
needed. An STL or a file without lines is meshed as before (every edge
over `advanced.feature_angle`), or with the automatic proposal made
inside the mesher when `advanced.feature_lines` is set
([mesh.md](mesh.md#feature-lines-follow-only-the-lines-worth-keeping)).
In both cases the mesh report lists the outcome under
`scaffold.build.feature_lines`. The run report `foehncraft.report.toml` (or
`OUT.report.toml` on failure) names each small feature and marked line by
its number in the file, with the cells near it and whether the wall follows
it ([mesh.md](mesh.md#the-run-report)).

## Surface file 1.1

Every version may say the unit of its points in the attribute `length_unit`
of `/VTKHDF` (`mm`, `cm`, `m` or `in`); a file with `step_sha256`, cut from
a STEP file, is in metres; any other is taken as the STL it came from, in
millimetres ([mesh.md](mesh.md#units)).

Format 1.0 is MurmelCraft's surface file (its `docs/surface-file.md`): a
VTKHDF PolyData with the points, the triangles as `Polygons`, the patch
of each triangle and the patch names, roles, source names and colours.
Format 1.1 adds the lines; a 1.0 file still opens, and ParaView and VTK
open a 1.1 file (checked with VTK 9.7.2).

```text
/VTKHDF                     murmelcraft_surface = "1.1"; koflcraft_version
                            when KoflCraft wrote the file
  Lines                     NumberOfCells [1], NumberOfConnectivityIds [1],
                            Offsets [l + 1], Connectivity (i64): one
                            polyline per feature line through the point
                            numbers; a closed line repeats its first point
  CellData                  l + m entries each: the l lines first, then the
                            m triangles (VTK's cell order of a PolyData)
    patch        i32        -1 on a line
    edge_class   i8         0 unmarked, 1 keep, 2 relax; -1 on a triangle
    edge_origin  i8         0 automatic, 1 by hand; -1 on a triangle
    edge_reason  i16        the reason code; -1 on a triangle
  FieldData
    feature_settings [1]    JSON: {"detect": {...}, "propose": {...},
                            "cell_size": x, "min_size": x,
                            "min_size_zones": [{"shape": "ball",
                            "centre": p, "radius": r, "min_size": x} or
                            {"shape": "box", "lo": p, "hi": p,
                            "min_size": x}]}
    small_features [1]      JSON: [{"number", "kind", "size", "cell",
                            "location", "area", "lines", "triangles",
                            "action", "cell_size" (with action resolve),
                            "by_hand", "cap": {"wall", "area",
                            "removed_area"}, "not_capped": {"why", ...}}]
    heal_log [1]            JSON (written by whoever healed the surface): {"source",
                            "entries": [{"step", "repair", "item", "kind",
                            "at", "bounds", "points": [before, after],
                            "triangles": [before, after], "by_hand",
                            "note"}]}
```

Reason codes: 1 open border, 2 border between two patches, 3 sharp, long
and connected, 4 kept by hand, 9 stub, 10 shallow, 11 shorter than the
cells, 12 facet of a curved face, 13 beside a narrow face, 14 ends in the
open, 20 relaxed by hand; 0 not proposed yet. Small feature kinds:
`short_line`, `loose_sharp_line`, `narrow_face`, `thin_gap`, `thin_wall`;
actions `relax`, `resolve`, `stop`, `cap`.

A mark by hand is the pair `edge_origin` 1 and `edge_class` 1 or 2 on a
line. A program that changes a mark sets these two (and reason 4 or 20)
and may leave everything else; KoflCraft proposes the dependent lines
again when it next runs `edge.propose` or `edge.set` on the file. The
strings in the field data are variable-length, as in format 1.0.

The JSON of these strings is defined once, in `mesh-features`
(`FeatureSettings`, `StoredSmall`, `HealLog`); every key after
`lines` in `small_features`, the zones and the heal log are optional, so
older files read unchanged.

Detection, the proposal and the small-feature finder are the crate
`mesh-features` of this repository, which depends on nothing but `serde` and `mesh-query`
so that MurmelCraft can use the same code. The HDF5 layer stays with each
program.
