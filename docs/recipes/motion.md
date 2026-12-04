# Meshes that move

Part of the [Recipes](../recipes.md): short command sequences for the
motion bundle, the meshes of one cycle of a moving piston or valve for
FoehnCraft. The format is described in
[motion-bundle.md](../motion-bundle.md); pictures of complete cases are on
the gallery page [Meshes that move](../gallery/motion.md). `kofl` is
`target/release/kofl`, and outputs must not exist yet (IO003: delete or
rename the old one).

The recipes carry the temporary number KE0 (the stage of the engine
plan) until the pull request of this feature gives them its number.

| # | Recipe |
|---|---|
| KE0 | [Write and check a motion bundle](#motion-build) |
| KE0b | [Keep the layers near one thickness](#motion-layers) |
| KE0c | [Give your own motion law](#motion-law) |
| KE0d | [Read what the check says](#motion-check) |

---

<a id="motion-build"></a>
## KE0. Write and check a motion bundle

One JSON file is the whole input; every key but `case` has a default:

```json
{"case": "cylinder_piston", "bore": 0.086, "stroke": 0.086, "rod": 0.148,
 "compression_ratio": 10.0, "core_cells": 6, "radial_cells": 5, "axial_cells": 10}
```

```
kofl --check motion build cylinder.json cylinder   # cells of every mesh, nothing is built
kofl motion build cylinder.json cylinder
kofl motion check cylinder
```

`cylinder/` holds `motion.json` (the index: bodies, laws, epochs, events,
certificate), `epoch_000.vtkhdf` (the mesh, with the point array
`weight_piston`) and `mesh-evidence.json`. The mesh file is an ordinary
blocked VTKHDF file: MurmelCraft and ParaView open it as the mesh at
rest. FoehnCraft takes the directory as `[mesh_motion] bundle = "cylinder"`.

The other case is `"case": "valve_in_pipe"` (keys `stem_radius`,
`port_radius`, `valve_radius`, `pipe_radius`, `port_length`,
`head_thickness`, `pipe_length`, `lift_min`, `lift_max`, the cell counts
`port_cells`, `gap_cells`, `side_cells`, `below_cells`, `radial_cells`).
`core_cells` is a quarter of the cells around the axis in both cases.

<a id="motion-layers"></a>
## KE0b. Keep the layers near one thickness

With one mesh the layers between head and piston stretch by the
compression ratio. `layers` renews the mesh instead (leave `axial_cells`
or `gap_cells` out then):

```json
{"case": "cylinder_piston", "layers": {"spacing": 0.004, "growth": 1.5, "min": 2}}
```

A layer may be `spacing / growth` to `spacing * growth` thick; when it
leaves that range an event ends the epoch and the next mesh has
`round(height / spacing)` layers, at least `min`. Each event writes a
`transfer_<k>.h5` with the overlap volume and centroid of every pair of
an old and a new cell, which is what a conservative second-order
hand-over needs. A smaller `growth` gives more events and less
stretching; `event_step` (1° by default) is how often the rule looks.

When a build fails with `MOT001` and a sentence like "the largest aspect
ratio … is above max_aspect_ratio", the mesh breaks a limit of the
certificate at the angle named: add `layers`, change the cell counts, or
relax `limits` (`min_volume_ratio`, `max_non_orthogonality_deg`,
`max_aspect_ratio`, `max_boundary_deviation`, `closure`).

<a id="motion-law"></a>
## KE0c. Give your own motion law

`motion` replaces the default law of the body. A lift table over a 720°
cycle, flat while the valve rests:

```json
{"case": "valve_in_pipe", "period": 720.0,
 "layers": {"spacing": 0.001},
 "motion": {"kind": "table", "interpolation": "monotone_cubic",
            "theta": [0.0, 330.0, 360.0, 400.0, 450.0, 500.0, 540.0, 570.0],
            "s":     [0.0005, 0.0005, 0.002, 0.006, 0.009, 0.006, 0.002, 0.0005]}}
```

`s` is the displacement along the axis of the body in metres: the lift
for the valve (it must stay above 0, a closed valve is not part of
format 0.2), and 0 down to minus the stroke for the piston. Kinds:
`crank_slider` (`stroke`, `rod`, `pin_offset`, `tdc`), `harmonic`
(`amplitude`, `phase`) and `table` with `linear`, `cubic_periodic`
(smooth, two continuous derivatives, can overshoot next to a flat part)
or `monotone_cubic` (never leaves the range of two neighbours). The
table repeats after `period`; do not repeat the first point.

<a id="motion-check"></a>
## KE0d. Read what the check says

`kofl motion check DIR` reads only the files. It prints the report and
ends with exit code 0 when everything holds:

- `passed`: true, and `failures`: empty.
- `laws[]`: how far its own evaluation of each law is from the 13 values
  in the index (`largest_difference`, against `tolerance`).
- `epochs[].certificate`: the worst numbers of each mesh over its valid
  range, and `largest_difference` to the numbers in the index.
- `expected_volumes`: the domain volume computed again at the angles of
  the index; a solver's replay must reproduce the same numbers to 1e-12.
- `events[].closure`: `rows` (each new cell is filled), `columns` (each
  old cell is handed over completely), `moments` (the overlap centroids
  reproduce the old centroid) and `identity`, all near 1e-15.

A bundle that cannot be read ends with `MOT002` (a missing file, a file
that differs from its digest, an unknown version). A bundle that reads
but does not hold ends with `MOT003` and the first failure as a
sentence; `kofl call motion.check --input check.json` with
`{"bundle": "DIR"}` prints the full report in the result envelope.
