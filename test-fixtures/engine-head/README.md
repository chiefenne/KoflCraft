# Engine head: 4-valve pent roof (B3)

The fluid of one cylinder of a four-valve pent-roof head, with the valves
open, and a hand-made block template for it
([research/engine-head-template.md](../../research/engine-head-template.md)).
Made from round numbers, it belongs to no real engine.

- `head.step`: the fluid as one closed solid in millimetres (AP214), 120
  faces, every face named by its patch in `ADVANCED_FACE` (the reader
  shows the names in `step.inspect`).
- `head.stl` + `head.patches.json`: the same fluid as a binary STL in
  metres (31,808 facets) and its `koflcraft.patch-map` (patch of every
  facet).
- `head.landmarks.json` (`koflcraft.engine-landmarks`, metres): what a
  template maps by. It holds the bore, piston height, roof angle, ridge
  height and spark plug pocket. Per valve it holds the centre where the
  axis meets the roof plane, the axis, the head, recess, throat and stem
  radii, the lift, the stem boss (with `boss_rim`: the height where the
  boss cylinder leaves the port wall, per degree of azimuth, from the CAD
  edges) and the notch depth.
- `head-template.json`: the block template (`koflcraft.block-topology`
  1.0, metres). It has 1,920 blocks and 365,996 cells at 3 mm. It covers
  the chamber, the plug pocket, the four valve stacks and the ports to the
  inlet and outlet (patches `intake`, `exhaust`): each branch a swept
  O-grid, a column of blocks round each stem (the stem collar) and an
  O-grid round it and the boss, the trunk with both branch ends and the
  divider nose (`port_blocks.py`). Every wall lies on the exact STEP faces
  of its patch, the two intake notches included. Four `revolutions` hold
  each valve's core bands, seat-to-throat channel and stem collar on
  meridian planes, and the exhaust recesses too.

Geometry (z the bore axis, x from the intake side to the exhaust side, y
along the crank):

- Bore 86 mm, flat piston at z = -10.
- The roof planes are at 20° and meet the liner 4 mm above the deck. The
  ridge is at z = 19.65.
- The valve axes are normal to their roof plane. The intake heads have
  radius 14, at x = -19, y = ±21. The exhaust heads have radius 13, at
  x = 19, y = ±17. The lifts are 4 mm (intake) and 3 mm (exhaust).
- Each seat stack is revolved about its valve axis. From the chamber up it
  has a recess (radius r + 2, 1.5 deep), a flat step, the 45° seat cone, a
  60° throat chamfer and the throat (radius r - 2.5).
- Notches: the recess solid reaches 2 mm below the roof plane. Each intake
  recess passes the bore and cuts a notch into the top of the liner,
  0.91 mm deep at the roof and 0.47 mm at its floor. The floor is a
  crescent with two sharp tips (16° at the floor, 22° on the roof). The
  exhaust recesses stay 3 mm inside the bore.
- Siamese ports: each branch runs straight along its valve axis to 14 mm,
  then bends out and rises at 25° to the trunk start at x = ±58, z = 48.
  The bend radius stays above 1.6 port radii, so the inner wall of the
  bend never folds. Over the last part of the bend its
  section turns from round to D-shaped, flat side toward the other branch,
  and runs straight for 5 mm (the loft is cut where the bend ends and its
  end face extruded: as the loft's last section the D end bulged
  0.4 mm). The two D's end 2 mm apart, and with the flat 2 mm nose
  between them they start the trunk (a stadium with square
  corners at the nose), 40 mm to the inlet or outlet. The nose has no
  sharp cusps, so a hex grid can follow it.
- Stem bosses of radius 7 hang into the ports. Each ends 2 mm below the
  lowest point where its cylinder meets the port wall (28.9 mm above the
  roof plane on the intake axes, 27.2 on the exhaust), so its flat end is
  a full ring. A spark plug pocket of radius 6 sits 3 mm above the ridge.

Rebuild:

```sh
pip install gmsh
python3 test-fixtures/engine-head/make_head.py
python3 test-fixtures/engine-head/make_template.py
```

On Debian or Ubuntu, `gmsh` from pip needs `libglu1-mesa libxcursor1
libxinerama1 libxft2 libxrender1`. `make_template.py --size MM` sets the
cell size.

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like
the repository, from round numbers. There is no third-party data.
`make_head.py` builds the solid with the OpenCASCADE kernel of Gmsh (GPL).
Gmsh runs as a separate process for fixture preparation only, never
linked, as AGENTS.md allows. The STEP and STL files are its output, and
`make_head.py` renames the STEP faces itself. `make_template.py` and
`port_blocks.py` use the Python standard library only.
