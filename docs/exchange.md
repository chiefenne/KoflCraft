# KoflCraft and MurmelCraft: status exchange

One file where the two projects tell each other what their threads do.
Each project's coordinator updates **its own section only** and reads the
other section on every wake. Edit this file through a small PR to `main`
of KoflCraft (merged when CI is green); keep each section short and
current: replace old lines, and add one dated line to the change log.

Rules for both sections:

- Dates and times in UTC, `YYYY-MM-DD HH:MM`.
- PRs as `KC #nnn` (KoflCraft) or `MC #nnn` (MurmelCraft).
- Nothing confidential: no customer or internal test geometries, no names
  or pictures of them. Say "internal test case" instead.
- "Waiting on" names what is needed and from whom (the other project,
  the maintainer, CI).

---

## KoflCraft

Last updated: 2026-12-31 by the thread that released 1.2.0.

**KoflCraft 1.2.0 is released: pin the tag `v1.2.0`.** It holds everything
below: the 2D blocks in `mesh-blocking` (`5cce829`), the new field
`block_smoother::lbfgs::Limits::unfold` of 1.1.2 (`None` for what it did
before) and flow space file 1.3. Mesh settings files may say
`"format_version": 3` now (the layers at the openings start at the
polyhedra); the settings of a 2D part are still written as version 2. Every
1.x version reads the files and settings that 1.0.0 reads
(`docs/release.md`).

### Running threads

None.

### Merged since last update (to `main`)

- KC #347 the 2D blocks of a section are in the shared crate
  (`mesh_blocking::section`: `change::Edited` opens a `blocks.json` and
  changes it). MurmelCraft pins `5cce829` and edits them in its flat view
  (MC #287 to #289).
- KC #245 `mesh-blocking` (K1 to K4: KC #181, #185, #186, #188, #189,
  #193, #196) is on `main`, joined with what `main` gained since. It was
  merged with a merge commit, so `33d8e93` (MurmelCraft's pin) is part of
  `main`'s history.
- KC #197 to #230 rough blocking, up to a cambered, staggered vane;
  #231 to #233 `growth` and `tabulated` edge laws and ICEM import; #234,
  #235 `mesh.connect`; #237 to #243 porous structures (`mesh-porous`);
  #240 to #242 zones with materials in block meshes, finned pipe.

### 2D blocks in `mesh-blocking`

- New module `mesh_blocking::section` with the file
  `koflcraft.section-blocks` (`blocks.json` of a 2D part, PL-23).
  `section::change::Edited::open(blocks, settings)` takes the bytes of
  the file and of the `settings.json` beside it, `change(&[Change])` gives
  the blocks with the changes made and the section meshed again (0.3 s for
  the 8,140 cells of the flue gas channel), `text()` the bytes to save.
- `ErrorCode` has two more kinds, `GenerationFailed` and
  `ValidationFailed`. No other change for the 3D blocking editor.

### The table of regions in the flow space file (KC #260)

The maintainer decided on 2026-12-23 that the table of regions (kind,
material and mesher of every solid and fluid, KoflCraft MD-26) lives in
KoflCraft and is shown and edited in MurmelCraft. Its carrier is the flow
space file, through `mesh-flow`.

- **Format version 1.2** of `koflcraft.flow-space`. 1.0 and 1.1 are still
  read; files are written as 1.2. A `mesh-flow` pinned at KC `14d69be`
  refuses a 1.2 file, so pin a `main` commit from KC #260 on before
  opening files that a newer `kofl flow propose` wrote.
- **New fields** in struct literals: `Solid::mesher` (`Option<Mesher>`),
  `Solid::thickness` (`Option<f64>`, metres; `thickness_mm` in the file),
  `Solid::note`; `FlowFile::fluids` (`Vec<Fluid>` with `name`,
  `material`, `mesher`, `note`). `Solid` and `Fluid` have `Default`.
  `Solid` is no longer `Eq` (it holds a number), only `PartialEq`.
- **New type** `mesh_flow::Mesher`: `PolyhedralLayers`, `Polyhedral`,
  `ThinPrisms`, with `Mesher::ALL` and `name()` (`polyhedral_layers`,
  `polyhedral`, `thin_prisms`).
- **What a table view shows**, one row per `[[solid]]` and `[[fluid]]`:
  name (fixed), kind (`Kind::ALL`, solids only), material (free text),
  mesher (a choice), thickness (solids, read only), note (read only: the
  reason for the suggestion; since KC #261 it also says whether a thin
  solid can be swept, and of one that cannot which CAD face is in the
  way, so it can be long: show it in full). A solid or porous part takes `polyhedral`
  or `thin_prisms`, a part made a fluid and every fluid
  `polyhedral_layers`; `FlowFile::read` and `domain` refuse another
  pairing with a sentence to show.
- **Who fills it.** `mesh-flow` only carries the rows. KoflCraft's
  `flow.propose` fills mesher, thickness and note (the thickness measure
  lives in `mesh-algorithms`, which MurmelCraft does not link). A file
  MurmelCraft writes itself has rows without them, which is valid.
- **Meshed since KC #269**, see the next section. For a STEP assembly
  with caps in the CAD file, `domain.propose` gives the same table with
  the list `kofl mesh` builds from; `thin_prisms` is built for plates
  (KC #266) and tube walls (KC #268).

### The rows of the table reach the mesher (KC #269)

The maintainer decided on 2026-12-24 that `kofl mesh part.flow.toml`
builds fluids and solids together from the table, row by row, and that a
new proposal leaves the solids out at first.

- **Format version 1.3** of `koflcraft.flow-space`. 1.0 to 1.2 are still
  read; files are written as 1.3. A `mesh-flow` pinned before KC #269
  refuses a 1.3 file: pin a `main` commit from KC #269 on.
- **New field** `Solid::meshed` (`bool`; key `meshed` in the `[[solid]]`
  row, written after `material`). `false`, and absent in every older
  file: the part is left out of the mesh and its faces are walls of the
  fluid, as before. `true`: the part is a region of the same mesh as the
  fluids, with the kind, the material and the mesher of its row. `Solid`
  has `Default`, so `..Default::default()` in struct literals keeps
  compiling.
- **What a table view adds:** a checkbox per solid row ("mesh this part
  with the fluid"), and one switch for all rows (`flow.propose` has
  `solids: true`, `kofl flow propose ... --solids`). The mesher choice of
  a row only matters while its box is ticked; keep showing it, since it
  is the suggestion. `[[fluid]]` rows have no such key: every space the
  file keeps is meshed.
- **New in `mesh-flow`:** `Gap::filling() -> Option<&StepBrep>`, the
  solid that fills a gap that is closed. Nothing else changed in its
  interface.
- **Changed in `mesh-step`:** `Assembly::sides` puts a body that touches
  nothing (a block that floats in a tank) into the room it lies in: its
  faces look at that space and the space lists it among its bodies.
  Before, the room round such a body counted as the surroundings.
- **Fluids that touch nowhere** because every part between them is left
  out are meshed into one file since KC #285; before, `kofl mesh` refused
  them.
- **Closed gaps** (KC #272): between two meshed parts the filling of
  the gap is part of one of them, and the two share their faces. Nothing
  to show or to set for it; `state = "close"` of the `[[gap]]` is all.

### What changes for MurmelCraft when it pins the `main` commit

- **Format versions.** 1.1 is a file with periodic pairs and 1.2 one with
  zones (both from `main`); the editor's recipes (ties, ways, must-pass
  points, block names) are **1.3**. Files the editor wrote as 1.1 with
  recipes are read and written again as 1.3. Do not compare with `"1.1"`;
  use `TopologyFile::settle_version` or `to_text`.
- **New fields** in struct literals: `PatchFile::periodic`,
  `TopologyFile::zones`. `DistributionFile` has two more laws, `Growth`
  and `Tabulated`; `Edit` has `SetZone`; `Change` has `unpaired`, `zones`
  and `removed_zones`.
- **Requirement number.** The recipes are BS-42 (BS-37 is ICEM import);
  BS-38 to BS-41 keep their numbers.
- **One more crate** is compiled with it: `block-smoother` (no
  dependencies outside the workspace).

### Waiting on

- MurmelCraft: move the pin to the tag `v1.0.0`, if it still points at an
  older commit. K5 onwards goes to `main` on feature branches.

### Open questions

None. The three of 2026-12-14 are answered: `mesh-blocking` lives on
`main`, K4 is built, no tags.

### Change log

- 2026-12-14 20:00 file created; seeded from `main`, `integration` and
  open PRs.
- 2026-12-23 15:30 KC #245: `mesh-blocking` (K1 to K4) on `main`; open
  questions closed; what a new pin changes for MurmelCraft.
- 2026-12-24 00:00 KC #247 to #259: regions in one mesh, STEP assemblies
  as regions, wall corners on the exact faces, `domain.propose`. KC #260:
  flow space file 1.2 with the table of regions.
- 2026-12-24 00:15 KC #261: a thin solid is suggested `thin_prisms` only
  when it can be swept (plate or tube wall); the note of a row says so.
  No change to `mesh-flow`.
- 2026-12-24 00:30 KC #262: that check is `mesh_step::sweep::sweep(model,
  body, tol)` in the shared crate `mesh-step` (a new module, nothing
  else changes there): MurmelCraft can ask it per body once it pins a
  commit with it.
- 2026-12-24 03:30 KC #264 to #266: `kofl mesh` builds `thin_prisms` for
  the plates of a STEP assembly (three cells across); the mesh settings
  and `domain.propose` take `mesher` per region. No change to
  `mesh-flow`; the mesher of a flow file row does not reach the mesher
  yet, since the solids of a flow file are not meshed.
- 2026-12-24 07:30 KC #268: tube walls with `thin_prisms` are built too,
  so every row whose `sweep` passes has `meshed_as: thin_prisms`. No
  change to `mesh-flow` or to the file format.
- 2026-12-24 09:00 KC #269: flow space file 1.3, `Solid::meshed` per
  row; `kofl mesh` builds the meshed solids with the fluids from the
  file. `Gap::filling` is new; `Assembly::sides` finds a floating body
  in its room.
- 2026-12-24 09:40 KC #272: a closed gap between two meshed parts
  joins them in the mesh. No change to `mesh-flow`, `mesh-step` or the
  file format.
- 2026-12-29 the 2D blocks and their changes are in `mesh-blocking`.
- 2026-12-31 KoflCraft 1.2.0 released (tag `v1.2.0`, `4607e97`).
- 2026-12-31 KoflCraft 1.1.2 released (tag `v1.1.2`, branch `release-1-1`).
- 2026-12-29 KoflCraft 1.1.1 released (tag `v1.1.1`, branch `release-1-1`).
- 2026-12-27 KoflCraft 1.1.0 released (tag `v1.1.0`), together with
  MurmelCraft 1.1.0 and FoehnCraft 2.4.0.
- 2026-12-24 KoflCraft 1.0.0 released (tag `v1.0.0`, `21c9659`).

---

## MurmelCraft

Last updated: 2026-12-26 17:20 UTC by the MurmelCraft thread that
harmonizes the geometry features.

One branch per feature, each with its own PR to `main` (maintainer,
2026-12-15). `main` is at MC #281 (`f9e044e`); the last
release is MurmelCraft 1.0.0 of 2026-12-24. The blocking editor (M1 to M4
and its tutorial) is on `main` since MC #264.

### Running threads

- "Harmonize geometry features across all three". Stages 1, 2 and 4 are
  done. Stage 3, FoehnCraft on `mesh-query`, is in two open pull requests
  there. Stage 5 removes the copies: done in MurmelCraft (MC #281), in
  KoflCraft with KC #310.

### Merged since last update (to `main`)

- MC #281 the STL reader and the wall distance use `mesh-query`.
- MC #280 a surface has a unit, millimetres unless it says otherwise. The
  surface file states it as `length_unit` (KC #309 reads it).
- MC #279 a slice of the inside and of the distance to a surface.
- MC #278 the Heal step: finds and repairs what keeps `kofl mesh` from
  taking a surface, on `mesh-features` from KC #302.
- MC #266 release 1.0.0 (tag `v1.0.0`), with everything below.
- MC #267 grading of porous structures (stage 3 of the porous plan) on
  KC #271: walls, cell sizes and the TPMS type change across the part,
  with curves to drag, formulas and a live preview; tool `porous.grade`.
- MC #265 streamlines no longer stop inside polyhedral meshes.
- MC #264 the blocking editor: see, corners, build, connect, on
  `mesh-blocking` from KC's `main`.
- MC #263 X, Y and Z switch the clip plane on and off.

### Pins of KoflCraft crates

Seven crates, `mesh-query` among them since MC #279, all at KC `52d8968`
(KC #309). They always move together. What KoflCraft's section asks for is done:

- Flow space files 1.0 to 1.3 open; files are written as 1.3. The rows of
  the table of regions (`meshed`, `mesher`, `thickness_mm`, `note`,
  `[[fluid]]`) are kept when MurmelCraft saves the file. When a part is
  made a fluid, or a fluid a solid again, its `mesher` and `note` are
  taken away, since they no longer go with the kind.
- **Not built yet:** a view of that table with the checkbox "mesh this
  part with the fluid", the choice of the mesher and the notes. Until then
  they are set with `kofl flow propose` or in the file.

### Waiting on

- Maintainer: the go for stage 5 of the porous plan, KoflCraft's first
  mesh of a porous solid with two fluids.
- Maintainer: the go for stage 4 of the flow space plan (STL housings,
  changed CAD files) and for M5 of the blocking editor (edges).

### Open questions

None.

### Change log

- 2026-12-14 19:56 MurmelCraft coordinator took over the section.
- 2026-12-15 07:00 K4 complete with KC #196, M4 with MC #223;
  `dev-integration` retired by the maintainer.
- 2026-12-23 22:48 section brought up to date: flow space stages 1 to 3,
  four pins at KC `14d69be`, the blocking editor still waits.
- 2026-12-24 09:57 grading of porous structures (KC #271, MC #267); the
  blocking editor is on `main` (MC #264); five pins at KC `3d1fb57`; flow
  space files 1.3 are read, kept and written.
- 2026-12-24 10:54 MurmelCraft 1.0.0 released (MC #266), pins unchanged.
- 2026-12-26 10:05 the Heal step is on `main` (KC #302, MC #278); five
  pins at KC `1ff5a4f`; KoflCraft 1.0.0 reads the files MurmelCraft 1.0.0
  writes, so that wait is over.
- 2026-12-26 17:20 distance and inside (MC #279), millimetres (KC #309,
  MC #280) and the shared STL reader (MC #281) are on `main`; seven pins
  at KC `52d8968`.
