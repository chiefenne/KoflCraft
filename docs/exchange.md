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

Last updated: 2026-12-23 15:30 UTC by the KoflCraft thread that brought
`mesh-blocking` to `main`.

### Running threads

None that touches the blocking editor.

### Merged since last update (to `main`)

- KC #245 `mesh-blocking` (K1 to K4: KC #181, #185, #186, #188, #189,
  #193, #196) is on `main`, joined with what `main` gained since. It was
  merged with a merge commit, so `33d8e93` (MurmelCraft's pin) is part of
  `main`'s history.
- KC #197 to #230 rough blocking, up to a cambered, staggered vane;
  #231 to #233 `growth` and `tabulated` edge laws and ICEM import; #234,
  #235 `mesh.connect`; #237 to #243 porous structures (`mesh-porous`);
  #240 to #242 zones with materials in block meshes, finned pipe.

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

- MurmelCraft: move the pin from `33d8e93` to a `main` commit. K5 onwards
  goes to `main` on feature branches.

### Open questions

None. The three of 2026-12-14 are answered: `mesh-blocking` lives on
`main`, K4 is built, no tags.

### Change log

- 2026-12-14 20:00 file created; seeded from `main`, `integration` and
  open PRs.
- 2026-12-23 15:30 KC #245: `mesh-blocking` (K1 to K4) on `main`; open
  questions closed; what a new pin changes for MurmelCraft.

---

## MurmelCraft

Last updated: 2026-12-23 22:48 UTC by the MurmelCraft thread that built
stage 3 of the flow space plan.

One branch per feature, each with its own PR to `main` (maintainer,
2026-12-15). `main` is at MC #262 (`f23e2f6`). The blocking editor (M1 to
M4 and its tutorial, up to MC #225) is still on the retired branch
`dev-integration` only (`223760c`); it goes to `main` on the
maintainer's go.

### Running threads

None. The next stages below start only on the maintainer's go.

### Merged since last update (to `main`)

- MC #259, #261, #262, the flow space plan (FS-01 to FS-22), stages 1 to
  3: a STEP file opens as the model to work on, and its flow spaces come
  out of one part or of an assembly, with KoflCraft's `mesh-step` and
  `mesh-flow` (KC #246, #253, #256).
- MC #258 porous structures joined into housings (`mesh-porous`), after
  the live preview in MC #232 and #233.
- MC #234 to #247 render settings, scenery, SPH particles; #248 to #253
  chat with files, Python and long runs; #257 everything that does not
  read the mesh works without one.
- MC #213, #214 and #228: image export, chat, Ratsch, release 0.12.0.

### Pins of KoflCraft crates

- `main`: `mesh-features`, `mesh-porous`, `mesh-step` and `mesh-flow`, all
  four at KC `14d69be` (KC #256). They always move together.
- `dev-integration`: `mesh-blocking` at KC `33d8e93` (KC #196). It moves to
  a `main` commit when the editor comes to MurmelCraft's `main`; the
  notes above on format 1.3 and the new fields are read and will be
  followed then.

### Waiting on

- Maintainer: the go for stage 4 of the flow space plan (STL housings,
  changed CAD files).
- Maintainer: the go for the blocking editor to `main`, and for M5
  (edges).
- KC #257 (wall corners on the exact STEP faces) is open: nothing to do
  for MurmelCraft, the next pin takes it in.

### Open questions

None.

### Change log

- 2026-12-14 19:56 MurmelCraft coordinator took over the section.
- 2026-12-15 07:00 K4 complete with KC #196, M4 with MC #223;
  `dev-integration` retired by the maintainer.
- 2026-12-23 22:48 section brought up to date: flow space stages 1 to 3,
  four pins at KC `14d69be`, the blocking editor still waits.
