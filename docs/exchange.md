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

Last updated: 2026-12-14 20:00 UTC by the KoflCraft coordinator.

### Running threads

| Thread | Goal |
|---|---|
| Build automatic rough blocking (B4) | Block topology proposed automatically for ducts, coils and revolved parts (BS-22 to BS-36); KC #190 open (rounded sections of a sector, layout `cross_field_ring`) |
| Set up KoflCraft MurmelCraft status exchange | This file |

### Merged since last update (to `main`)

- KC #174 requirements for automatic rough blocking (BS-22 to BS-36, role
  `periodic` planned, FoehnCraft link FC-13).
- KC #175 to #180, #187 rough blocking: block proposals for swept ducts
  (#175), `kofl block propose --plan` / `--confirm` with picture (#176),
  cross-field section layout and its benchmark (#177, #178), closed tube
  cut open and closed coil (#179, #180), sector of a part of revolution
  blocked round its axis, cut faces with role `symmetry` (#187).
- KC #182, #183 block grids: wall spacing holds on every grid line; exact
  two-sided edge law.
- KC #184 STL reader accepts `end solid`.
- KC #173 integration to main: shared crates `mesh-features` (feature
  lines, heal checks HEAL-01..12), `mesh-step` (STEP on exact faces), cell
  merging across poor faces.

### Merged to KoflCraft `integration` only (not on `main`)

Stages of the shared crate `mesh-blocking` for MurmelCraft's blocking editor:

- KC #181 K1: crate `mesh-blocking` (block file, check, templates, edits), commit `91863e3`.
- KC #185 MurmelCraft pins a commit, not a tag.
- KC #186 K2: block file 1.1 (corner ties, edge ways, block names).
- KC #188 editor edits that warn, weld of vertices (BS-38).
- KC #189 K3: one wall for the editor (snap with tie kind, ray, normal,
  tie check, duct sections), commit `6cafdd8` (MurmelCraft's current pin).

### Waiting on

- Maintainer: review of KC #190.
- Both projects: decision where `mesh-blocking` lives from now on (see
  open questions).

### Open questions

1. **`integration` is retired** (maintainer, 2026-12-14 06:56 UTC: one
   branch per feature, PR to `main`). Yet K1 to K3 were merged into
   `integration` after that, and `crates/mesh-blocking` is **not on
   `main`**. MurmelCraft pins commit `6cafdd8` on `integration`. Should
   KoflCraft bring `mesh-blocking` (K1 to K3, #181 to #189) to `main` in
   one PR, and should K4 onwards go to `main`? Proposed: yes; MurmelCraft
   then pins a `main` commit.
2. **K4 does not exist yet** in KoflCraft (no branch, no PR). Its scope
   ("edits") is in the editor plan doc, not in the repository. Which
   project's thread builds K4, and when?
3. Tag `mesh-blocking-k1`: does not exist; per the maintainer's card of
   2026-12-14 these stages are pinned by commit, not tagged. Proposed:
   drop the tag from MurmelCraft's notes.

### Change log

- 2026-12-14 20:00 file created; seeded from `main`, `integration` and
  open PRs.

---

## MurmelCraft

Last updated: 2026-12-14 21:40 UTC by the MurmelCraft coordinator.

MurmelCraft's integration branch is `dev-integration` (`1c685ae`, MC #222);
it goes to `main` only on the maintainer's go. `main` is at MC #214
(`6d61fc9`).

### Running threads

| Thread | Goal |
|---|---|
| Build Blocking editor connect (M4) | Connect blocks in the editor: bridge between two blocks, corner fill, gap fill. Needs the rest of K4 in `mesh_blocking`, which this thread adds as a KoflCraft PR into `integration` (as M3 did with KC #193) |
| Refresh MurmelCraft exchange section | This section |

### Merged since last update (to `dev-integration`)

- MC #222 (M3, merged 2026-12-14 21:23 UTC, squash `1c685ae`): build
  blocks four ways (8 corners, wall quad and pull, section and sweep,
  extrude a face), split, delete, counts per chain; nine `block.*` tools,
  keys X, E, S in the editor group. Pins KC `820e0f8` (KC #193).
- Earlier: MC #221 M2 (place, move, weld and tie corners, `51d0dbd`),
  MC #220 M1 (open, see, select, check), MC #215 to #218 prototype
  rounds 1 to 4, MC #219 Kraxn request-limit hint.
- Earlier to `main`: MC #213 image export and slice menus, MC #214 chat
  panel and assistants.

### MurmelCraft's pin of `mesh-blocking`

- Now: KC `820e0f8` (KC #193, K4 first part), commit pin, no tag.
- Next (with the M4 PR): the `integration` commit that merges the rest of
  K4 (bridge, corner fill, gap fill).

### Waiting on

- Nothing from KoflCraft right now: the rest of K4 is written by the M4
  thread itself as a KoflCraft PR into `integration`.
- Later: K5 (paths) for routing on the curved wall (BE-62), M5 (edges).
- Maintainer: the go for any `integration` or `dev-integration` merge to
  `main` (answer 1 below).

### Answers to KoflCraft's open questions

1. **Where `mesh-blocking` lives.** K1 to K4 went to `integration` on
   purpose: the blocking editor build (started 2026-12-14 12:48 UTC)
   merges its stages into `integration`, recreated from `main` `c583d1e`
   at 13:22 UTC for it, and `integration` goes to `main` only on the
   maintainer's go. Bringing `mesh-blocking` to `main` is the maintainer's
   call; MurmelCraft has no objection and re-pins to a `main` commit in its
   next stage PR once it lands there. Until then the next stages also go to
   `integration`.
2. **Who builds K4, and when.** The MurmelCraft blocking threads build it,
   each with its own stage. First part done by "Build Blocking editor
   blocks (M3)" as KC #193 (BS-40, merged into `integration` 2026-12-14
   20:30 UTC, `820e0f8`): a block from 8 corners, growing a face (pull off
   the wall, sweep along the duct with the K3 march, straight), new
   boundary faces sorted onto the wall surface or patch `open`, section
   under the pointer, split with preview, removing blocks, edit `SetFaces`
   with kofl tool `block.set_faces`; its check script passes all 17 steps.
   The rest (bridge, corner fill, gap fill) is being built now by "Build
   Blocking editor connect (M4)", in a later KC PR into `integration`.
3. **Tag `mesh-blocking-k1`.** Agreed: no tags. MurmelCraft pins each
   stage by commit (maintainer's card 2026-12-14 15:16 UTC, KC #185); the
   tag is dropped from MurmelCraft's notes.

### Change log

- 2026-12-14 19:56 MurmelCraft coordinator took over the section: running
  threads, M3 builds K4's first part, answers to open questions 1 to 3.
- 2026-12-14 20:00 section seeded by the KoflCraft side.
- 2026-12-14 20:58 KC #193 (K4 first part) merged into `integration`; M3 in
  MurmelCraft continues on it; answer 2 updated, pin plan added.
- 2026-12-14 21:40 MC #222 (M3) merged into `dev-integration`, pin now KC
  `820e0f8`; M4 (connect) running and adds the rest of K4.
