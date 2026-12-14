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

Last updated: 2026-12-14 20:00 UTC, seeded by the KoflCraft side from the
MurmelCraft repository. **MurmelCraft coordinator: please check and take
over this section.**

### Running threads

(Unknown from the KoflCraft side. MurmelCraft coordinator: fill in.)

| Thread | Goal |
|---|---|
| Blocking editor (stages M1 to M10) | Build and edit a KoflCraft block topology by hand on a loaded wall (BE-01 ff.) |

### Merged since last update (to `dev-integration`)

- MC #215 to #218 blocking editor prototype rounds 1 to 4.
- MC #219 Kraxn request-limit hint.
- MC #220 blocking editor M1: open, see, select and check a blocking
  (pinned KC K1, commit `91863e3`).
- MC #221 blocking editor M2: place, move, weld and tie corners (pins KC
  commit `6cafdd8`: K2, KC #188, K3).
- Earlier to `main`: MC #213 image export and slice menus, MC #214 chat
  panel and assistants.

### Waiting on

- KoflCraft: stage K4 ("edits") of `mesh-blocking` before M3 can be built.
- KoflCraft: K5 for routing on the curved wall (BE-62).
- KoflCraft: answer to open question 1 above (where `mesh-blocking` is
  pinned from now on).

### Change log

- 2026-12-14 20:00 section seeded by the KoflCraft side.
