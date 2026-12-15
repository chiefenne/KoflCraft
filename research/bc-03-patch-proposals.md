# BC-03 patch proposals and BC-05 boundary-condition skeleton

Date: 2026-11-25. Tools `patch.propose` and `bc.skeleton`; engine modules
`mesh_engine::proposals` and `mesh_engine::skeleton`.

## Goal

An engineer (or an agent) with a bare closed STL should name boundary
faces, not pick triangles. `patch.propose` splits the surface into the faces
a person would name, says what each one is and writes a patch map; the only
decisions left are the roles of the openings and of the planes on the
bounding box. `bc.skeleton` then writes the FoehnCraft case skeleton.

Guided flow: `patch.propose` → `patch.set_role` / `patch.rename` /
`patch.merge` (as the result's `next` line says) → `bc.skeleton`.

## Method (clean room, papers only)

1. **Regions** are the facets connected across smooth edges (dihedral turn
   at most `feature_angle_deg`, default 30°), the sharp-edge step of
   hierarchical face clustering (Garland, Willmott, Heckbert, *Hierarchical
   face clustering on polygonal surfaces*, I3D 2001).
2. **Primitive per region** from the area-weighted Gauss map
   N = Σ a nnᵀ (Attene, Falcidieno, Spagnuolo, *Hierarchical mesh
   segmentation based on fitting primitives*, The Visual Computer 2006;
   normal-cone tests of Lukács, Martin, Marshall, *Faithful least-squares
   fitting of spheres, cylinders, cones and tori*, ECCV 1998):
   - plane: every normal within `plane_angle_deg` (1°) of the mean normal;
   - cylinder: the smallest eigenvalue of N/A (mean sin² between normals
     and the axis) is at most sin²(max(1°, 0.57°)); the axis is its
     eigenvector; the axis point is the least-squares meeting point of the
     normal lines in the plane across the axis; the radius is the mean
     corner distance, accepted when the corner distances spread by at most
     `fit_tolerance` (2 %);
   - sphere: the least-squares meeting point of all normal lines, the same
     corner test;
   - otherwise freeform.
   Corners, not facet centroids, give the radius: on a CAD strip cylinder
   every corner lies on the surface, every centroid inside it.
3. **Openings** are planar regions the port detection (`ports.rs`) scores at
   least 0.9 (round pipe ends: circularity × pipe-end rim), or planar caps
   whose whole rim turns away at 60° to 120° into exactly one neighbouring
   region (a pipe of any section). **Box sides** are the other planes lying
   on a side of the bounding box (`xmin` … `zmax`).
4. **The cut faces of a sector** (added 2026-12-14, see below): two plane
   faces of a part cut out of a body that repeats round an axis.
5. **The cut face of a half model** (added 2026-12-15, see below): the
   one plane face of a body of revolution cut through its axis, when
   step 4 found no pair.
6. **Map**: openings `opening_1…` (by area), box sides by side, the cut
   faces of a sector as `symmetry_1` and `symmetry_2` and the cut face
   of a half model as `symmetry` (role symmetry),
   everything else in `walls` (role wall), or one patch per region
   (`plane_1`, `cylinder_1`, `sphere_1`, `wall_1`) with
   `merge_walls: false`. Openings and box sides get no role.

## Why not variational shape approximation (VSA) here

VSA (Cohen-Steiner, Alliez, Desbrun 2004) with L²¹ (normal) proxies is the
candidate the requirement names. It partitions by planar proxies, so a
cylinder becomes k flat bands and the result depends on k and the seeds.
For boundary conditions the faces end where the engineer's faces end, at
creases; within a smooth region everything is usually one wall. The
feature-edge split is exact and deterministic, and the Gauss-map fit gives
the evidence (axis, radius) VSA would not. VSA stays the candidate for
splitting smooth regions (a plane blended into a cylinder) if a fixture
needs it.

## Results (release build, container)

| Surface | facets | regions | time | proposal |
|---|---:|---:|---:|---|
| unit box | 12 | 6 | <0.1 ms | `xmin` … `zmax`, all without role |
| CAD round pipe, 64 sides | 256 | 3 | <1 ms | 2 openings (score > 0.99), cylinder r = 0.5 exactly |
| icosphere, 3 levels | 1,280 | 1 | <1 ms | sphere with the analytic centre and radius (1e-9) |
| cooling jacket | 24,732 | 48 | 16 ms | the two 96-gon pipe ends are the openings; the eight square block faces (score 0.57) are not; cylinders r = 60, 64, 66 |
| Manifold | 90,894 | 9 | 70 ms | openings = the hand-recorded port caps; 4 outer box faces as box sides; rest `walls` |

The classical alternative, feature-angle splitting alone (`patch.split`),
gives the same regions on these surfaces but names them `<patch>_1…`
without saying which is an opening, a box side or a cylinder.

## The cut faces of a sector (2026-12-14)

A bowl or a chamber is often meshed as one sector between two planes
through its axis, and the blocking of such a sector (BS-24) starts from
its two cut faces with the role symmetry. Before this step a proposal
knew planes on the bounding box only: the cut face in the plane y = 0 was
the box side `ymin` without a role, the one at 45° went into `walls`, and
the engineer selected both with `patch.select_plane`, typing a point and
a normal for each.

**Method.** The cut planes are faces of the part, so nothing has to be
searched in the space of all planes: the candidates are the plane regions
of step 2. Two of them are the cut faces of a sector when all of this
holds:

1. the whole part lies behind both planes (within 1e-5 of its extent), so
   it fills a wedge between them and turned copies do not overlap;
2. the wedge is a whole fraction of a turn, 360° / n with n ≥ 3 (within
   0.1 % of n);
3. the two faces meet (they share an edge, which lies on the axis, the
   line the two planes meet in);
4. each face is the other turned about the axis: the same area, centroid
   and extent in (distance from the axis, height along it), within
   `fit_tolerance` (2 %) of the area and of the face's diagonal;
5. the same other faces of the part end on both, as the walls of a body
   that repeats round the axis run from one cut to the other;
6. no other pair of faces of the part passes 1 to 5.

Openings (step 3) are never candidates. The report gives the axis, the
angle, n and `revolved`, the share of the other faces' area whose normals
lie in the plane through the axis and the facet (within 5°): 1 for a body
of revolution, less for a body that only repeats (a bowl with eight bumps
on its wall: 0.74).

**Why each test.** Every test is there for a part that passes all the
others, and each is a case of
`faces_that_only_look_like_cut_faces_are_left_alone`:

| Part | Looks like a sector because | Fails |
|---|---|---|
| prism over a triangle with an apex of 50° | two alike faces that meet, same walls | 2: 360 / 50 is no whole number |
| prism at 45° with legs of 1 and 2 | 45°, the faces meet, same walls | 4: not alike |
| keyhole: a wedge of 45° closed by a round head | 45°, alike, meet, same walls | 1: the head swells out past both planes |
| prism over an equal-sided triangle | every two of its three faces pass | 6: three pairs |
| square duct with a bend and equal legs | its two ends are alike, at 90°, the same four walls end on both | 3: the ends do not meet |
| mitred square elbow, its two outer walls | alike, at 90°, they meet at the outer corner | 5: each ends on its own pipe end |
| cooling jacket, its two round pipe ends | alike, at 90° | 3 and 5, and they are openings |
| box | adjacent faces at 90° | 4 or 5 (a face ends on the face across from the other) |

The cooling jacket was the first false find: without tests 3 and 5 its
two pipe ends became symmetry planes.

**The alternative.** A general symmetry search (Mitra, Guibas, Pauly,
*Partial and approximate symmetry detection for 3D geometry*, SIGGRAPH
2006: pairs of surface samples vote for the transformations that map one
onto the other, clusters of votes are the symmetries) finds rotations and
mirror planes of a whole part, also ones that are no face of it; BS-26
names it for the full part. Here it is not needed and would be the weaker
tool: a sector is not symmetric about its cut planes (the copies are
missing), so the votes of a sector alone do not show them, while the two
cut faces are exact regions of the surface that six cheap tests tell from
other planes. For a part of revolution that is a half model or a full
body the axis is no line two faces meet in; there the fit of the normal
lines to an axis (Pottmann, Randrup, *Rotational and helical surface
approximation for reverse engineering*, Computing 1998) is the candidate.

**Results** (release build, container):

| Surface | facets | time | found |
|---|---:|---:|---|
| bowl sector of 45° (scripted, sharp section) | 1,014 | <1 ms | 45°, n = 8, axis z, revolved 1.00; head stays the box side `zmax` |
| the same with eight bumps on the wall | 1,014 | <1 ms | 45°, n = 8, revolved 0.74 |
| the same with a fillet of 0.5 | 1,170 | <1 ms | 45°, n = 8, revolved 1.00 |
| quarter of a round duct (both cut faces box sides) | 4,592 | 1 ms | 90°, n = 4; the two ends stay box sides |
| bends, tees, coil, slot, square to round, Manifold, cooling jacket, box | up to 90,894 | unchanged | no sector, the proposal they had |

With the head made a wall, the bowl sector is blocked exactly as with the
map written by hand (8 blocks, quality 0.61), and FoehnCraft reads the
confirmed grid with the two cut faces as two flat boundaries.

**Limits.** A sector that does not reach its axis (a ring: its cut faces
do not meet) is not told from a bend with two alike ends and gets no
proposal: its cut faces come out as openings or box sides, and with the
role symmetry set by hand it is blocked (recipe 204). A half model has one cut plane and no pair: next section. A
wall face that a feature edge splits between the two cuts fails test 5.
A part that really is a wedge (a quarter-round tank) is proposed as a
sector: the result says what was assumed, and `patch.set_role` changes
it.

## The cut face of a half model (2026-12-15)

Half a bowl, half a tank: a body of revolution cut by one plane through
its axis. Its two cut faces lie in one plane and are one face of the
part, so no second plane says where the axis is. When no pair of faces
is a sector's (the section above), `patch.propose` looks for this one
face. Step 5 of the method:

1. the face is plane and the whole part lies behind it (openings are
   candidates here: the cut face of half a tank is a flat face bounded
   by one wall, as a capped opening is);
2. the other faces turn about a line in its plane: the line that their
   normals meet best exists and at least half of the faces that can tell
   are a surface of revolution about it;
3. the face lies on both sides of that line;
4. no other face of the part passes 1 to 3.

Tests 2 and 3 are one function, `mesh_algorithms::block::sector::half_model`,
which the blocking calls too, so a proposed cut face is always one the
blocking takes. How the line is found, how a flat facet is told to be
part of a surface of revolution and how the fit compares with the
principal axes of the cut face is in the design note of the blocking,
[step 1b part 8](automatic-rough-blocking.md#step-1b-part-8-a-half-model-and-its-axis).
The face is written as the patch `symmetry` with the role symmetry;
`proposal.sector` has the axis, `angle_deg` 180, `count` 2, the one
patch name and `revolved`, the share of the other faces that is a
surface of revolution about the axis as the blocking reports it.

**Why each test,** each with a case of
`faces_that_only_look_like_the_cut_face_of_a_half_model_are_left_alone`
or of the positive test:

| Part | Looks like a half model because | Fails |
|---|---|---|
| half a bowl with bumps of 0.25 on its wall | one face with the part behind it, the bumps repeat about the axis | 2: 23 % of the walls are a surface of revolution about the line |
| the flat head of every half bowl | plane, the part behind it, the cylinder's wall turns about a line in it | 2: without the share it is a second cut face, and none is proposed |
| half a ring with a square section | two faces in one plane, the walls turn about the axis | 3: each face lies on one side of the axis (not told from a pipe bent by half a turn) |
| a dome of depth 1.94 under a flat head of radius 2 | the cut face passes | 4: the head passes too, for an axis of its own |

**Results** (release build, container):

| Surface | found |
|---|---|
| half a chamber with a bowl (scripted, 3,822 facets) | 180°, axis z through (0, 0, -0.69), revolved 1.00; the head stays the box side `zmax` |
| the same with eight bumps of 0.06 on the wall | 180°, revolved 0.89 |
| half a tank with domed ends | 180°, revolved 1.00, every patch has a role |
| half a disc, with and without a vertex on its axis (through the command line) | 180°, axis z through (0, 0, 0.5) |
| a dome of depth 2 under a flat head of radius 2 (a quarter of a ball) | a sector of 90°, as before |

**Limits.** Half a ring gets no proposal (with the role symmetry set by
hand on its two end faces it is blocked: recipe 204). A half whose walls
are round
for less than half (deep bumps, large pockets or bosses) is not found;
its cut face stays the box side or the wall it was. A wall of flat
facets wider than 30° round the axis is not read as round. A part that
really is a half disc is proposed as a half model: the result says what
was assumed.

## Choices

- The two cut faces of a sector get the role symmetry, one patch per
  plane (2026-12-14). One patch per plane because FoehnCraft warns about
  a symmetry boundary that is not flat (its BC013). The role because the
  hand-over of the step asked for the cut faces "as symmetry planes" and
  six signs must hold before a pair is taken; the result says what was
  assumed. A decision card on role or no role was open when this was
  written.

- Box sides get no role. Decided by the maintainer on a card on 2026-11-25
  ("no role, ask the engineer"): a wrong silent wall on a symmetry plane or
  a far field is worse than one more question.
- Openings get no role; the inlet/outlet guess stays in
  `patch.detect_ports`.
- Skeleton format: FoehnCraft case format 0.7, `[mesh] file` defaults to
  `foehncraft.vtu`; inlets `velocity-inlet` with a TODO for
  `normal_velocity`, outlets `static-pressure-outlet` with a TODO for
  `pressure`; `[fluid]` only as a TODO comment. A patch without a role gets
  an empty `[boundary.<name>]` table, so FoehnCraft refuses the case until
  it has a type.

## Open

- Smooth regions mixing primitives (VSA or primitive-fitting merges).
- Cones and tori.
- Reading the skeleton with `foehn case check` in the acceptance job.
