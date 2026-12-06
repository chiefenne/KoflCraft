# B3: a hand-made block template for a 4-valve engine head

Status: first part (2026-12-06). The template covers the chamber, the
spark plug pocket and the four valve stacks up to a cut in each throat.
The ports, the mapping onto other heads and recesses that cut into the
liner come in later steps. Plan: [block-structured-gridpro-gap.md](block-structured-gridpro-gap.md),
sections 9 and 10.

## 1. Fixture

`test-fixtures/engine-head/` (README there) holds a 4-valve pent-roof head
made from round numbers, built with the OpenCASCADE kernel of Gmsh, which
runs only to prepare the fixture. Its parts: bore 86, roof at 20°, intake
valves of radius 14 lifted 4 mm, exhaust valves of radius 13 lifted 3 mm,
seat stacks revolved about each valve axis (recess, step, 45° seat cone,
60° throat chamfer, throat), siamese ports with a divider, stem bosses and
a plug pocket. It comes as STEP with named faces (76), as STL with a patch
map, and with landmarks (axes, radii, heights) that a template maps by.

The recesses stay at least 0.9 mm inside the bore. Where a recess cuts
the liner edge (as in the reference picture), the roof strip between
recess and liner vanishes, and the template needs a different block there
(pocket card, recommended to drop for now).

## 2. Layout

Plan view: the plug sits in the middle as an O-grid (core, a ring to the
pocket circle, a ring to a diamond). The diamond's corners lie on the
ridge and on y = 0. From those corners, gap edges run to the liner along
the ridge and along y = 0, and each valve owns the region between two of
them.

Each valve is an O-grid about its own axis:

- **The sectors follow the region.** A symmetric four-sector O-grid
  (corners 90° apart) put its spokes at up to 60° to the gap edges in the
  thin rings next to the plug and the ridge, and the blocks there came
  out left-handed. The valve's six sectors therefore end at its region's
  six corners, each spoke straight in its meridian plane. The sectors have
  their own angles, from 33° to 81°.
- **Same meridian lattice in every sector.** The core (a Y-split into
  three quads), the bands at the head radius r and at r + 0.5, the recess
  ring and the seat-to-throat channel above the roof (curtain, seat cone,
  chamfer and throat: four meridian quads) are the same at every azimuth.
  They form the symmetric part.
- **The asymmetry stays outside.** A transition ring 0.8 mm wide and an
  outer ring to the region's corners take it.

Levels below the roof are the piston, 2.5 mm below the valve face, the
valve face, the top of the margin and the roof plane.

Two places folded under TFI and were changed in the layout:

1. **The diamond's sides.** At the plug, the intake valve's outer ring
   comes within 0.5 mm of the plug diamond's straight side, and its arc
   crossed it by 0.3 mm. The diamond's sides now bend toward the plug,
   their middle halfway between the pocket circle and the valve ring's arc.
2. **The ridge line below the roof.** The valves hang along their axes,
   which are tilted 20°. At the roof the intake recess is 0.7 mm from the
   ridge, so below it the intake rings reach past the ridge plane x = 0
   (by 0.15 mm at the piston). The ridge-line points off the liner (N, S
   and the split points) now move, level by level, to the middle between
   the outer rings of both sides (toward the exhaust side, which has
   3 mm to spare).

## 3. Rotational symmetry

Requirement (maintainer, 2026-12-05): valve and seat grids are
rotationally symmetric about the valve axis. The symmetric nodes are held
on their meridian planes as a constraint, not a weight, and the report
gives the azimuthal deviation per valve.

- **Holds.** A topology lists `revolutions` (axis and blocks). Every node
  of those blocks gets the plane through the axis and its TFI position as
  one more entity in the attachment of B2. Inside the blocks the node
  moves in that plane. On a wall it moves along the meridian curve: the
  plane cuts the wall's tangent plane, as the existing (plane, curved)
  projection already does for an airfoil in its symmetry planes. A node on
  a circle of the walls, or on two walls, stays. A node on the axis stays
  on the axis.
- **Ties.** A hold alone keeps the azimuth but lets each meridian choose
  its own radius and height. On the head that spread the rings by up to
  2.5 mm, against 0.3 µm after TFI, because the asymmetric outer rings
  pull different meridians differently. The nodes of one ring (one
  meridian position at all azimuths, found from the TFI grid) therefore
  share their free coordinates: one radial and one axial step for nodes
  inside the blocks, one step along the meridian curve for wall nodes.
  Each node's basis is turned into its own meridian frame. The gradient
  by a shared coordinate is the sum over the ring (tested against central
  differences). The result is a reduced parameterisation, so the energy
  of Garanzha et al. 2021 (B1) is minimised over symmetric grids only.
  There is no penalty to tune.
- **Report.** Per revolution the mesh report gives the rings, the nodes in
  them, the largest spread of a ring's radius and axial position, and the
  largest distance of a node from its meridian plane.

## 4. Results (3 mm cells, 617 blocks, 97,552 cells, 4 CPU cores)

| | TFI | variational, holds only | holds and tied rings |
|---|---:|---:|---:|
| min scaled Jacobian | 0.20 | 0.49 | 0.47 |
| worst wall angle | 57.3° | 49.2° | 49.4° |
| mean wall angle | 11.3° | 5.4° | 5.4° |
| ring spread (radius / axial) | 0.3 µm | 2.5 mm / 0.45 mm | 0.3 µm |
| node off its meridian | 3e-18 m | 1e-17 m | 1e-17 m |
| node off its faces | 0.05 mm | 4e-10 m | 4e-10 m |
| tied rings (nodes) | | | 2,072 (23,414) |
| time | 8 s | 10 min | 6.6 min |

The 0.05 mm of TFI is the chord of the spline edges on the liner and roof.

The ring spread of 0.3 µm (1e-4 of a cell) is what TFI gives the template:
its rings are built from splines through rotated points. The tied rings
keep exactly that spread. Holds alone keep every node in its plane but let
each node of a ring find its own radius; on the head that opened the rings
by up to 2.5 mm, nearly a cell. Tied rings cost little quality (min scaled
Jacobian 0.49 to 0.47). Without a preconditioner they cost time: a ring's
coordinates carry the energy of all its nodes (11 on average), the descent
needed 5,600 steps and 35 minutes. Scaling a ring's steps by one over its
node count (a diagonal preconditioner of the L-BFGS start matrix) brought it
to 1,000 steps and 6.6 minutes, faster than the holds alone.

While building this, three seam faults were found in the exact-surface
attachment of B2: the closest point of a full circle, the closest point
of a closed B-spline surface, and the pole test of a trimmed face's loops.
They gave false deviations of up to 2.8 mm and pulled nodes onto seams.
They are fixed in their own PR (#156; see docs/pitfalls.md).

## 5. Next

- Ports: the Y-junction, the divider nose and the stem bosses (the plan's
  PR 2).
- Mapping the template onto another head by patch names and landmarks
  (PR 3).
- Recesses that cut into the liner edge.
- A cell budget near 1 mm, and the run time of the variational grid on
  exact faces: 6.6 min on 4 cores here, so a GPU or coarse-to-fine start
  pays off (B6).
