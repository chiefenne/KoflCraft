# B3: a hand-made block template for a 4-valve engine head

Status: first part (2026-12-06), intake notches, the port fixture and
the port blocks (2026-12-07/08). The template covers the chamber, the spark
plug pocket, the four valve stacks, the notches the intake recesses cut
into the liner, and the ports to the inlet and outlet with an O-grid
round each stem and boss. The mapping onto other heads is parked (maintainer, 2026-12-08). Plan:
[block-structured-gridpro-gap.md](block-structured-gridpro-gap.md),
sections 9 and 10.

## 1. Fixture

`test-fixtures/engine-head/` (README there) holds a 4-valve pent-roof head
made from round numbers, built with the OpenCASCADE kernel of Gmsh, which
runs only to prepare the fixture. Its parts: bore 86, roof at 20°, intake
valves of radius 14 lifted 4 mm (at x = -19, y = ±21), exhaust valves of
radius 13 lifted 3 mm,
seat stacks revolved about each valve axis (recess, step, 45° seat cone,
60° throat chamfer, throat), siamese ports with a divider, stem bosses and
a plug pocket. It comes as STEP with named faces (120 since the port
blocks of section 7), as STL with a patch
map, and with landmarks (axes, radii, heights) that a template maps by.

The recess solid reaches 2 mm below the roof plane. The intake recesses
pass the bore, as in the reference picture, so each cuts a notch into the
top of the liner (section 5). The exhaust recesses stay 3 mm inside.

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

## 4. Results before the notches (3 mm cells, 617 blocks, 97,552 cells, 4 CPU cores)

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

## 5. Notches in the liner

Decision (maintainer card, 2026-12-07): block the notch exactly, as its
own step before the ports.

**Geometry.** The intake valves sit 1.5 mm further out than in part 1
(x = -19, y = ±21). Each intake recess (radius 16) passes the bore, and
the recess solid, which starts 2 mm below the roof plane, cuts a notch
into the top of the liner. The notch is 0.91 mm deep at the roof and
0.47 mm at its floor. The floor is a crescent in the plane 2 mm below the
roof, between the liner and the recess circle. Its two tips are sharp:
the circles cross at 16° on the floor and at 22° on the roof. The seam
where the liner meets the recess wall runs from the floor tip up to the
roof tip, turning 5.7° about the valve axis over its 2 mm.

**Where the grid has to change.** Beside the notch, the roof strip
between the recess rim and the liner ends in a tip. Over the notch the
recess ring reaches the liner, and the pocket above the floor lies
outside the bore. The floor's inner edge runs through the middle of the
recess ring (at 15.5 mm of its 14.5 to 16 mm), so that ring cannot stay
one round block there.

**Layout** (plan view about the valve axis, `make_template.py`):

- Six new spokes replace the liner split point of the valve's region:
  the end of the roof strip before tip a (30° from it), tip a, a spoke
  inside tip a, a spoke inside tip b, tip b, and the end of the strip
  after it. A tip's spoke runs halfway between its floor tip and its roof
  tip. A split point on the gap edge along y = 0 keeps both intake valves
  at an even number of spokes (12), as the Y-split core needs.
- Between the tips the recess ring goes straight to the liner, with no
  transition or outer ring. The pocket stands on the floor up to the
  recess step: two rows of blocks between the spokes inside the tips, and
  one quad at each tip. A tip quad has three corners at the tip, on the
  liner and on the recess wall. Its fourth corner is the pocket's middle
  node on the inner spoke, moved 0.3 of the pocket's width away from the
  tip, so three blocks meet there and no corner is flat.
- In the sector from a strip end to its tip, the transition and outer
  rings become one quad: the recess rim, the tip, the liner corner and
  the transition node, moved 1 mm along the ring away from the tip.
- At a tip the recess ring's node and the liner's node are the same at
  every level. Below the floor the tip is a vertical line on the liner.
  From the floor up to the roof the block edge follows the seam.
- Holds: the core, the bands, the seat channel, the recess and the ring
  below it stay held in their meridian planes, also over the notch,
  because every notch spoke is a meridian line. Nodes over the notch
  find no partner at their radius and height, so they form no tied ring
  and are free in that plane. The new pocket and strip blocks are not
  held. The exhaust valves are unchanged.

**What the geometry fixes.** Three walls meet at a floor tip: the floor,
the liner and the recess wall. Three others meet at a roof tip: the roof,
the liner and the recess wall. The cell at such a corner has its three
edges on the lines where those walls meet, so the geometry sets its
scaled Jacobian: 0.11 at the floor tip and 0.10 at the roof tip. Any
exact hexahedral grid has such a corner. The smoother cannot move it.

**Results.** With 6 mm cells (an earlier version of this layout, 33,052
cells) the descent took 3,600 steps; part 1's template needs about 500.
With 3 mm cells (857 blocks, 144,904 cells, 4 CPU cores) the descent does
not reach its tolerance in 4,000 steps: its gain per outer step levels off
just above it. The check and the numbers below therefore cap it at 4,000
steps (`mesher.block.max_iterations`); the grid is valid at that point.

| | TFI | variational (4,000 steps) | part 1 (no notch) |
|---|---|---|---|
| min scaled Jacobian | 0.105 | 0.112 | 0.47 |
| inverted faces | 0 | 0 | 0 |
| worst / mean wall angle (wall lines) | 84.7° / 10.8° | 71.3° / 5.6° | 49.4° |
| tied rings (untied) | | 2,334 (0) | |
| ring spread, intake / exhaust | 2.4 µm / 0.3 µm | 2.4 µm / 0.29 µm | 0.3 µm |
| off meridian plane | | 2.6e-17 m | 1e-17 m |
| wall nodes off the faces | 0.05 mm | 0.03 µm recess, 0.08 µm liner | 4e-10 m |
| run time | seconds | 37.8 min | 6.6 min |

The lowest blocks are all pocket and strip blocks at the tips: 0.112 and
0.132 in the pocket, 0.115 to 0.4 in the strips. Every other block
reaches 0.37 (the intake core); the exhaust core is at 0.405 and the rest
at 0.415 or more. The intake ring spread of 2.4 µm is the TFI's own: the
notch spokes move the liner corners of those sectors, and the smoother
keeps the spread where TFI put it.

**Cost.** Every sector of a valve gets the same number of cells around,
because the Y-split core joins the counts of all sectors. So 12 sectors
give each intake valve twice the cells of 6, and the narrow tip sectors
get thin cells. Thin cells and the fixed tip corners are why the descent
needs about seven times more steps.

## 6. Port fixture for the port blocks

Two shapes of the first port fixture could not take a hex grid (maintainer
cards, 2026-12-07):

- The round branch ends met the trunk's straight sides at zero angle: four
  cusps at the divider nose. Each branch now turns from round to D-shaped
  over the last 0.4 of its bend (flat side toward the other branch, square
  corners) and runs straight for 5 mm. The two D's and a flat 2 mm nose
  fill the trunk start exactly; the trunk is extruded from their own faces
  and edges, so the CAD union shares them.
- The stem boss stood 4 mm into the port at its axis, so the port wall cut
  its end face and its side ran out to zero height at two points. The boss
  now ends 2 mm below the lowest point where its cylinder (radius 7) meets
  the port wall: 28.9 mm above the roof plane on the intake axes, 27.2 on
  the exhaust. Its end is a full ring; one acute edge (about 30°) stays on
  the side where the port wall comes down to the boss.

The first port blocks also showed that the branch bent too tightly: its
centre line turned on a radius of 10.3 mm, less than the port radius
(11.5), so the loft's sections crossed inside the port and the inner wall
of the bend folded slightly. The trunk now starts at x = ±58, z = 48 (was
±52, 42), and the Bezier's arms are 0.45 and 0.35 of its chord, the pair
with the largest smallest bend radius: 19.3 mm on the intake (1.67 port
radii), 21.0 on the exhaust (2.0).

Each branch is one loft from inside the seat stack to the trunk. With two
circles along the throat the loft bulged 0.27 mm off the throat cylinder;
a circle every millimetre keeps it within 1 µm. The fixture had 102 named
faces then (120 with the straight D ends of section 7); the template was
unchanged (857 blocks, 144,904 cells) and still cut each throat 12 mm
above the roof plane.

The boss pierces the port roof where the branch already turns D-shaped
(the bend's sections cross the boss cylinder well past the start of the
D shape), so the stem's blocks reach into the D-shaped part.

## 7. Port blocks

Maintainer cards (2026-12-07): D-shaped branch ends with a flat 2 mm
nose, the boss end 2 mm below the wall, all hex with a collar round the
stem. `port_blocks.py` adds the ports to the template:

- **Branches.** Each branch is a swept O-grid from the throat cut (12 mm
  above the roof plane) to the trunk start: a tensor core (4 x 2 blocks
  on the intake, 2 x 1 on the exhaust) and a ring of 12 (6) blocks whose
  spokes end on the loft's section corners. Stations: the cut, the loft's
  sections at t = 0, 1/6, 3/4 and 1 along the Bezier, and the trunk
  start. At the cut the spokes are the valve's sectors; from 1/6 to 3/4
  they turn onto the section corners. Wall vertices lie on loft sections,
  and wall edges run through the sections in between.
- **Trunk.** Both D ends and a strip of blocks over the 2 mm nose, swept
  straight to the inlet or outlet.
- **Cut.** The channel and the band above the valve are split into three
  radial layers (stem to boss radius, halfway to the throat, the throat),
  on the meridian lattice and held, so the stem collar, the port's core
  and its ring meet the valve stack node for node.
- **Stem collar and O-grid.** The stem crosses the branch from the cut to
  the boss end, then the boss (radius 7) until it leaves the port wall at
  its rim. The core from the cut to 3/4 and the ring blocks over the boss
  hole between 1/6 and 3/4 (4 on the intake, 3 on the exhaust) give way
  to an O-grid insert. Every face of their union, except the cut and the
  port wall over the hole, gets a ring block between it and its copy on
  the stem collar or the boss. The collar is a column of blocks between
  the stem (3.5) and the boss radius from the cut over t = 0 to the boss
  end, held on the meridian planes like the channel below it. The copies
  lie on the collar's outer face, the boss end ring, the boss cylinder and
  the rim, which the fixture samples per degree from its CAD edges
  (landmark `boss_rim`).
- **Free corners.** The copies on the boss start from a Tutte embedding
  of the unrolled boss (fixed: the end ring and the rim). A pattern search
  then moves the free corners (the core's at 1/6 and 3/4 in space, the
  copies on the cylinder, the rim nodes along the rim) to the lowest
  condition numbers of the blocks round them, behind a barrier at corners
  that are not right-handed. A block with a curved edge is measured on
  its 20-node (serendipity) hexahedron at 27 points, on its face on the
  boss in the valve's cylinder coordinates, and held above a scaled
  Jacobian of 0.2.

What it took:

- Measured at their corners with straight edges, 4 blocks round the stems
  folded 102 cells in the transfinite grid: their edges on the boss turn
  through up to 95°. On the 20-node hexahedron in x, y, z, one cell in
  each exhaust collar still folded: over such turns its faces on the boss bulge off the cylinder and
  hid a corner where a block grazes the boss under its end ring, and the
  first cell there turned over at the chord of the arc. In cylinder
  coordinates the boss is a plane and its arcs and helices are straight;
  with that face measured there and the floor at 0.2, no cell folds.
- The smallest-scaled-Jacobian objective alone (lowest exp(-10 J))
  flattened ring blocks to 0.02 mm; the condition number keeps a block
  from flattening.
- The D end was the loft's last section, and the B-spline through the
  sections overshot the bend's turn by 0.4 mm over the straight end, so
  two cells at the nose corner folded. The loft is now cut where the bend
  ends and its end face extruded (120 faces). A loft without that last
  section changed the throat enough that OpenCASCADE's union with the
  seat stack failed.
- The smoother slid 40,788 wall nodes on the ports' trimmed B-spline
  faces, and every evaluation took each node's closest point on every
  face whose box held it: on the long lofts most of them, each with a
  search of its boundary curves. A step took about 9 s (0.6 s on the
  head without ports). The closest point now skips a face whose
  untrimmed foot (less how far its boundary curves stray from its
  surface) is no nearer than a point already found, and a boundary curve
  whose control-point box is no nearer; B-spline bases are evaluated
  without heap memory and the closed-surface test once per surface. The
  same closest points to the last digit, 2.2 s a step.
- Then a warm start (maintainer card, 2026-12-08), still to the last
  digit. At each rebase every sliding node keeps a hint: the face its
  closest point lies on, further faces while the next lies within a cell
  (a node on an edge between faces), and how near any other face comes
  (less the boundary curves' stray). A projection near that point
  searches only the hinted faces and takes their point when it is nearer
  than that clearance less the way the node moved since (triangle
  inequality: no other face can be nearer, and the search over all faces
  finds the same point of the same face); about 3 % of projections fall
  back to the whole search. The point-in-loops test reads only the loop
  segments of the query's slab across its ray (slab method), each
  segment in every slab its range touches with a margin far above the
  rounding; and the Newton start is evaluated once. 1,000 steps: 7.9 min
  instead of 28 on 4 cores, the same mesh file to the bit. Newton from
  the last foot instead of the nearest sample would save more, but moves
  the last digits and so the descent.
- A few nodes on the exhaust boss rim stayed 23 µm off the faces. Where
  the boss leaves the port wall in a narrow wedge (29°), the outward
  normals of the two surfaces are opposed (cos 151° = −0.87); compared
  without their sign they looked tangential, so the node stayed on one
  surface and a plane across a seam that is not there. Exact faces now
  count as tangential only where their outward normals agree; every wall
  node is within 0.3 µm of the faces (the throat's own 1 µm loft).

**Results** (3 mm, 1,920 blocks, 365,996 cells, 4 CPU cores):

| | TFI | variational, 1,000 steps | variational, 4,000 steps | before the ports |
|---|---|---|---|---|
| min scaled Jacobian | 0.036 | 0.046 | 0.099 | 0.112 |
| notch tips | 0.105 | 0.104 | 0.112 | 0.112 |
| inverted faces / tangled cells | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| worst / mean wall angle | 84.7° / 13.5° | 75.8° / 10.6° | 71.4° / 5.6° | 71.3° / 5.6° |
| tied rings (untied) | | 2,626 (0) | 2,626 (0) | 2,334 (0) |
| ring spread, intake / exhaust | 4.7 µm / 0.43 µm | the same | the same | 2.4 µm / 0.29 µm |
| off meridian plane | 3e-18 m | 1e-17 m | 3e-17 m | 2.6e-17 m |
| wall nodes off the faces | 0.13 mm | 0.3 µm | 0.3 µm | 0.08 µm |
| run time | under 1 min | 28 min (7.9 since the warm start) | 89 min | 37.8 min |

The lowest cells sit in the O-grid blocks round the intake stems
(0.099), then at the notch tips (0.112, fixed by three walls). The 60 lowest blocks are the notch
pockets and strips and the O-grid blocks round the stems and bosses;
every other block reaches 0.34. The 0.3 µm off the faces is the throat:
its loft stays within 1 µm of the throat cylinder, and nodes where the
two meet tangentially stay on the cylinder. The intake ring spread
(4.7 µm) is TFI's own, as before, and twice what it was before the
ports; the smoother keeps it.

At 1,000 steps the descent is half-way: a strip block at an intake notch
tip passes 0.18 on its way from 0.83 back to 0.43, and in one run with
an earlier wall projection one cell there tangled (kofl refused to write
it). With the current projection 1,000 steps give a valid mesh (above),
and the Mac check runs 1,000 steps, about 30 minutes (maintainer card,
2026-12-08): it asks for min scaled Jacobian above 0.04 and 0.28 past
the 60 lowest blocks (0.046 and 0.30 measured). The 4,000-step column
stays for reference; set `mesher.block.max_iterations` to 4000 for it.

## 8. Next

- Mapping the template onto another head by patch names and landmarks:
  parked by the maintainer on 2026-12-08 for the time being (no second
  head at hand). Next is B4, automatic rough blocking.
- The run time of the variational grid: 7.9 min for 1,000 steps on
  366k cells since the warm start (28 before; 4,000 steps took 89). A
  Newton start at the last foot, a coarse-to-fine start or a GPU (B6)
  would go further; a cell budget near 1 mm waits for it.
