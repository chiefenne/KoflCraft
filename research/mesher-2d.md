# The 2D mesher: methods, papers and what they guarantee

PL-01 to PL-42 of [the requirements](../docs/requirements.md) (section 4h),
2026-12-28. This note records where each method of the 2D mesher comes from,
what its paper proves and what it does not, and the rule of the clean room for
each source (LIC-12 to LIC-15): KoflCraft is built from the papers, never from
their software, and no copyleft source is read.

## The question

The maintainer asked for the latest publications "which guarantee our goals",
the computer graphics groups first (OBJ-19). The goals are: any planar domain
with holes is meshed; quads sit on blocks; no cell is folded; the wall has
layers; a body can move and the mesh follows.

## What the papers guarantee

| Source | What it gives | What is proved | What is not |
|---|---|---|---|
| Cheny, Corman, Ledoux, Ray, Sokolov, "Planar quad meshing with guarantees", preprint, SSRN 6773959 (May 2026), read in full | Blocks from the medial axis: boundary sampling, Voronoi medial axis, four quad templates chosen by the medial angle (switch at 135°), a T-mesh, integer lengths, smoothing | Proposition 1: for one material with holes a conforming quad connectivity always exists; the integer lengths keep every hole and every boundary feature apart | That no cell is folded or concave is a conjecture under refinement. Lines fixed inside the domain lose the proof. No wall layers. More blocks than a field method (99 against 55 in its own comparison) |
| Campen, Bommes, Kobbelt, "Quantized global parametrization", SIGGRAPH Asia 2015 | Integer lengths on a T-mesh whose opposite sides sum equal | A valid quantisation exists when the T-mesh has no fatal cycle | The geometry of the cells |
| Lyon, Campen, Kobbelt, "Quad layouts via constrained T-mesh quantization", Eurographics 2021 (abstract only) | Layouts from a T-mesh with a bound on the angle deviation | Always a valid layout | Read in abstract only; details not used |
| Garanzha, Kaporin, Kudryavtseva, Protais, Ray, Sokolov, "Foldover-free maps in 50 lines of code", SIGGRAPH 2021 (arXiv 2102.03069) | Untangling and smoothing by a penalised energy | The minimiser has no folded element when one exists | That one exists for a given connectivity. Already in `block-smoother` (BS-10) |
| Couplet, Chemin, Remacle, "Size-controlled quadrilateral meshing using integrable odeco fields", CAD 190 (2026) 103974 | Sizes prescribed on curves through the field | None for existence: an integrable field does not exist in general | Speed: 9 s to 23 min for the field, 12 min on a three-part wing. Idea source for size control only |
| Corman, Crane, "Rectangular surface parameterization", SIGGRAPH 2025 | Anisotropic orthogonal quads | Locally injective in the smooth setting | No discrete guarantee; a nonconvex solve |
| Couplet, Bommes, odeco fields on surfaces, arXiv 2604.03889 | Size control on surfaces | | The paper calls it not fully robust |
| Narayanan, Persson, arXiv 2609.32146 | Blocks by a learned agent | A lower bound on the irregular nodes of any quad mesh of a domain, from the discrete Gauss-Bonnet sum | The agent itself is not guaranteed to finish. The bound is used for PL-20 |
| Bishop, "Quadrilateral meshes for PSLGs", DCG 2016 | Quads for any planar straight line graph | New angles between 60° and 120° | O(n²) cells: a proof of existence, not a mesher |
| Roche, Ledoux et al., block layers at walls, IMR 2023 | Rings of layer blocks by an advancing front | | Checks of its own |
| Kowalski, Ledoux, Frey 2012; Fogg, Armstrong, Robinson 2015; Viertel, Osting 2019 | Boundary-aligned cross field, already built for one wall loop (BS-25, [automatic-rough-blocking.md](automatic-rough-blocking.md)) | | Holes are not built yet |

## What follows for KoflCraft

1. **No paper guarantees an unfolded block mesh.** The strongest result proves
   the connectivity. KoflCraft therefore grids every blocking once, checks every
   cell, refines the sampling and tries again, and falls back to free quads in
   the regions that still fail (PL-17, PL-21). The report says where.
2. **No paper gives wall layers with the blocks.** Each wall and each inner
   body gets its own ring of layer blocks first, and the centre-line method
   blocks what is left (PL-18).
3. **Two methods compete (ALG-16).** Centre-line blocks are the base because
   they always exist; the cross field gives fewer blocks where it works. Both
   are gridded and the better one is proposed (PL-19, PL-20).
4. **Triangles with quad layers come first** (step 1), because they are robust
   on any outline and are the backup of everything after: constrained Delaunay
   triangulation with exact orientation signs (`mesh_algorithms::planar`,
   `mesh-query` predicates), Delaunay refinement to a size field (Chew 1993,
   Ruppert 1995, Shewchuk 2002 for the bounds on the angles), layers grown
   along the wall normals. As built: the section "Step 1 as built" below.
5. **Moving bodies**: the foldover-free energy that smooths the block grids
   also moves a mesh with its cells kept (PL-28); when the quality falls below
   the limit the design is remeshed (PL-29).

## Benchmark rule

Each choice between a candidate and the classical method is measured on the
test outlines of the requirements and recorded here with its outcome: kept,
partly kept or rejected (ALG-16).

## Step 1 as built: quad layers and triangles

`mesh_algorithms::mesh2d`. No mesher's source was read (LIC-12 to LIC-15).
The methods are the classical ones and are named by the papers they are
known from; those papers were not opened again for this step, so every
formula below was derived here and is checked by the tests.

1. **Outline.** Loops of lines, arcs and curves through points. A loop that
   does not close or crosses another piece is refused with the place.
2. **Size field.** At every wall point the smallest of: the largest size, the
   cells asked on a full circle (curvature), the cells asked across the gap to
   the wall opposite, and the length of its own edge. The size grows away from
   a source by the growth factor less one per unit of length (the gradation
   rule of Borouchaki, Hecht, Frey 1998), and zones add sources of their own.
3. **Curved walls under thin layers.** A wall edge is straight where the wall
   is bent. When it cuts the bend by more than a quarter of the first layer's
   height, the line between the centres of two neighbouring wall cells no
   longer passes through the face between them. An edge of length L on a
   radius R cuts L²/(8R), so L ≤ √(2 h R) with the first height h. Found on the
   flue gas channel: with a y+ of 1 and 34 cells on a circle a k-ω SST run in
   FoehnCraft blew up at the nose of the first vane within 40 to 180
   iterations, with either pressure algorithm; with this rule it runs.
4. **Layers** as columns of nodes on the wall normals (the advancing layers
   of Pirzadeh 1996; Garimella and Shephard 2000 for the rules at corners and
   in gaps). A corner that points into the flow and turns by more than the
   fan angle gets a fan of columns from the corner node; any other corner one
   column on its bisector. A stack that meets an edge without layers ends on
   it, its last column along that edge. Where that edge runs on along the
   wall by more than 135° (a symmetry line in front of a plate), a column
   along it would lie flat on the wall: there the last column stands square
   on the wall and its side belongs to the loop round the triangles. Two
   sizes go with it, or the triangles in the corners are flat (9° on the
   channel with a symmetry edge, 32° with them): the edge without layers
   starts at the foot with pieces of the first layer's height, and the wall
   ends with cells as long as the last layer is high, so that the top of
   the stack starts no longer than its side ends.
5. **Squeeze.** A column is shortened, all its layers by one factor, until no
   cell is folded and no stack meets another stack or a wall, with a margin of
   a quarter of its height (PL-11). The factor may change along the wall only
   slowly where the wall cells are flat: a cell of length L whose ends are h
   and h + dh high has its centre L dh / (12 h) from the middle, which a
   solver sees from the wall face as an angle of atan(L dh / (6 h²)) off the
   normal. The change is limited so that this stays at 15°. Without the limit
   FoehnCraft measured 66° at the wall on the y+ 1 mesh of the channel.
6. **Even tops.** Where a convex bend meets a straight wall, the tops of the
   bend are spread out and those of the wall are not. Each top moves along
   the wall towards the middle of its neighbours. The column is bent for
   that, not leant: it leaves the wall at right angles and stands aside by
   the square of the height, at most 0.27 of its height at the top. The flat
   cells at the wall stay within a degree of the normal; a leaning column
   gave them its whole angle, and on a curved wall two leaning columns gave a
   long cell two ends of different height as well.
7. **Triangles.** A constrained Delaunay triangulation of what the layers
   leave (`planar::Cdt`, exact orientation signs), refined to the size field
   by the frontal placement of Rebay 1993: a triangle that is too large and
   lies next to the boundary or to an accepted triangle gets a new point on
   the line from the middle of that edge to its circumcentre, at the distance
   that gives the triangle on the edge the circumradius asked (at most one
   and a half times the half edge, so that sizes grow from short edges
   without flat triangles). The size field of the
   inside starts from the edges the triangles start from (the tops of the
   layers are as long as the wall edges below them, while the wall's field
   has grown over the height of the stack); with the wall's field the
   smallest angle on the fine channel mesh was 26.6°, with this one 34.2°.
   Then three passes of smoothing: a node goes to the middle of its
   neighbours when that makes its worst triangle better, and the
   triangulation is made Delaunay again.
8. **Lines and arcs in an STL outline.** Circles are fitted to runs of facet
   corners (Kåsa 1976). An arc needs four corners or more on a circle within
   the tolerance, turning one way, by 40° at most per corner (four corners of
   a rectangle lie on a circle too), and not all within the tolerance of
   their chord. The search runs twice, the second time from the end of the
   first arc, so that no arc is cut in two where the polygon happens to start.

**What the papers prove and what holds here.** Chew 1989 and Ruppert 1995
are cited for angles of 30° and 20.7° with circumcentre refinement of a
domain without small input angles; no bound is known to us for the frontal
placement. KoflCraft
therefore measures every mesh: a folded cell is refused, and the report gives
the shape of every triangle and the scaled Jacobian of every quad against the
limits of PL-37 and PL-39. On the six test outlines no triangle angle is
below 32° (table below); on the flue gas channel the smallest is 34° to 36°
from the STEP file at the three levels, 32° from the STL at the fine level,
and 29° beside a wake zone on the y+ 1 mesh.

### Benchmark: frontal against circumcentre placement (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_benchmark`. Both
fills start from the same layers and the same triangulation and refine to the
same size field; only the place of each new point differs. Shape is 1 for an
equilateral triangle (the measure of the gate).

| Outline | Placement | Smoothing | Triangles | Least shape | Mean shape | Least angle | Shape ≥ 0.9 | Time |
|---|---|---|---|---|---|---|---|---|
| channel | frontal | 0 | 6925 | 0.606 | 0.9714 | 27.3° | 90.7 % | 53 ms |
| channel | frontal | 3 | 6925 | 0.739 | 0.9854 | 32.4° | 99.0 % | 54 ms |
| channel | circumcentre | 0 | 6689 | 0.562 | 0.9643 | 27.0° | 86.9 % | 46 ms |
| channel | circumcentre | 3 | 6689 | 0.743 | 0.9809 | 31.8° | 98.3 % | 50 ms |
| cylinder in a duct | frontal | 0 | 1368 | 0.684 | 0.9781 | 29.0° | 91.7 % | 11 ms |
| cylinder in a duct | frontal | 3 | 1368 | 0.887 | 0.9895 | 40.6° | 99.8 % | 11 ms |
| cylinder in a duct | circumcentre | 0 | 1344 | 0.620 | 0.9710 | 29.3° | 89.8 % | 10 ms |
| cylinder in a duct | circumcentre | 3 | 1344 | 0.873 | 0.9864 | 39.6° | 99.8 % | 11 ms |
| backward step | frontal | 0 | 2153 | 0.640 | 0.9767 | 29.3° | 92.3 % | 13 ms |
| backward step | frontal | 3 | 2153 | 0.842 | 0.9881 | 35.3° | 99.1 % | 14 ms |
| backward step | circumcentre | 0 | 2119 | 0.640 | 0.9756 | 27.0° | 90.8 % | 12 ms |
| backward step | circumcentre | 3 | 2119 | 0.787 | 0.9875 | 32.5° | 98.5 % | 14 ms |
| airfoil | frontal | 0 | 3978 | 0.592 | 0.9594 | 26.5° | 87.1 % | 29 ms |
| airfoil | frontal | 3 | 3978 | 0.828 | 0.9781 | 36.9° | 98.3 % | 31 ms |
| airfoil | circumcentre | 0 | 3904 | 0.585 | 0.9488 | 26.0° | 79.8 % | 27 ms |
| airfoil | circumcentre | 3 | 3904 | 0.739 | 0.9738 | 29.5° | 96.9 % | 30 ms |
| plate with holes | frontal | 0 | 4388 | 0.588 | 0.9608 | 26.9° | 85.1 % | 49 ms |
| plate with holes | frontal | 3 | 4388 | 0.748 | 0.9778 | 34.4° | 98.0 % | 52 ms |
| plate with holes | circumcentre | 0 | 4368 | 0.657 | 0.9609 | 28.9° | 85.0 % | 49 ms |
| plate with holes | circumcentre | 3 | 4368 | 0.803 | 0.9774 | 34.1° | 97.9 % | 51 ms |
| three-element wing | frontal | 0 | 6403 | 0.599 | 0.9557 | 28.3° | 86.5 % | 50 ms |
| three-element wing | frontal | 3 | 6403 | 0.793 | 0.9763 | 32.6° | 98.5 % | 56 ms |
| three-element wing | circumcentre | 0 | 6323 | 0.588 | 0.9401 | 26.2° | 75.8 % | 48 ms |
| three-element wing | circumcentre | 3 | 6323 | 0.770 | 0.9698 | 31.5° | 96.0 % | 52 ms |

**Outcome: the frontal placement is kept.** After smoothing its mean shape
and its smallest angle are better on all six outlines, and the share of
triangles with a shape of 0.9 or more is higher on five and equal on one. Its
worst triangle is better on four outlines and worse on two (the channel, 0.739
against 0.743, and the plate with holes, 0.748 against 0.803). It makes 0.5 to
3.5 % more triangles in the same time. The circumcentre placement stays in
the code as `Placement::Circumcentre` for this table and its test; it is not
a setting.

Smoothing is worth more than the choice of placement: it raises the worst
shape from about 0.6 to 0.74 or more with either.

### What step 1 leaves open

- PL-12: a sharp tip gets a fan; the split into two stacks is not built. The
  first cells of a fan are thin wedges whose neighbours' centres see each
  other at a skewness of 0.8 to 0.9 as FoehnCraft measures it (the airfoil
  and the wing above).
- PL-35: front and back are symmetry planes or walls; the periodic pair is
  not built.
- A curve through points is the polygon through them with smoothed tangents;
  no spline is fitted to an STL outline that is neither line nor arc.
- A square corner of a layered wall has 26.6° of non-orthogonality at the
  wall by its shape (the corner cell ends on the bisector).

## Step 2, part 1 as built: quads only, without blocks

Step 2 makes all-quad meshes from blocks, with free quads as the backup
where a block misses the quality limit (PL-17). The backup is built first:
it gives quads only on any outline, and it is the method the blocks will be
measured against. `kofl mesh PART OUT --cells quads` (`mesh2d.cells`) asks
for it; the code is `mesh_algorithms::mesh2d::quads`.

### Method

The scheme is the one of the indirect quad meshers: triangles first, joined
in pairs, then every cell split once (Lee and Lo, "A new scheme for the
generation of a graded quadrilateral mesh", Computers & Structures 52,
1994; Borouchaki and Frey, "Adaptive triangular-quadrilateral mesh
generation", IJNME 41, 1998; Remacle, Lambrechts, Seny, Marchandise, Johnen
and Geuzaine, "Blossom-Quad", IJNME 89, 2012). None of these papers was
opened for this part: the scheme is common knowledge of the field, and the
rules below were derived here and are checked by the tests. No software was
read (Blossom-Quad is part of Gmsh, which is GPL).

1. **The mixed mesh at twice the size.** Step 1 is run with the largest and
   smallest size doubled, half the cells on a circle and across a gap, zones
   doubled, and the growth of the size 2 g − 1 (the same slope of the size
   per length). The layers are built two at a time: for a first height h, a
   growth g and an even count N the built stack has N / 2 layers with first
   height h (1 + g) and growth g², which has the same thickness. A wall edge
   on a radius R may be 2 √(2 h R) long here, twice the rule of step 1.
2. **Pairs.** The triangles of the inside are joined in pairs to quads; a
   pair is allowed when its quad has a scaled Jacobian of 0.45 or more.
3. **Split.** Every cell is split once: a quad into four quads through the
   middles of its edges, a triangle into three through the middles of its
   edges and its centre. Splitting everything is what makes the method end
   with quads only on any outline: the number of edges round the inside
   need not be even (the condition of a direct pairing), a triangle left
   without a partner becomes three quads, and the triangle at the tip of a
   fan becomes kites. The mesh is at the size asked again.
4. **Smoothing** of the free nodes with the corner energy of Garanzha et al.
   2021 (`block_smoother::energy`), minimised by the L-BFGS of the block
   smoother on a mesh without blocks (`mesh2d::relax`). Every corner of every
   quad is compared with a square corner of the size the cell has (evened
   out with its neighbours), so shapes change and sizes stay. The barrier of
   the energy keeps every cell unfolded; the nodes of the outline and of the
   layers do not move. The result is dropped if its worst cell is worse than
   before and not good, which did not happen on any outline.

**Where the new nodes go.** A split at the middles would spoil what step 1
built with care, so the split follows three rules:

- *Between two built layers* the new node sits at 1 / (1 + g) of the built
  edge, on the column (or on the open edge a stack ends on, at that share of
  the curve parameter): the two layers it makes are h gᵏ and h gᵏ⁺¹ high.
- *On a boundary* the new node lies on the curve of the outline, at the
  middle of the parameters of its two neighbours. A cylinder keeps all its
  nodes on the circle.
- *A new column* between two built columns starts on the curve of the wall,
  off the chord between its neighbours. Its nodes further up are moved off
  their chords alike, each in the frame of its own chord: if the wall node
  sits at (a, b) chord lengths along and across the wall chord, every node
  above sits at (a, b) lengths of the chord between the two built nodes of
  its level. On a circle with columns along the radii this puts every new
  node at exactly the radius of its level, so all columns have the same
  layer heights.

**An odd count of layers** cannot be built two at a time. It gets one layer
more at the same first height, with the growth lowered so that the stack is
as thick as asked: g′ solves Σₖ₌₀ᴺ g′ᵏ = Σₖ₌₀ᴺ⁻¹ gᵏ (5 layers at 1.2 become
6 at 1.0857, 7 become 8 at 1.1334). The first height carries the y+ and the
thickness the reach of the layers, so those two are kept. The growth is not
lowered below 1 (3 layers at 1.2 become 4 of one height, a stack 10 % taller);
a single layer becomes two at the growth asked. The report says what was
built and what was asked. The alternative, a top layer that is not split
across, keeps an odd count exactly but leaves an edge that is not split on
the side of a stack that ends square against the inside, and then no quad
mesh of the inside exists (the number of its boundary edges is odd).

**A fan** at a sharp tip keeps its triangles at the tip in the mesh at twice
the size, and the split turns each into three quads, the one at the tip a
kite with the sector as its sharpest corner. Its scaled Jacobian is the sine
of the sector, so the sectors of a mesh of quads are 30° to 45° wide and
never narrower (the mixed mesh goes down to 10°): 0.5 to 0.71 at the tip.

### Joining the triangles: benchmark (ALG-16)

Three ways were measured on the six outlines
(`cargo run --release -p mesh-algorithms --example mesh2d_quads_benchmark`):

- **best first**, the classical way (Borouchaki and Frey): all allowed pairs
  sorted by the quality of their quad, the best taken first;
- **best first, then chains**: two triangles left single with a chain of
  pairs between them get partners when the pairs of the chain are taken
  apart and joined one step along. This is an augmenting path of the
  matching (Berge 1957), searched breadth first among 400 triangles at
  most, without the blossoms of Edmonds' algorithm (a chain round an odd
  ring of triangles can be missed);
- **rows, then best first, then chains** (in use): the frontal fill lays
  its triangles in rows along the walls. Counted in steps from the boundary
  of the inside, a triangle that stands on the row below has an even number
  and the two beside it, hanging from the row above, the next odd one; a
  pair of an even triangle with one a step further always lies in one row,
  two sides along it. Which of the two neighbours is taken alternates from
  row to row, so the quads of two rows lean against each other and the
  smoothing stands them upright.

Irregular nodes are inner nodes where three, five or another number of cells
meet instead of four. The fewest any quad mesh of an outline can have follows
from Euler's formula: Σ (4 − cells at an inner node) + Σ (2 − cells at a
boundary node) = 4 (1 − holes); with one cell at a square corner, three at a
reentrant one and four at a tip the second sum is fixed, and each node of
three or five cells takes one from the first.

| Outline | Joined | Quads | Least | Mean | Irregular nodes (3 / 5 / other) | Fewest possible | Pairs | Single | Time |
|---|---|---|---|---|---|---|---|---|---|
| channel | best first | 8103 | 0.663 | 0.957 | 618 (303 / 312 / 3) | 20 | 736 | 269 | 101 ms |
| channel | best first, chains | 7871 | 0.589 | 0.969 | 216 (102 / 109 / 5) | 20 | 852 | 37 | 119 ms |
| channel | rows, chains | 7871 | 0.591 | 0.970 | 203 (96 / 101 / 6) | 20 | 852 | 37 | 119 ms |
| cylinder in a duct | best first | 1602 | 0.695 | 0.962 | 97 (48 / 49 / 0) | 4 | 156 | 38 | 18 ms |
| cylinder in a duct | best first, chains | 1568 | 0.629 | 0.966 | 42 (20 / 22 / 0) | 4 | 173 | 4 | 18 ms |
| cylinder in a duct | rows, chains | 1568 | 0.642 | 0.971 | 33 (16 / 16 / 1) | 4 | 173 | 4 | 18 ms |
| backward step | best first | 2650 | 0.622 | 0.953 | 172 (89 / 83 / 0) | 0 | 261 | 72 | 29 ms |
| backward step | best first, chains | 2582 | 0.689 | 0.971 | 58 (31 / 27 / 0) | 0 | 295 | 4 | 27 ms |
| backward step | rows, chains | 2584 | 0.628 | 0.976 | 57 (32 / 22 / 3) | 0 | 294 | 6 | 26 ms |
| airfoil | best first | 4758 | 0.540 | 0.955 | 359 (191 / 160 / 8) | 2 | 483 | 157 | 78 ms |
| airfoil | best first, chains | 4620 | 0.540 | 0.963 | 163 (86 / 72 / 5) | 2 | 552 | 19 | 73 ms |
| airfoil | rows, chains | 4620 | 0.540 | 0.963 | 166 (89 / 71 / 6) | 2 | 552 | 19 | 79 ms |
| plate with holes | best first | 12969 | 0.615 | 0.962 | 323 (146 / 176 / 1) | 36 | 485 | 119 | 50 ms |
| plate with holes | best first, chains | 12893 | 0.596 | 0.962 | 209 (89 / 119 / 1) | 36 | 523 | 43 | 58 ms |
| plate with holes | rows, chains | 12893 | 0.578 | 0.961 | 197 (87 / 101 / 9) | 36 | 523 | 43 | 64 ms |
| three-element wing | best first | 8416 | 0.540 | 0.951 | 633 (330 / 293 / 10) | 6 | 771 | 257 | 126 ms |
| three-element wing | best first, chains | 8176 | 0.540 | 0.958 | 298 (156 / 135 / 7) | 6 | 891 | 17 | 133 ms |
| three-element wing | rows, chains | 8176 | 0.540 | 0.961 | 280 (148 / 123 / 9) | 6 | 891 | 17 | 132 ms |

Every mesh is valid, has quads only and no cell below 0.4.

**Outcome: rows, then best first, then chains is kept.** The chains are what
counts: they give all but 4 to 43 triangles a partner and cut the irregular
nodes to a third to two thirds of the classical way on every outline. The
rows add a little on top: fewer irregular nodes on five outlines (3 more on
the airfoil) and a mean scaled Jacobian that is higher on four, equal on one
and 0.001 lower on one. The worst cell is not better for it (0.58 to 0.64
against 0.59 to 0.69 with chains alone, where the fan does not set it). The
two other ways stay in the code as `Pairing::BestFirst` and
`Pairing::BestFirstChains` for this table and its test; they are no setting.

**What the table also says:** free quads have 5 to 80 times the irregular
nodes a quad mesh of the outline needs (203 against 20 on the channel; the
backward step needs none and has 57).
Triangles joined in pairs cannot do much better; the blocks of the next part
are the answer to that, and this column is what they are measured by
(PL-20).

### The flue gas channel

`kofl mesh Flue_Gas_Channel.step OUT --cells quads` gives 7,428, 13,259 and
22,844 hexahedra at the three levels (the mixed mesh: 11,242, 19,802,
36,034 cells) in 0.2 to 0.8 s, every cell good: least scaled Jacobian 0.61,
0.53, 0.56, mean 0.97 to 0.98; 253, 323 and 379 irregular nodes against 20.
FoehnCraft (`foehn mesh`) reads all three as valid: hexahedra only, no
inverted face, no face above 70° of non-orthogonality (largest 37.9°, 51.3°
and 40.6°), skewness up to 0.37, the patch areas of the part. No flow was
solved on them yet.

The largest ratio of the areas of two neighbouring cells is 17.7 at the
coarse level against 5.8 in the mixed mesh. It is between the last layer
(0.75 mm high) and the first quad of the inside (12.5 mm, as long as the wall
edge): a triangle on the same edge has less than half the area of that quad.
More layers or a larger growth close the gap, as in the mixed mesh.

### What part 1 leaves open

- The blocks (PL-18, PL-19, PL-21), the proposal with its alternative (PL-20,
  PL-22) and the editing (PL-23) are the next parts; until then all quads
  means free quads everywhere.
- The pairing is a matching without blossoms; 4 to 43 triangles stay single
  on the test outlines. Triangles laid for quads from the start (right
  triangles placed along a cross field, Remacle et al., "A frontal Delaunay
  quad mesh generator using the L∞ norm", IJNME 94, 2013) would give the
  backup more regular quads; not built, the blocks come first.
- The quads next to the layers are as long as the wall edges and as high: the
  jump from the last layer to them is larger than with triangles (above).
- Cells at the tip of a fan have a scaled Jacobian of 0.5 to 0.71 by their
  shape.

