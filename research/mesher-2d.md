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


## Step 2, part 2a as built: blocks along the centre lines

Part 2a is the blocking of PL-19 for the **inside** of a part (what its wall
layers leave), as an algorithm with tests and a benchmark. `kofl mesh` does
not use it yet: the join to the wall layers, the check with the free quads as
backup and the command are part 2b. Code: `mesh2d/centreline.rs` (centre
lines), `mesh2d/blocks.rs` (blocks, counts, grid). Clean-room: built from the
paper of Cheny, Corman, Ledoux, Ray and Sokolov ("Planar quad meshing with
guarantees", 2026; read in full, no code opened) and from Soni's
interpolation as the textbooks give it. Where the method below leaves the
paper it says so; those parts are derived here and checked by the numbers
at the end, not proved.

### Centre lines

The loops of the region are divided into pieces a quarter of the local cell
size long. The constrained Delaunay triangulation of the points
(`planar::Cdt`) gives, inside the region, triangles whose circumcentres are
points of the centre lines (the medial axis); two triangles with one circle
are one point. A triangle with one neighbour is the end of a line, one with
three a junction. Three rules tidy the lines (the paper moves boundary
points instead; here the points stay, since the mesh is put on the true
boundary afterwards):

- an end whose points lie on its neighbour's circle within 5 % of the
  spacing is taken into the neighbour (noise of a round wall);
- no line runs into a convex corner that turns by less than 45°, and none
  into a rounded end whose arc spans less than 100°: two cells meet there,
  the cells follow the wall round it;
- a point where the loop turns by more than 20° is a **sharp corner**: the
  mesh has a node there.

Every crossing of a line with a Delaunay edge is a **station**: a centre, the
boundary point on the left (a) and on the right (b), the radius, and the
**medial angle** between the two radii.

### Three patterns by the medial angle

A stretch is a run of stations of one kind.

- **Along** (angle 135° or more, the walls nearly parallel; the paper's
  green pattern): the centre line is a line of the mesh, with one block on
  either side between wall and centre line.
- **Across** (below 135°, the walls open like a wedge; the paper's red
  pattern, and its blue one where the stretch starts in a corner): the
  centre line is the diagonal of a block, the kite, and beside it lie two
  blocks along the walls that are as high as the radius at the narrow end.
- **Stem** (not in the paper): where the two radii at a junction are closer
  together than 50°, the stretch from the junction back to where they stand
  at 90° gets no cells of its own. This is the centre line between two
  bodies that runs out into open space. Seen from the junction the two
  bodies are one, the two radii to them are nearly the same line, and a kite
  between them would have their angle as its sharpest corner. Both radii
  are replaced by one line: the centre line back to the narrow end and the
  radius there. The blocks of the branches on either side lie against it.
  The node at the narrow end has three cells (the kite before it and one
  block on either side), at 90° and twice 135°.

The paper lays its patterns over every short piece of the axis and then
quantizes a T-mesh (Campen, Bommes and Kobbelt 2015). Here they lie over
whole stretches, which makes the counts simple.

### Counts that fit by construction

Let n be the number of cells on a radius, between wall and centre line.

- Along a stretch n stays, on either side; the number of cells along the
  centre line is free (the same on both sides).
- Across a stretch, from the narrow end to the wide end, n grows by the
  number of cells along the **other** wall: the lines that leave the other
  wall cross the centre line and run on beside this wall. In a corner n is 0.
- Along a stem both n grow by its number of cells.
- Where branches meet, a radius has one n for the two branches beside it.

So n is chosen per radius (one unknown for all radii an along stretch
joins), from the number of cells of the asked sizes on it, and raised until
every across stretch grows by one cell at least and by one more for every
sharp corner inside the other wall. Every choice gives a mesh in which no
line ends inside the region. A stretch whose rule cannot be met (a ring of
across stretches) becomes an along stretch; none of the six outlines needs
that. This replaces the general quantization; what it does not do is balance
the sizes: the counts are lower bounds, so where one wall is fine and the
other coarse, cells are longer than asked along the fine wall (three cells
round the fan behind the airfoil).

The cells on a radius are counted by halving the line until Simpson's rule
and the trapezoid agree within 2 %: next to a wall, one over the size falls
by a factor of a thousand, and a rule on three points counts 1,500 cells
where there are 37 (first size 0.0005, growing by 0.2 per unit of length,
on a radius 4.5 long).

### The grid

- **Feet.** The centre lines come from points, so a radius steps from point
  to point while its centre moves steadily. The foot is put between the
  points: where the centre lies between the two lines of equal distance to
  the neighbour points, as a share of half an edge either way. It depends on
  the centre and the point alone, so all branches at a junction agree, and
  on a straight wall it is the true foot. On a sharp corner the foot stays,
  as the true radius does; the kind of the blocks changes once at most while
  it stays, since two cuts would leave a block with a side of no length.
- **Sides.** The nodes on a radius follow the sizes (the same count as
  above). Every other side, a wall, the centre line or the edge of a kite,
  is divided by its own length over the sizes; a wall gets a node on every
  sharp corner inside it.
- **Insides.** Transfinite interpolation with the shares of the nodes along
  the sides as parameters (Soni 1985), not their numbers: with radii graded
  by a thousand, numbers fold the cells next to the wall.
- **Smoothing.** `mesh2d::relax`, the fold-free corner energy of the block
  smoother, boundary nodes held.

A rounded end with an arc of 100° or more (the paper's purple pattern) is
not built and is refused; none of the six outlines has one after the rules
above.

### Benchmark against free quads (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_centre_lines`.
Candidate: the blocks, on the inside of each outline. Classical side: the
free quads of part 1, which are the whole mesh with its wall layers, so the
cell counts are not comparable and the irregular nodes of the free quads
include those of the fans (a few per sharp tip).

| Outline | Stretches along / across / stems | Blocks | Cells | Least scaled Jacobian, raw and smoothed | Mean | Irregular nodes (3 / 5 / 6 cells) | Fewest | Free quads: least | Free quads: irregular |
|---|---|---|---|---|---|---|---|---|---|
| channel | 14 / 20 / 6 | 80 | 2,783 | 0.154, 0.580 | 0.972 | 24 (2 / 22 / 0) | 20 | 0.591 | 203 |
| cylinder in a duct | 4 / 8 / 0 | 24 | 547 | 0.782, 0.887 | 0.993 | 4 (0 / 4 / 0) | 4 | 0.642 | 33 |
| backward step | 2 / 6 / 0 | 12 | 900 | 0.419, 0.748 | 0.980 | 1 (0 / 1 / 0) | 1 | 0.628 | 57 |
| airfoil | 4 / 6 / 0 | 18 | 2,202 | 0.692, 0.772 | 0.987 | 4 (0 / 4 / 0) | 4 | 0.540 | 166 |
| plate with holes | 28 / 26 / 0 | 126 | 2,948 | 0.536, 0.637 | 0.982 | 32 (0 / 28 / 4) | 36 | 0.578 | 197 |
| three-element wing | 10 / 10 / 4 | 42 | 4,041 | 0.449, 0.540 | 0.952 | 12 (0 / 12 / 0) | 12 | 0.540 | 280 |

Centre lines take 13 to 280 ms, the smoothing 6 to 200 ms. "Fewest" counts a
node with six cells twice, which is why the plate lies below it: where three
along stretches meet between three holes, six cells of 60° share a node.

**Outcome.** The blocks are kept as the proposal for the inside: no cell
below the limit of 0.4 on any of the six outlines, a mean of 0.95 to 0.99
(free quads 0.95 to 0.98), and the irregular nodes at the fewest possible on
four, within two pairs of it on the channel, against 6 to 57 times as many.
The worst cell is better on four outlines and within 0.02 on two (channel
0.580 against 0.591, wing 0.540 against 0.540). The free quads
stay as the backup of PL-17.

What each rule is worth, from the runs while it was built: with feet on the
points, 25 cells of the channel had a side of no length; with numbers as
parameters and three-point counts, 123 cells behind the airfoil were folded;
without stems, 492 cells of the wing were collapsed in thin kites between
its elements, and the fans round the vane tails of the channel took 600
more cells.

### What part 2a leaves open

- The join to the wall layers, the cell-by-cell check with free quads where
  a block misses the limit, and `kofl mesh` (part 2b); the cross field as
  rival, the proposal and the editing (PL-19, PL-22, PL-23).
- No proof of the geometry: the paper proves that a blocking exists and
  conjectures that its cells do not fold under refinement; the stem and the
  counts by lower bounds are outside even that. Every grid is measured.
- Counts are not balanced against the sizes asked (above).
- A rounded end, a branch that lies wholly in the sector of one sharp
  corner, and two stems that share a radius are refused.
- A wall that is a curve is followed by the polygon of the layer tops; with
  no layers the nodes would have to be put on the curve itself.

## Step 2, part 2b as built: blocks joined to the wall layers

Part 2b makes the blocks of part 2a the way `kofl mesh --cells quads` fills
the inside: each wall keeps its own ring of layers (PL-18), the blocks are
laid in what the layers leave and joined to them node to node, the mesh is
checked cell by cell (PL-21), and the free quads of part 1 are the backup
(PL-17). Code: `mesh2d/block_quads.rs` (the join and the check), with
changes in `mesh2d/blocks.rs` and `mesh2d/centreline.rs` (counts, corners,
junctions) and `mesh2d/layers.rs` (the columns of each ring are kept).
Clean-room: nothing was read for the join; the blocks are those of part 2a.

### Method

1. **Everything at twice the size, split once at the end.** As for the free
   quads: the layers are built two at a time on a size field of twice the
   size, the blocks are laid at twice the size, and every cell is split once
   (a quad into four, the triangle at the tip of a fan into three). The split
   leaves quads only whatever the counts of the blocks are, so the fan of a
   sharp tip needs no pattern of its own and no count has to be even.
2. **Nodes the blocks must have.** The loop round the inside is the tops of
   the layer columns and the open edges. The blocks get a wall node on every
   corner of a wall, at both ends of every fan, where a boundary changes and
   at the ends of each ring. The corners are those of the wall itself: the
   tops over a rounded nose turn by 30° from column to column at twice the
   size, and taking those for corners gave a vane of the channel 18 cells
   on one piece of its nose and the whole mesh 12,216 cells.
3. **Columns under the wall nodes.** The blocks choose where their nodes lie
   on the tops. Under each one a column of layer nodes is put between the
   two built columns beside it: its foot on the curve of the wall, and every
   node as far from the foot as the nodes of the two built columns are from
   theirs, in the direction between the two. A node on the chord between its
   neighbours would stand lower than its layer by 1 - cos of half the angle
   between the built columns (3 % where they stand 30° apart), and the first
   cell height would wave along a curved wall. A wall node of the blocks
   closer than 0.45 cells to a node they must have is moved onto it.
4. **Fans.** A piece of a fan is one cell at the tip. A node of the blocks
   on its top gets no column (that would cut the sector in two: cells of
   0.28 at the tip of the airfoil); the cell under it becomes a triangle and
   a quad that share the node, and the split makes quads of them.
5. **Split, smooth, check.** `quads::split` and `mesh2d::relax` as in part 1.
   Then every cell is measured. A folded cell, or one of the inside below
   0.2, gives the blocks up: the part gets the free quads, and the report
   keeps the reason and the place. Cells between 0.2 and 0.4 are listed by
   stretch.

### What changed in the blocks

- **Cells on a wall.** Each wall of a stretch needs the cells its length
  asks at the sizes there. An along stretch takes the larger of its two
  needs, and across a stretch a radius grows by what the other wall needs.
  In part 2a the mean decided: on whole meshes that leaves the airfoil with
  64 of the 108 wall cells its sizes ask and a vane with 50 of 66, in meshes
  that pass every quality limit with fewer cells (airfoil 3,950 against
  5,678, worst cell 0.54 against 0.44). The wall is where the sizes were
  asked for, so the finer wall decides; the price is the cells of the block
  beside it.
- **Lines across a stretch follow its radii.** The nodes of the centre line
  of an along stretch lie where the radii of the wall nodes on either side
  end, half way between the two. Divided by its own length, the centre line
  gave oblique lines beside a vane, and a cell folded where layers and
  blocks are joined.
- **Close junctions are one.** Two junctions with a line between them
  shorter than one cell are joined. The outlet duct of the channel had a
  band of cells half a cell wide from wall to wall (77 blocks and 24
  irregular nodes, now 75 and 22; the plate 108 blocks, now 100).

### Benchmark against free quads (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_block_quads`.
Candidate: the blocks joined to the layers. Classical side: the free quads
of part 1. Both are whole meshes of the same outline with the same layers
and sizes.

| Outline | Inside | Quads | Least scaled Jacobian | Mean | Irregular nodes (3 / 5 / other) | Fewest | Blocks | Time |
|---|---|---:|---:|---:|---|---:|---:|---:|
| channel | blocks | 10,000 | 0.537 | 0.976 | 22 (1 / 21 / 0) | 20 | 75 | 259 ms |
| | free | 7,871 | 0.591 | 0.970 | 203 (96 / 101 / 6) | | | 118 ms |
| cylinder in a duct | blocks | 1,412 | 0.891 | 0.993 | 4 (0 / 4 / 0) | 4 | 24 | 14 ms |
| | free | 1,568 | 0.642 | 0.971 | 33 (16 / 16 / 1) | | | 17 ms |
| backward step | blocks | 3,266 | 0.575 | 0.981 | 4 (3 / 1 / 0) | 0 | 12 | 54 ms |
| | free | 2,584 | 0.628 | 0.976 | 57 (32 / 22 / 3) | | | 25 ms |
| airfoil | blocks | 5,678 | 0.436 | 0.967 | 11 (6 / 5 / 0) | 2 | 18 | 153 ms |
| | free | 4,620 | 0.540 | 0.963 | 166 (89 / 71 / 6) | | | 78 ms |
| plate with holes | blocks | 13,132 | 0.634 | 0.974 | 32 (4 / 20 / 8) | 36 | 100 | 103 ms |
| | free | 12,893 | 0.578 | 0.961 | 197 (87 / 101 / 9) | | | 54 ms |
| three-element wing | blocks | refused | | | | 6 | | |
| | free | 8,176 | 0.540 | 0.961 | 280 (148 / 123 / 9) | | | 128 ms |

"Fewest" is the least any mesh of quads of the whole outline can have; a
node with six cells counts twice, which is why the plate lies below it.

The flue gas channel from its STEP file (`kofl mesh ... --cells quads`,
and the same with `"quads": "free"`):

| Level | Inside | Cells | Blocks | Least | Mean | Irregular nodes | Largest area ratio | Non-orthogonality, at the walls | Skewness | Time |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| coarse | blocks | 8,140 | 75 | 0.589 | 0.981 | 22 | 17.2 | 41.2°, 8.1° | 0.23 | 0.23 s |
| | free | 7,428 | | 0.612 | 0.965 | 253 | 17.7 | 37.9°, 4.6° | 0.37 | 0.20 s |
| medium | blocks | 14,468 | 75 | 0.664 | 0.984 | 22 | 10.8 | 40.0°, 6.7° | 0.25 | 0.38 s |
| | free | 13,259 | | 0.533 | 0.972 | 323 | 10.8 | 51.3°, 2.9° | 0.30 | 0.45 s |
| fine | blocks | 24,980 | 78 | 0.596 | 0.986 | 22 | 6.7 | 39.0°, 4.0° | 0.24 | 0.84 s |
| | free | 22,844 | | 0.564 | 0.982 | 379 | 5.8 | 40.6°, 1.5° | 0.35 | 0.79 s |

FoehnCraft reads all six meshes as valid (`foehn mesh`, run by hand). No
flow was solved on them.

**Outcome.** The blocks are kept as the default of `--cells quads`, the
free quads as the backup and on request (`mesh2d.quads: free`). On the five
outlines the blocks can mesh, every cell is good, the irregular nodes are 6
to 15 times fewer (4 to 32 against 33 to 203, the channel 22 at every level
against 253 to 379) and the mean scaled Jacobian is better on all five. The
price: 0.9 to 1.3 times the cells, up to twice the time on the scripted
outlines, and a worst cell that is better on two outlines and on the channel
from its STEP file at two of three levels, and worse on three (scripted
channel 0.54 against 0.59, backward step 0.58 against 0.63, airfoil 0.44
against 0.54). The cells at the walls lean a little more (4° to 8° against
1.5° to 4.6° on the channel): the columns under the wall nodes of the blocks
are not evenly spaced.

What each rule is worth, each taken out by hand with the tests run: columns
on the chords, a layer node of the cylinder stands a quarter of a percent
low; a column under a node on a fan top, the fan of the airfoil has more
cells at its tip than sectors, the worst at 0.28; centre-line nodes by
length, the channel folds and falls back to free quads; the mean of two walls and junctions never joined,
the numbers above. One rule changes nothing on the six outlines and is kept
as the guard that the division of a wall relies on: a wall needs one cell
more than it has corners.

### What part 2b leaves open

- **The backup is for the whole part.** PL-17 asks for free quads in the
  region that fails, with the share of the area. The wing shows the need:
  at twice the size the blocks that run out of the gap between slat and
  main element are thinner than their cells and fold, and the whole wing
  gets free quads. Taking out the stretches that fail and filling their
  hole with free quads is the next step; an untangling smoother (Garanzha
  et al. 2021) for a folded start is the other route.
- **No refinement and retry** of a blocking that fails (PL-21: gridded and
  checked once).
- **Block borders.** Where a fine block meets a coarse one the grid lines
  bend: the worst cell of the airfoil lies on the border below its trailing
  edge, where the fine columns of the airfoil wall run out to the far
  field. Balancing the counts against the sizes (an integer optimisation as
  in the paper) and smoothing across borders would straighten them.
- **Refused, so free quads:** layers that end with their side open to the
  inside (a wall that runs on into an edge without layers), more than two
  nodes of the blocks on one piece of a fan, a feature of the boundary
  smaller than one cell (found on made-up steps and notches: the sides of a
  block do not fit together), and what part 2a refuses.
- The cross field as rival, the proposal, its alternative and the editing
  (PL-19, PL-22, PL-23) are parts 3 and 4. No proof; no flow solved.

## Step 2, part 2c as built: free quads only where a block fails

`mesh_algorithms::mesh2d::block_quads::mesh` no longer gives the blocks of
a whole part up when one of them fails (PL-17, PL-21). The blocks are tried
stretch by stretch: a stretch that cannot be built, cannot be joined to the
wall layers, or leaves a cell below the limit is taken out, and what the
blocks leave open is filled with the free quads of part 1 between the
blocks that stay. The report lists every such place with its reason, where
it is, its cells and its share of the area (`Report::regions`), and
`svg::svg_with` tints the cells. Built from the papers named below and
from the parts before; no source of another mesher was read.

### Method

1. **Blocks where they can be built.** `Layout::grid_where_possible` builds
   the grid stretch by stretch (the stems first). A stretch that cannot be
   built is left out with its reason, and with it the stretches that lie
   against a stem that cannot be built. A rounded end, which has no block
   pattern yet, is left open in place of refusing the region. The blocks
   beside such a place end at their own sides.
2. **Blocks that are laid folded are untangled.** At twice the cell size a
   stretch can be thinner than its cells and is laid with folded cells (the
   fan of blocks above the slat of the wing, 167 cells with a scaled
   Jacobian down to -1). The grid is then untangled by the minimiser of the
   smoothing with the continuation of Garanzha et al. 2021
   (`relax::untangle`): the energy of a corner with the Jacobian J against
   a square corner of the cell's size is
   E = tr(JᵀJ) / χ(det J, ε) + λ (det² J + 1) / χ(det J, ε) with
   χ(D, ε) = (D + √(ε² + D²)) / 2. With ε above zero a folded corner
   (det J < 0) has a finite energy and a slope that unfolds it; ε starts
   from the worst corner and shrinks after every round of the minimiser, by
   the rule of the paper, until no corner is folded and the barrier is
   thin. A folded cell has no area to take its size from, so it gets
   √(¼ (s₀ + s₂)(s₁ + s₃)) from its four sides. The nodes on the boundary
   stay, and so do the nodes round a place without blocks: nothing lies
   there yet that keeps the blocks out, and blocks pulled into it leave an
   opening whose edges cross. A stretch that stays folded is taken out.
3. **Join where the blocks are.** `join` no longer needs the blocks to
   cover the inside. A side of a block whose two nodes are wall nodes
   covers the piece of the boundary of the inside between them; the layer
   columns under that piece are rebuilt under the wall nodes of the blocks
   as in part 2b. Every other node of that boundary keeps the column the
   layer builder gave it, and a wall node of a block within 0.45 cells of
   such a node is moved onto it. A refusal of the join now names the wall
   nodes it is about, and the stretches that use them are taken out.
4. **Fill what is open.** The openings are found from the cells alone
   (`fill_open`): a side of a cell without a cell across it that is no edge
   of the outline, and an edge of the outline without a cell. These edges
   are closed chains with the opening on their left. They are filled by the
   frontal Delaunay fill of step 1 (`fill::triangles`, now also for chains
   of loose edges, with the even-odd rule over all of them as the inside),
   at the sizes of the edges the triangles start from, so the free quads
   are as fine as the blocks beside them. The triangles that hang together
   are one region. If a side is still open after the fill, the mesh is
   refused with the place.
5. **Pair, split, smooth, measure, repeat.** The triangles are joined in
   pairs (`quads::pair` from the first triangle on, so the cells of the
   blocks and the caps stay), every cell is split once and the inside is
   smoothed, as in parts 1 and 2b. Every cell of a block is measured: a
   stretch with a folded cell or one below 0.2 is taken out and the steps
   3 to 5 run again with what is left; a stretch that was laid folded must
   be good (0.4) after untangling, or it goes the same way. Cells between
   0.2 and 0.4 of other stretches are listed as before. The free quads are
   reported with their least scaled Jacobian and are not a reason to give
   anything up.
6. **The whole part** still gets free quads (`Report::backup`) when no
   block is left, or for what cannot be made local yet (below).

### Benchmark: what to do with blocks that are laid folded (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_block_quads -- sizes`.
Classical side: take the stretches with a folded cell out and fill their
place with free quads at once. Candidate from the graphics literature:
untangle first (Garanzha, Kaporin, Kudryavtseva, Protais, Ray and Sokolov,
*Foldover-free maps in 50 lines of code*, ACM Trans. Graph. 40(4), 2021),
with two rules for what stays: every untangled stretch above 0.2, or only
those that come out good. Six outlines at five largest cell sizes (0.5, 0.71,
1, 1.41 and 2 times the one of the tests), 90 meshes, all of them valid
meshes of quads. In 26 of the 30 cases no stretch fails and the three ways
give the same mesh; these are the four where they differ:

| Outline, largest cell | Blocks laid folded | Quads | Least | Flagged cells | Irregular nodes | Blocks | Free quads: places, share of the area | Time |
|---|---|---:|---:|---:|---:|---:|---|---:|
| channel, x 2 | untangled, kept when good | 7,792 | 0.527 | 0 | 24 | 71 | 0 | 0.7 s |
| | untangled and kept | 7,792 | 0.527 | 0 | 24 | 71 | 0 | 0.7 s |
| | free quads at once | 7,651 | 0.505 | 0 | 42 | 68 | 1, 5.1 % | 0.3 s |
| wing, x 1 | untangled, kept when good | 11,401 | 0.415 | 0 | 92 | 28 | 2, 0.8 % | 2.0 s |
| | untangled and kept | 12,144 | 0.249 | 11 | 65 | 31 | 1, 1.5 % | 1.5 s |
| | free quads at once | 10,869 | 0.374 | 3 | 115 | 26 | 2, 6.9 % | 0.6 s |
| wing, x 1.41 | untangled, kept when good | 10,884 | 0.405 | 0 | 88 | 28 | 2, 0.8 % | 1.9 s |
| | untangled and kept | 11,625 | 0.226 | 26 | 63 | 31 | 1, 1.5 % | 1.4 s |
| | free quads at once | 10,381 | 0.400 | 1 | 112 | 26 | 2, 7.2 % | 0.5 s |
| wing, x 2 | untangled, kept when good | 10,080 | 0.314 | 2 | 63 | 32 | 1, 0.6 % | 1.1 s |
| | untangled and kept | 10,080 | 0.314 | 2 | 63 | 32 | 1, 0.6 % | 1.1 s |
| | free quads at once | 9,771 | 0.402 | 0 | 91 | 30 | 1, 6.2 % | 0.5 s |

The wing with free quads everywhere has 8,176 quads, a worst cell of 0.540
and 280 irregular nodes. At 0.5 and 0.71 times the size the wing is meshed
in blocks alone (36 blocks, worst cell 0.50 and 0.45, 32 and 31 irregular
nodes).

**Outcome.** Untangling is kept, with the rule that an untangled stretch
stays only when it comes out good (the maintainer's choice by card,
2026-12-28). Untangling saves blocks: the coarse channel keeps all of
them with a better worst cell than with free quads in the folded place,
and on the wing the area in free quads falls from about 7 % to 1 % or
less, with 20 to 50 fewer irregular nodes. Kept as they come, untangled
blocks can be poor: the thin fan above the slat stays at 0.25 and 0.23
with 11 and 26 flagged cells, and the last smoothing of the whole mesh is
dropped there because it makes that cell worse. Taking that stretch out
costs 3 blocks and about 25 irregular nodes and leaves no cell below 0.4
at the two sizes where it folds. The price of untangling is time: 2 to 4
times that of free quads at once on the parts that fold, nothing on the
others. At twice the size the wing has 2 cells at 0.31 in a stretch that
was not laid folded; they are listed as flagged, as in part 2b.

The wing of the six outlines, as it is built now, against part 2b:

| Outline | Inside | Quads | Least | Mean | Irregular nodes (3 / 5 / other) | Fewest | Blocks | Free quads |
|---|---|---:|---:|---:|---|---:|---:|---|
| three-element wing | blocks, free quads where they fail | 11,401 | 0.415 | 0.944 | 92 (49 / 40 / 3) | 6 | 28 | 2 places, 0.8 % of the area |
| | free (part 2b gave the wing this) | 8,176 | 0.540 | 0.961 | 280 (148 / 123 / 9) | | | everywhere |

The two places: the region under the main element that no block covers
(371 quads, 0.6 % of the area, least 0.62), and the fan above the slat
(286 quads, 0.15 %, least 0.42). The other five outlines have the numbers
of part 2b in every column, and their pictures are byte for byte those of
part 2b.

A rounded end, through the command (`kofl mesh slot.stl OUT --cells quads`
on `test-fixtures/slot-rounded-end`, a dead-end slot of 300 x 100 with a
half circle at its end): 703 cells in 4 blocks, free quads in the end on
8.8 % of the area, 8 irregular nodes, worst cell 0.77. With free quads
everywhere, as part 2b meshed it: 685 cells, 23 irregular nodes, worst
cell 0.75. FoehnCraft reads the mesh as valid, as it does the three
meshes of the flue gas channel, which are those of part 2b (8,140, 14,468
and 24,980 cells).

### Refining the centre lines and trying again (PL-21): tried, not built

PL-21 asked for a second try with a finer sampling of the centre lines
when a blocking folds. Measured before building it: with 6, 8 and 12
points per cell on the boundary in place of 4 (`centreline::Options::pieces`),
the wing at the three sizes and the coarse channel have the same stretches
laid folded and the same place without blocks. The meshes are not better
for it: the wing at 1.41 times the size with 8 points has 13,924 quads in
place of 10,884 and 10.4 % of its area in free quads in place of 0.8 %.
The folds come from the shape
of the blocks (a fan thinner than its cells), not from the sampling. The
second try is left out by the maintainer's choice (card, 2026-12-28);
untangling is what is tried before free quads.

### What part 2c leaves open

- **The place without blocks under the wing is a gap of the layout.** Two
  stems end side by side at a junction that was joined from two close
  ones, and no stretch lies between them. It appears at the test size and
  coarser, not at 0.5 and 0.71 times the size. The free quads fill it; the
  layout should not leave it.
- **Layers that end with their side open to the inside** (a wall that runs
  on into an edge without layers) still give the whole part free quads:
  the side of the stack is not a place a block can be taken out of.
- **A rounded end** gets free quads. A block pattern for it (a half disc)
  would keep it in blocks.
- **A wall without layers that turns from a line into an arc** has a mark
  at the joint; a block without a node there is taken out with its whole
  stretch (a slot without layers keeps 15 % of its area in blocks).
- **Reasons.** A region names the first reason found and lists the others
  once each; it does not say which stretch each belongs to.
- Block borders, the cross field as rival, the proposal and the editing
  are open as after part 2b. No proof; no flow solved.

## Step 2, part 3a as built: the blocks as a proposal to look at

`kofl mesh PART PLAN --cells quads --plan` shows the blocks of a mesh of
quads before a mesh is made (PL-22): the picture `blocks.svg`, the file
`blocks.json` and the settings that mesh exactly these blocks. No method
of a paper is in this part and nothing is benchmarked: it reports what
parts 2a to 2c lay. The second layout from a cross field and the pick
between the two (PL-19) are the parts after it.

### The proposal is a mesh that is thrown away

A proposal can be made in two ways: from the layout of the centre lines
alone, before the join to the wall layers, or from the finished mesh. The
first is cheaper and wrong in the places that matter: which stretches are
taken out, which blocks were untangled and where the free quads lie is
known only after the join, the split and the cell check of part 2c. So the
proposal is made from the finished mesh: `build::propose` meshes as
`kofl mesh` does and writes only the blocks. The price is the time of one
mesh (14 ms to 1.1 s on the six outlines); the gain is that the proposal
and the mesh come out of one function and cannot differ. A test compares
the two files of a plan and of the mesh made from its settings byte for
byte.

### Finding the blocks again in the finished mesh

The blocks of `mesh2d::blocks` are rows of cells of a grid at twice the
size. Until the mesh is finished they are joined to the wall layers (grid
nodes become mesh nodes, `Joined::of_grid`; their cells come after the
cells of the layers, `Joined::blocks_from`), every cell is split into four
(`Finished::first`: the first of the four cells of a coarse cell;
`Finished::middle`: the node put on a coarse edge) and the nodes are
moved by the smoothing. `block_quads::blocks_in` follows each block
through these steps: a side is its row of grid nodes with the middle node
of every edge between them, its cells are the four cells of each of its
grid cells. A block that came out mirrored is turned so that its sides
run counter-clockwise with the wall side first. Each block is reported as
`quads::Block`: the stretch, the pattern (along or across the centre
line), the part (beside a wall or the kite), the cells along its two
directions, the four sides as rows of mesh nodes from corner to corner,
its cells and its least scaled Jacobian. The test
`a_block_of_the_report_is_a_patch_of_the_mesh` checks on the six outlines
and a slot that the sides of a block close into a loop that holds exactly
the area of its cells.

### Corners and edges

A picture and a file need the blocks as corners, edges and faces, as a
block topology has them. `proposal::Proposal::of` cuts every side of a
block where a side of any block ends and where what lies across it
changes: another block, the wall layers, free quads or the boundary.
Blocks along centre lines do not always meet corner to corner: where one
block ends on the side of another, the corner of the first lies inside
the side of the second, a T. Such a corner cuts the side of the second
block into two edges, so every edge has one or two blocks and one kind
of neighbour, and a block has four corners and one or more edges on each
side (`block_edges`). On the test outlines every such place is a corner
of a block and a change of the neighbour at once; the two rules are
checked apart on a hand-made mesh
(`a_side_is_cut_at_every_corner_and_where_the_neighbour_changes`). The
grid lines do not end at a T: the cells of the
blocks meet node to node, and the T is a corner of the blocks only. The
irregular nodes of the mesh are a different thing: nodes where three or
five cells meet. Most are corners of blocks, but a fan cap and a place
with free quads have their own, so the picture marks every such node of
the mesh and not only the corners.

| Outline | Cells | Blocks | Corners | Edges | between two blocks | to the wall layers | to free quads | on the boundary | Sides cut by a T | Places with free quads | Mesh | Proposal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| channel | 10,000 | 75 | 125 | 204 | 140 | 60 | 0 | 4 | 28 | 0 | 274 ms | 8 ms |
| cylinder in a duct | 1,412 | 24 | 39 | 63 | 39 | 19 | 0 | 5 | 6 | 0 | 14 ms | 1 ms |
| backward step | 3,266 | 12 | 22 | 33 | 17 | 12 | 0 | 4 | 2 | 0 | 55 ms | 3 ms |
| airfoil | 5,678 | 18 | 30 | 48 | 28 | 6 | 0 | 14 | 4 | 0 | 159 ms | 4 ms |
| plate with holes | 13,132 | 100 | 136 | 244 | 156 | 88 | 0 | 0 | 0 | 0 | 110 ms | 11 ms |
| three-element wing | 11,401 | 28 | 50 | 79 | 40 | 15 | 9 | 15 | 4 | 2 | 1,110 ms | 9 ms |

"Proposal" is the time of the corners, the edges and the picture after the
mesh. The flue gas channel from its STEP file at the level coarse: 75
blocks, 124 corners, 203 edges, 4,864 of 8,140 cells in blocks and 3,276
in the wall layers; the slot with a rounded end: 4 blocks, 9 corners, 12
edges and one place with free quads on 8.8 % of the area.

### The file and the picture

`blocks.json` (`koflcraft.section-blocks`, version 1) is a file of its own
and not the block topology of the 3D block mesher
(`koflcraft.block-topology`): that format has hexahedral blocks with
eight vertices that meet face to face, so a T would need the blocks to be
split through, and it has no place for the wall layers, the free quads
and the reasons. The 2D file keeps the blocks as they are laid, with the
T corners, and names for every edge what lies across it. Whether the
editing (PL-23) works on this file or on a topology one cell thick is the
decision of that part.

The picture draws the edges of the blocks over the tinted cells (wall
layers, blocks, flagged blocks, free quads), the cells of a block as a
label where the block has room for it, a dot at every inner node with
three or five cells and a numbered marker in every place with free quads;
the lines below it give the counts and the reason of each place.

### What part 3a leaves open

- **The second layout and the pick** (PL-19): `alternatives` in the file
  is empty. The cross field of `mesh_algorithms::block::cross_field`
  takes one wall loop; it has to take holes before it can be measured
  against the centre lines on these outlines.
- **Editing** (PL-22, PL-23): the blocks change only with the sizes, the
  layers and the zones. The file is written, not read.
- **Exact only for the same settings, part and tool**: the mesh is made
  again from the settings, not from the file of the blocks.
- **The wall layers** are reported per boundary, not as blocks of their
  own; the centre lines themselves are not drawn.
- **Even counts**: the blocks are reported after the split, so every
  count is even.

## Step 2, part 3b: the cross field takes bodies in the flow

PL-19 asks for a rival of the blocks along the centre lines: the layout
of KoflCraft's cross field (`mesh_algorithms::block::cross_field`, built
for the sections of sweeps, `research/automatic-rough-blocking.md`),
extended to holes. This part extends the field and its singular points
and measures them on the six test outlines. It does not make a layout of
a section with holes yet: what was measured decides how that is done.

### Method for holes

Derived here on the method of the field for one wall (Bunin 2008; Viertel
& Osting 2019; Bethuel, Brezis & Hélein 1994, cited in the module); no
code was read.

- **Loops.** The outline is taken counter-clockwise and every hole
  clockwise, so the section lies to the left of every wall. The loops
  are laid end to end in one arc coordinate, and the mesh of the field
  is the constrained Delaunay triangulation of all of them with the
  triangles inside the holes left out.
- **Count.** The wall of the outline turns once, the wall of a hole once
  the other way. The indices of the singular points sum to
  4 (1 − holes) − Σm quarter turns (Poincaré–Hopf), m the quarter turns
  of the corners of all loops: a ring needs none, a square with a round
  hole four of index −1, a square with a square hole none.
- **The turn round a hole.** The cross angle θ is no single-valued
  function in a section with holes: along a loop round a hole it grows
  by a quarter turn times K = 4 + Σm of the hole's corners (4 for a
  smooth hole). θ is therefore written as
  θ = Σ (k_j/4) arg(x − a_j) + Σ (K_h/4) arg(x − c_h) + H: the singular
  points a_j, a fixed point c_h inside every hole (the centre of the
  largest triangle of the triangulation in it) and a harmonic H that is
  single-valued. Where c_h lies in its hole makes no difference: moving
  it changes the arg term by a function that is harmonic in the section
  and goes into H.
- **Quarter turns between the walls.** A cross is the same after a
  quarter turn, so the wall of each hole gives θ only up to a whole
  number n_h of quarter turns against the outline. With ω_h the harmonic
  measure of hole h (1 on it, 0 on the other walls) the field energy of
  H₀ + (π/2) Σ n_h ω_h is a quadratic form in the n_h. Its smallest
  value over the real numbers is rounded and single turns are added or
  taken away while that lowers the energy. The choice is made again
  after the singular points have moved, until it stays: with a large
  and a small body in a duct the choice for the places of the start
  ([2, −1]) is not the one for the refined places ([2, 0]). On a ring
  whose two walls start at the same angle the choice is two quarter
  turns: without it the field lies along both walls and is turned by
  45° half way between them.
- **Refinement.** As for one wall, with the pull of the fixed points
  c_h in the gradient at every singular point.

### Where the points sit beside a round body

For a round hole of radius r in a wide section the place follows in
closed form. A singular point of index k/4 at a keeps the field along
the circle when it has a mirror point of the same index at r²/ā and one
of the opposite index in the middle; with four points of index −¼ on the
diagonals at the distance d the middle carries 8 quarters (4 of the
hole's own turn and one for each point). The gradient of the regular
part vanishes at a point where

8/d − 3/(2d) − 2d/(d² − s²) − 2d/(d² + s²) = 0, s = r²/d,

which is (d/r)⁸ = 13/5: **d = 1.127 r**. The four points where five
blocks meet lie 0.13 radii off the wall of a round body. (On a disc the
same reckoning gives the 0.850 r of the O-grid, (3/11)^(1/8).)

Measured (`cargo run --release -p mesh-algorithms --example
mesh2d_cross_field -- theory`: a hole of radius 0.5 in a square of side
4):

| Wall points | Mesh size over the radius | Distance over the radius | Time |
|---:|---:|---|---:|
| 240 | 0.160 | 1.017 to 1.087 | 0.5 s |
| 480 | 0.080 | 1.107 to 1.113 | 8 s |
| 720 | 0.053 | 1.124 to 1.127 | 44 s |
| 960 | 0.040 | 1.126 to 1.126 | 81 s |

A mesh of the field coarser than 0.1 radii does not resolve the place:
the points stay where the mesh lets them, less than a mesh size off the
wall.

For a block layout this means: beside a body the corners of the field's
blocks lie closer to the wall than one cell of the mesh at twice the
size is wide. They are corners on the ring of the body, which is where
the blocks along the centre lines have theirs.

### Measured on the six outlines (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_cross_field`:
the field of the inside (what the wall layers leave, at twice the size,
with the corners the centre-line blocks get: `mesh2d::block_quads::inside`,
`mesh2d::field::of`) with 400 wall points, against the blocks along the
centre lines. "Fewest" is the fewest irregular nodes any quad mesh of
the outline has; the nodes and the time of the centre lines are those of
the whole mesh.

| Outline | Loops | Fewest | Centre lines: nodes | blocks | time | Field: points | within 3 mesh sizes of a wall | lines | time |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| channel | 6 | 20 | 22 | 75 | 267 ms | refused: index −10 found, −20 wanted | | | 0.4 s |
| cylinder in a duct | 2 | 4 | 4 | 24 | 15 ms | 4 | 4 | 20 | 3.8 s |
| backward step | 1 | 0 | 4 | 12 | 76 ms | refused: 0 found, −1 wanted | | | 0.1 s |
| airfoil | 2 | 2 | 11 | 18 | 159 ms | refused: 0 found, −4 wanted | | | 1.1 s |
| plate with holes | 10 | 36 | 32 | 100 | 110 ms | 36 | 36 | 180 | 0.8 s |
| three-element wing | 4 | 6 | 92 | 28 | 1,201 ms | refused: 0 found, −12 wanted | | | 1.1 s |

- **Cylinder in a duct**: the field gives the layout a hand blocking
  has: four nodes of five blocks on the diagonals of the ring, a line
  from each to the two walls and along the ring. Its four points are
  the four irregular nodes of the centre-line blocks.
- **Plate with holes**: all 36 points are found, but in the narrow gaps
  between the holes they are shared out unevenly (1 to 6 beside a hole)
  and their lines run side by side through the gaps. The centre lines
  are at home in such gaps.
- **Refused on four**: the start of the field does not find all points.
  The missing ones lie closer to a wall than the mesh of the field
  resolves: beside the rounding the wall layers leave at the corner of
  the step (its radius is the thickness of the layers), at the two ends
  of each vane of the channel (found: one point per end, needed: two),
  round the trailing edges of the airfoil and the wing. A finer mesh of
  the field is no way out: the field costs 0.1 to 4 s at 400 wall points
  already and 81 s at 960, against 15 to 1,200 ms for the whole mesh of
  blocks.

Outcome so far: **the centre lines stay the layout that is proposed.**
The field is not a layout yet. Its strength shows on the cylinder; its
points beside bodies are corners on their rings.

### What part 3b leaves open

- **Corners on the rings.** A singular point closer to a wall than a
  block is wide has to be taken on the wall as a corner of the field,
  as `Field::with_rounded` does for the rounded corner of a sweep
  section. Then the four refused outlines have a field: a vane of the
  channel gets two corners at each end and no point in the flow.
- **The layout**: `Field::layout` refuses a section with holes. Lines
  from the corners on the rings and the points left in the flow have to
  be joined into four-sided patches (lines side by side as one, as for
  one wall), with counts that fit round every ring.
- **The mesh and the pick**: the patches as blocks joined to the wall
  layers, measured cell by cell against the centre lines, and the key in
  `settings.json` that picks one (`alternatives` of `blocks.json`).
- **Time**: the field is 5 to 250 times slower than the whole block
  mesh; its mesh is even and does not get finer near bodies.

## Step 2, part 3c: tight roundings are corners of the field

Part 3b left four of the six outlines without a field: its singular
points lay closer to a wall than its mesh resolves. This part takes
those points onto the wall as corners before the field is laid, by the
shape of the wall alone.

### Method

Derived here. That the singular points of a layout may be moved onto
the boundary where that makes the layout simpler is the freedom Lyon,
Campen & Kobbelt 2021 use ("Quad layouts via constrained T-mesh
quantization"); the rule below is this module's own.

`mesh2d::field::sharpened` prepares every loop of the inside for a
field with the mesh size h (the length of all loops over the wall
points of the field):

- **Tight points.** At a point of the loop the wall turns by the angle
  t between its two edges. The point lies on a rounding the field does
  not resolve when the shorter edge over t, the radius the wall turns
  within, is less than three mesh sizes. Part 3b gives the reason for a
  limit of this kind: the singular point beside a rounding of radius r
  lies 0.13 r off it, and the start of the field loses it when the wall
  turns by 45° or more from one wall point of the field to the next.
- **Stretches.** Tight points side by side with an edge as short
  between them (shorter than three mesh sizes times the turn of one of
  the two), or less than a mesh size apart along the wall, are one
  stretch: the fan the wall layers leave round a corner of the part, the
  end of a vane, the fan round a trailing edge and the nose of an
  airfoil. Two roundings with a long straight edge between them stay
  two.
- **Corners.** A stretch that turns by Θ makes q = Θ / 90° quarter
  turns, rounded. It is replaced by the q corners of the polygon around
  it: the first side runs on along the wall before the stretch, the last
  along the wall after it, and the q − 1 sides between, each turned by
  Θ / q against the one before, touch the stretch. A fan of 90° becomes
  the corner where the layer tops of its two sides meet, a half-round
  end the two corners of a square end. A stretch that makes no quarter
  turn stays as it is.
- **Corners of the part** (a turn of more than 50° at one point, more
  than a sector of a fan) are corners as they are and never part of a
  stretch.
- **Small bodies.** A loop that is tight all the way round becomes the
  box around it, along its longer direction. A body may have as few as
  four wall points in the field (the outline needs eight).

The field then sees walls it resolves and corners that make whole
quarter turns, which is what it was built for.

### Measured on the six outlines (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_cross_field`,
400 wall points, against the blocks along the centre lines:

| Outline | Fewest | Centre lines: nodes | blocks | time | Field: corners with lines | points in the flow | lines | time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| channel | 20 | 22 | 75 | 0.27 s | 20 | 2 | 48 | 1.3 s |
| cylinder in a duct | 4 | 4 | 24 | 0.02 s | 0 | 4 | 20 | 3.4 s |
| backward step | 0 | 4 | 12 | 0.06 s | 1 | 0 | 2 | 0.1 s |
| airfoil | 2 | 11 | 18 | 0.16 s | 4 | 0 | 8 | 1.7 s |
| plate with holes | 36 | 32 | 100 | 0.11 s | 0 | 36 | 180 | 1.1 s |
| three-element wing | 6 | 92 | 28 | 1.1 s | 12 | 0 | 24 | 1.4 s |

Every outline has a field, and every line ends on a wall or at a point.

- **Backward step**: two lines from the corner of the step, one across
  the duct and one along it: the three blocks of a hand blocking.
- **Airfoil**: four corners on the ring, two at the trailing edge and
  two at the nose, and eight lines from them to the box: the H-grid
  round the ring of wall layers. No point in the flow.
- **Wing**: the same for each of the three elements. The slat and the
  flap are smaller than the mesh of the field and are taken as boxes.
  Lines of neighbouring elements run side by side to the far field.
- **Channel**: four corners on each vane; their lines run down the duct
  to the outlet side by side, twelve of them. One point of five blocks
  and one of three are left at the bend, each within three mesh sizes of
  the wall.
- **Cylinder and plate** are as in part 3b: their rings are wider than
  three mesh sizes in radius, so they stay round and the points beside
  them stay in the flow, 0.13 radii off the ring.

Outcome so far: the field now gives on the step, the airfoil and the
wing the lines a hand blocking has, which the centre lines do not
(their blocks follow the middle of the flow, not the corners of the
bodies). **The centre lines stay the layout that is proposed** until
the lines are blocks with cells that can be measured.

### What part 3c leaves open

- **Which roundings are tight depends on the mesh of the field.** With
  1,200 wall points the ends of the channel's vanes are resolved, stay
  round and get their points in the flow (20 in place of 2), in 155 s.
  The limit should follow the size of the cells at the wall, not the
  wall points of the field.
- **Points beside a resolved rounding** (the cylinder, the bend of the
  channel) are still in the flow, closer to the wall than a cell: they
  have to be moved onto the ring as corners after the field is laid, as
  `block::propose::field_corners` does for a sweep section.
- **A round body that is tight all the way round** gets a box along the
  axes, not along the field there.
- **The layout**: lines side by side (the wing, the outlet of the
  channel) have to be joined or ended on one another, and the faces of
  the lines made into four-sided patches (`Field::layout` refuses
  holes); then the blocks joined to the wall layers, the cells
  measured, and the pick.

## Step 2, part 3d: places with no room for a cell are corners on the wall

Requirements section 4h, PL-19 (second part), ALG-16. After part 3c
every test outline has a field, but beside a rounding the field
resolves its singular points still lie in the flow, closer to the wall
than a cell: 0.13 radii off the ring of the cylinder. A layout with a
block corner there would have a block with no room for a cell between
the corner and the wall. This part takes such places onto the wall
after the field is laid. No command changes, and it is still not a
layout.

### Method

The freedom is that of Lyon, Campen & Kobbelt 2021 ("Quad layouts via
constrained T-mesh quantization"): a singular point of a layout may be
moved, also onto the boundary, where that makes the layout simpler.
`block::propose::field_corners` does it for the section of a sweep
with one wall loop; the rule here is for the inside of a 2D part, with
bodies, wall layers and the cells of its mesh.

`mesh2d::field::without_room` picks the points of a field that go onto
a wall, and `mesh2d::field::of` lays the field again until none is
left:

- **Which points.** A point where five blocks meet (index −1) goes onto
  the wall nearest to it when it is closer than one cell or closer than
  two mesh sizes of the field. A cell is as long as the edge of the loop
  there, as the wall layers left it (the mesh at twice the size; the
  two cells it is split into are then as high as they are long at
  least). Two mesh sizes is the reach within which the field cannot tell
  a point from one on the wall (`block::propose::NEAR_WALL`); without
  it a coarse field moves two of the cylinder's four points and leaves
  two.
- **Where.** The point of the loop nearest to its place on the wall
  becomes a corner of the layout where the wall itself does not turn:
  three blocks meet the wall there, each with a third of the half turn
  (`Hole.rounded` and the `rounded` corners of the outline, a quarter
  turn less). The closest points go first. A point whose corner would
  lie within its reach of another corner of the loop, one of the part
  or one put there for a closer point, stays in the flow.
- **Points where three blocks meet stay in the flow.** On a wall that
  does not turn, the one block at such a corner would have a corner of
  a half turn: a cell with a straight angle. Where the wall turns
  within a few cells, part 3c has made the corner already.
- **The field is laid again from the points that stay**
  (`block::cross_field::Field::with_points`: the same mesh, walls and
  refinement, without the start), as often as a point is left without
  room. A new start is not as good: on the plate with holes with 350
  wall points, 35 of the 36 places go onto the rings at once, and a
  start with those 35 corners on the walls no longer finds the point
  that stays, so the field is refused. Laid again from its points, the
  last place comes within reach and goes in a second round.

### Measured on the six outlines (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_cross_field`,
400 wall points, against the blocks along the centre lines:

| Outline | Fewest | Centre lines: nodes | blocks | time | Field: corners with lines | points in the flow | lines | time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| channel | 20 | 22 | 75 | 0.27 s | 21 | 1 | 45 | 1.1 s |
| cylinder in a duct | 4 | 4 | 24 | 0.02 s | 4 | 0 | 8 | 3.2 s |
| backward step | 0 | 4 | 12 | 0.06 s | 1 | 0 | 2 | 0.1 s |
| airfoil | 2 | 11 | 18 | 0.16 s | 4 | 0 | 8 | 1.3 s |
| plate with holes | 36 | 32 | 100 | 0.11 s | 36 | 0 | 72 | 0.7 s |
| three-element wing | 6 | 92 | 28 | 1.1 s | 12 | 0 | 24 | 1.3 s |

- **Cylinder**: four corners on the ring, two lines from each to the
  walls of the duct, no point in the flow: the hand blocking round a
  ring of wall layers, which is the O-grid.
- **Plate with holes**: all 36 places are corners on the rings of the
  holes (at once with 400 wall points, in two rounds with 350); 72
  lines in place of 180.
- **Channel**: the place of five blocks at the bend is a corner on the
  inner wall; the point of three blocks stays in the flow beside the
  last vane.
- Step, airfoil and wing are as in part 3c.

The places where the blocks of the field do not meet four at a time
(corners with lines and points) are 22, 4, 1, 4, 36 and 12, against 22,
4, 4, 11, 32 and 92 irregular nodes of the blocks along the centre
lines. With 160 wall points the cylinder, the airfoil and the wing
come out the same and the channel keeps its two points; the plate
needs 300 or more (its field is refused with 160 and 240) and comes
out the same with 300, 350 and 400.

Outcome so far: on every outline but the plate the field now has no
more irregular places than the centre lines, and far fewer on the
airfoil and the wing. **The centre lines stay the layout that is
proposed** until the lines are blocks with cells that can be measured.

### What part 3d leaves open

- **A point where three blocks meet close to a wall** stays in the
  flow (the channel). It needs a rule of its own when the blocks are
  made: moved off the wall by a cell, or its thin block joined to the
  one beside it.
- **The corner is a point of the loop**, up to half a cell from the
  place the field has for it.
- **The refinement is a Newton iteration to the nearest balance of the
  points, not a descent.** From places pushed 5 % off, the points
  beside a hole fall onto its wall on a coarse mesh; from 25 % off
  they end half way to the corners of the square. A field is therefore
  laid again only from the places it has, and the places it starts
  from are those of its own start.
- **The mesh of the field** is even: the plate with its narrow gaps
  needs 300 wall points, and which roundings are tight (part 3c) still
  follows it.
- **The layout**, as before: lines side by side joined or ended on one
  another, four-sided patches, blocks joined to the wall layers, the
  cells measured, the pick.

## Step 2, part 3e: the lines of the field close into four-sided patches

Requirements section 4h, PL-19 (second part), ALG-16. After part 3d
the field of every test outline has its corners and points and the
lines that leave them, but the lines are no layout: traced to the wall,
every line crosses every line of the other direction it meets, and
where two corners almost face each other two lines run side by side.
The faces between them are far more than a blocking needs, and many
are thinner than a cell. This part makes the lines and the walls one
graph whose faces have four corners (`mesh2d::patches`). No command
changes, and the patches have no cells yet: counts that fit round
every patch, the blocks on the wall layers and the measurement cell
by cell against the centre lines are the next parts.

### Method

Two rules, both from the literature on quad layouts, and a graph.

1. **A line that passes a corner or a singular point within half a
   cell ends there** (`Options::reach`). Between it and the line that
   leaves that place the other way, a block would have no room for a
   cell; the line stands for that one, which is left out. This is the
   freedom of Lyon, Campen & Kobbelt 2021: two singular places of a
   layout that almost face each other may be put face to face, which
   their T-mesh has as an edge of length zero. A cell is that of the
   mesh the blocks are laid in (twice the size asked, from the size
   field of the part), and the reach is never less than the two mesh
   sizes within which the field cannot tell two places apart
   (`block::propose::NEAR_WALL`). Three conditions keep the rule from
   joining what does not belong together:
   - the place is no further off the line than a third of the way the
     line has come (`Options::bend`): the line is bent to its new end
     over its whole length, by 18° at most;
   - the place has a line that runs back beside the passing line all
     the way to where that one starts, never further from it than twice
     the reach. A line that only starts beside it and then turns away
     (round a singular point between the two) is no partner: on the
     channel that mistake left two faces without four corners;
   - where several lines pass places, the closest pass goes first, and
     a line that already stands for another is not left out for a
     third.
2. **A line stops where it meets a line that was there first**, all
   lines growing from their places at the same speed: the motorcycle
   graph of Eppstein, Goodrich, Kim & Tamstorf 2008, which Campen,
   Bommes & Kobbelt 2015 use as the T-mesh of a field. The line that
   was there first runs on. A line that stands for two (rule 1) grows
   from both its ends; where it would be the later one, both lines run
   on and cross, since each of its two halves stops there from its own
   side.

What is left is a planar graph: the singular points, the corners of
the walls, the ends of lines on walls, the nodes where a line stopped
and the crossings; its edges are the pieces of the lines and of the
walls between them. The faces are walked with the section on the left;
the faces beyond the outline and inside the bodies are left out. A
face has a corner at every node on its way round but one kind: the
node where another line stopped on the far side of the line the face
runs along (a T: that node lies on a side of the face). A face of four
corners is a **patch**. In a field every face without a singular
point inside has four corners, so every face of a field traced without
fault is a patch; a face that is none is listed, not hidden
(`Patches::odd`).

The lines are traced without the catching the trace of the section
layout has (`cross_field::Catch`, part of `Field::separatrices_with`):
that trace ends a line at any sharp corner it comes within one mesh
size of and at a singular point within two, which is rule 1 without
its conditions, and it ended a line whose first step left the section
at its own corner. With it the channel had six faces that are no
patches. The section layout of the sweeps keeps its catching
(`Field::separatrices` is unchanged).

Refused in words: a field without a line (a ring: one block would go
all the way round), a line that does not end, a loop that no line or
only one line reaches (the patch round it would have that line on two
of its sides, the C-grid, which is not built), a body that no line
links to the rest.

Sources (papers only, no code read): D. Eppstein, M. T. Goodrich,
E. Kim, R. Tamstorf, "Motorcycle graphs: canonical quad mesh
partitioning", Computer Graphics Forum 27(5), 2008; M. Campen,
D. Bommes, L. Kobbelt, "Quantized global parametrization", ACM Trans.
Graph. 34(6), 2015; M. Lyon, M. Campen, L. Kobbelt, "Quad layouts via
constrained T-mesh quantization", Computer Graphics Forum 40(2), 2021;
and for the classical side, the partition by all lines traced to the
wall: N. Kowalski, F. Ledoux, P. Frey, "A PDE based approach to
multidomain partitioning and quadrilateral meshing", Proc. 21st
International Meshing Roundtable, 2012; H. J. Fogg, C. G. Armstrong,
T. T. Robinson, "Automatic generation of multiblock decompositions of
surfaces", Int. J. Numer. Meth. Engng 101(13), 2015; R. Viertel,
B. Osting, M. Staten, "Coarse quad layouts through robust
simplification of cross field separatrix partitions", 2019 (arXiv
1905.09097), who make that partition coarser afterwards.

### Measured against the classical layout (ALG-16)

The classical layout from a cross field is the partition by all its
lines, each traced until it ends on a wall or at a singular point
(Kowalski, Ledoux & Frey 2012 and Fogg, Armstrong & Robinson 2015 block
a section that way; Viertel, Osting & Staten 2019 make it coarser
afterwards). `patches::Options { stop: false, bend: 0.0, .. }` gives
it, and each rule alone can be switched on.
`cargo run --release -p mesh-algorithms --example mesh2d_cross_field`,
400 wall points; faces, with those thinner than half a cell of the
mesh there in brackets:

| Outline | All lines to the wall | Rule 1 alone (a line ends at a place it passes) | Rule 2 alone (a line stops on the first) | Both rules |
|---|---:|---:|---:|---:|
| channel | 117 (44) | 98 (24) | 40 (0) | 40 (0) |
| cylinder in a duct | 8 (0) | 8 (0) | 8 (0) | 8 (0) |
| backward step | 3 (0) | 3 (0) | 3 (0) | 3 (0) |
| airfoil | 8 (2) | 8 (2) | 8 (2) | 8 (2) |
| plate with holes | 124 (43) | 75 (7) | 64 (4) | 56 (0) |
| three-element wing | 23 (11) | 14 (8) | 10 (4) | 10 (4) |

With all lines to the wall every face of the five first outlines has
four corners, as the theory says, but more than a third of the faces
of the channel and the plate are slivers. Stopping a line on the first
one it meets takes them away where lines of the two directions cross
(the channel); ending a line at a place it passes takes them away
where two lines run side by side (between the holes of the plate).
The plate needs both.

What the two rules give, with the blocks along the centre lines beside
it (inside the wall layers, from part 3d):

| Outline | Centre lines: blocks | irregular nodes | Lines of the field | kept | ended at a place | stopped on a line | Patches | Faces that are none | Nodes on sides | Thin patches | Least corner | Widest corner | Time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| channel | 75 | 22 | 45 | 43 | 2 | 12 | 40 | 0 | 12 | 0 | 62° | 160° | 7 ms |
| cylinder in a duct | 24 | 4 | 8 | 8 | 0 | 0 | 8 | 0 | 0 | 0 | 64° | 90° | 1 ms |
| backward step | 12 | 4 | 2 | 2 | 0 | 0 | 3 | 0 | 0 | 0 | 90° | 90° | 1 ms |
| airfoil | 18 | 11 | 8 | 8 | 0 | 0 | 8 | 0 | 0 | 2 | 85° | 90° | 2 ms |
| plate with holes | 100 | 32 | 72 | 64 | 8 | 16 | 56 | 0 | 16 | 0 | 54° | 115° | 6 ms |
| three-element wing | 28 | 92 | 24 | 23 | 1 | 3 | 8 | 2 | 3 | 4 | 81° | 100° | 6 ms |

- **Five of the six outlines close into patches** that cover the
  section exactly once (the areas of the patches add up to the area
  inside the loops within 1e-9, every piece of a line has a patch on
  either side). The patches are about half as many as the blocks along
  the centre lines: 40 against 75 on the channel, 8 against 24 round
  the cylinder, 3 against 12 on the step, 8 against 18 round the
  airfoil, 56 against 100 on the plate.
- **Cylinder**: the blocking drawn by hand: four patches on the ring,
  four in the corners of the duct, no node on a side.
- **Channel**: the lines from the ends of the vanes stop on one
  another, 12 nodes on sides. Two lines are ended at the point where
  three blocks meet, beside the last vane; its three patches then have
  corners of 73°, 127° and 160° there in place of three of 120°. The
  point keeps the place the field gave it; the cells will show whether
  the smoothing of the nodes evens that out.
- **Plate**: corners of 54° to 60° are those of three patches at a
  corner put on the ring of a hole (a third of a half turn each).
- **Airfoil**: the two thin patches are the strip behind the trailing
  edge, as wide as the blunt end of its wall layers.
- **Wing**: not a layout. The mesh of the field is even, a mesh size
  is a tenth of the chord with 400 wall points, and the gaps between
  the elements are narrower: lines end across a gap after one step and
  two faces are left without four corners.

Outcome: the two rules are kept, and the partition by all lines is not
built as a layout (the switch stays for the benchmark). **The centre
lines stay the layout that is proposed** until the patches have cells
that can be measured.

### What part 3e leaves open

- **Counts of cells that fit round every patch**: a whole number of
  cells on every edge, the same on the two sides of a patch that face
  each other, with the nodes on the sides (the quantization of the
  T-mesh, Campen 2015 and Lyon 2021). A strip thinner than a cell that
  no rule took away, as behind the airfoil, gets one row of flat cells
  or no row at all, which joins its two lines.
- **The patches lie on the walls of the field**, where a rounding the
  field does not resolve is a polygon corner and a small body a box.
  As blocks they have to go back onto the loops the wall layers left,
  and be joined to the layers with what the centre-line blocks use.
- **The place of a point that lines were ended at** is the field's;
  with two lines bent to it the corners there are uneven (the channel).
- **A point where three blocks meet close to a wall** (part 3d) has
  three patches now; whether the one at the wall has room for cells
  is measured with the cells.
- **The wing** needs a field mesh that is finer in the gaps than in
  the far field; so does the rule for tight roundings (part 3c).
- **The line a line is ended for** must run back beside it within
  twice the reach all the way; where two lines run side by side for
  long and further apart, both stay and the strip between them is a
  row of patches.
- **Not tested by a part**: the refusal of a body no line links to
  the rest (tested on a graph made by hand), and of a loop that no
  line or a single line reaches. By the index of the field a loop gets
  lines from its own corners or from the points beside it, so no part
  was found that has such a loop.
- The measurement cell by cell against the centre lines, the pick
  (`mesh2d.layout`, `alternatives` in `blocks.json`, the picture), the
  guide and a recipe: the next parts.

## Step 2, part 3f: the patches get cells that fit

Requirements section 4h, PL-19 (second part), ALG-16. The patches of
part 3e are a T-mesh: a line that stopped on another leaves a node on a
side of the patch beyond. A grid of quads needs a whole number of
cells on every edge and, round every patch, the same number on the two
sides that face each other. This part finds such counts and lays a
grid in every patch (`mesh2d::patch_grid`), so that the two layouts
can be measured cell by cell for the first time, on the inside alone.
No command changes: the grid lies on the walls of the field, not yet
on the loops of the wall layers.

### Method

Counts chosen edge by edge do not fit: on a staircase with cells of
0.75, an edge of length 2 asks for 3 cells and the two edges of length
1 that face it for 1 each. The counts that fit are found on strips,
the idea of the quantization of Campen, Bommes & Kobbelt 2015:

- **Strips.** With every line traced on to the wall (the classical
  layout of part 3e, `patches::Options::stop` off), the lines cut the
  section into faces without a node on a side, and the faces line up
  in strips: from a face through the side that faces the one it was
  entered by, until a wall. Any whole number of cells across each
  strip, none included, fits everywhere. An edge of the patches is
  made of the pieces all lines cut it into (found by their span along
  the line or the wall) and has the sum of the cells of their strips.
- **What a strip gets.** Each piece asks for its length in cells of
  the mesh there (the size field at twice the size asked, as for the
  centre-line blocks). A strip gets the mean of what its pieces ask,
  rounded; one that asks for less than half a cell gets none, and the
  lines on its two sides then lie in one line of the grid. With
  `Options::finest` the piece that asks for the most decides.
- **No edge without a cell.** An edge of the patches whose strips all
  got none gets one cell, through the strip of it that asks for the
  most (so the counts still fit).
- **The grid.** The nodes on an edge cut it into pieces that each ask
  for the same number of cells, closer together where the cells asked
  for are small. The nodes inside a patch are laid between its four
  sides by transfinite interpolation (Gordon & Hall 1973). The nodes
  on walls stay; the others are smoothed like those of the centre-line
  blocks (`Grid::smooth`).

Not built from Lyon, Campen & Kobbelt 2021: the counts as one
optimisation over all strips with the cells of every patch as its
cost. Here every strip is rounded by itself, which is exact for the
sum of squares of what the pieces of a strip ask against what they
get, and takes no solver.

### Measured against the centre lines, cell by cell (ALG-16)

`cargo run --release -p mesh-algorithms --example mesh2d_patch_grid`,
400 wall points of the field. Both layouts fill the same inside with
the same size field, before the join to the wall layers and before the
cells are split; both are smoothed with the same 300 steps. Least and
mean are scaled Jacobians; the last column is the side of a cell (the
root of its area) over the size asked where it lies.

| Outline | Layout | Cells | Least, raw | Least, smoothed | Below 0.4 | Mean | Inner irregular nodes | Cell over size asked: least, mean, most |
|---|---|---:|---:|---:|---:|---:|---:|---|
| channel | centre lines | 1,356 | 0.213 | 0.599 | 0 | 0.957 | 22 | 0.33, 0.68, 1.17 |
| | patches | 722 | 0.284 | 0.763 | 0 | 0.929 | 1 | 0.35, 0.86, 2.28 |
| cylinder in a duct | centre lines | 149 | 0.882 | 0.883 | 0 | 0.985 | 4 | 0.76, 0.96, 1.08 |
| | patches | 178 | 0.864 | 0.840 | 0 | 0.990 | 0 | 0.78, 0.88, 1.22 |
| backward step | centre lines | 429 | 0.371 | 0.683 | 0 | 0.977 | 1 | 0.50, 0.71, 1.39 |
| | patches | 341 | 0.555 | 0.621 | 0 | 0.968 | 0 | 0.60, 0.78, 1.74 |
| airfoil | centre lines | 870 | 0.736 | 0.610 | 0 | 0.954 | 4 | 0.37, 0.65, 1.24 |
| | patches | 614 | 0.332 | 0.507 | 0 | 0.860 | 0 | 0.21, 0.73, 2.06 |
| plate with holes | centre lines | 699 | 0.726 | 0.738 | 0 | 0.966 | 28 | 0.51, 0.75, 1.13 |
| | patches | 738 | 0.052 | 0.307 | 14 | 0.860 | 0 | 0.39, 0.72, 1.31 |
| three-element wing | centre lines | 1,728 | folded | folded | 116 | 0.852 | 30 | 0.02, 0.53, 1.43 |
| | patches | no layout | | | | | | |

The patches have 33, 8, 4, 8 and 48 strips; no strip and no edge is
left without a cell on these outlines, and the counts and the grid
take 1 to 13 ms. An irregular node of the patches on a wall (a corner
put there for a place of five blocks) is a boundary node and not
counted; the centre lines have theirs inside.

- **Channel**: the patches are the better blocking: half the cells, a
  worst cell of 0.76 against 0.60, one inner irregular node against 22.
- **Cylinder and step**: about the same.
- **Airfoil**: the centre lines are better (0.61 against 0.51, mean
  0.95 against 0.86). The patches are an H-grid of 8 patches round the
  ring; the size field grows away from the airfoil, so the two sides
  of a patch that face each other ask for different spacings and the
  cells between them shear.
- **Plate**: the centre lines are clearly better (0.74 against 0.31
  with 14 cells below 0.4). In the narrow gaps between a hole and the
  outline the lines from the corners on the rings run along the wall,
  and the patches between such a line and the wall are long crescents.
- **The sizes asked** are met on the mean by both (0.65 to 0.96 of the
  size asked). The centre lines are nowhere coarser than 1.4 times the
  size asked, since the finer wall of a block decides. The patches are
  up to 2.3 times coarser in places: a strip runs through the whole
  part with one count.

Two choices measured on the way:

| Outline | Even spacing on an edge: least smoothed, most cell over size | Spacing by the sizes asked (kept) | The finest place decides: cells, least smoothed, most cell over size |
|---|---|---|---|
| channel | 0.642, 2.45 | 0.763, 2.28 | 2,694, 0.497, 1.21 |
| cylinder in a duct | 0.845, 1.28 | 0.840, 1.22 | 200, 0.846, 1.11 |
| backward step | 0.923, 2.97 | 0.621, 1.74 | 510, 0.609, 1.47 |
| airfoil | 0.489, 2.10 | 0.507, 2.06 | 1,524, 0.447, 1.48 |
| plate with holes | 0.261, 1.23 | 0.307, 1.31 | 1,285, folded, 1.01 |

Spacing by the sizes asked is kept: better or equal on four outlines
after smoothing, and the cells follow the sizes along every edge. Only
the step is better with even spacing (all its cells are rectangles
then). The finest place as the count of a strip meets the sizes like
the centre lines do, with two to four times the cells and a folded
plate; the mean is kept, `finest` stays as a switch for the benchmark.

Outcome: neither layout is better on every part, which is what PL-19
expects (the better one proposed, the other kept as the alternative).
The patches win on the channel, the centre lines on the plate and the
airfoil. **The centre lines stay the layout that is proposed** until
the patches are blocks on the wall layers and the whole meshes can be
compared.

### What part 3f leaves open

- **The patches on the loops of the wall layers**: the grid lies on
  the walls of the field (a tight rounding as a polygon corner, a
  small body as a box; a bent wall is cut from node to node, 1 % of
  the area on the plate). The wall nodes have to go onto the loops and
  the grid be joined to the layers, split and checked like the
  centre-line blocks.
- **Cells coarser than asked**: a strip has one count from wall to
  wall. A split of a strip where it runs from fine to coarse needs
  two irregular nodes; not built.
- **Opposite sides with different spacings** shear the cells of a
  patch (the airfoil); a spacing shared by the two sides, or a
  smoothing that keeps the grid lines along the field, would help.
- **Crescents between a line and the wall it runs along** (the plate):
  such a line should end on the wall or be left out.
- **A strip without a cell between two nodes on one side**: the edge
  between them gets a cell; letting the two nodes fall together was
  not needed on the test outlines and is not built.
- The wing, the pick, the guide and a recipe as in part 3e.

## Step 2, part 3g: the patches are blocks on the wall layers

Requirements section 4h, PL-19 (second part), PL-17 and PL-21 (the
same join and the same checks as for the blocks along the centre
lines), ALG-16. The patches of part 3f lie on the walls of the field.
This part puts their wall nodes on the loops the wall layers left and
sends them through the machinery of the centre-line blocks, so that a
part is meshed as a whole from the patches of its cross field
(`mesh2d::block_quads::mesh_from_patches`) and the two layouts are
measured as whole meshes. No command changes yet: the pick is the next
step.

### Method

**Onto the loops** (`mesh2d::patch_grid::lay_on`, `Walls`). The field
is laid on a copy of the loops: a tight rounding is a polygon corner
there, a small body a box, and the walls are sampled anew with 400
points (parts 3b and 3c). Every node of the patches on a wall goes to
the point of its loop nearest to it; a corner of the field at a
rounding lands in the middle of the rounding. An edge of the patches
on a wall then follows the loop between its two nodes, and a line that
ends on a wall is moved with its end, by the full move at that end and
by nothing at its other end. The loops must be those the field
follows: a loop too many or too few, nodes that are not in the order
of their loop, or two nodes on one point are refused in words.

**Nodes where the layers need them.** The join to the wall layers
(part 2b) needs a node of the blocks at every corner of a loop and at
the points the layer builder pins: the two ends of the top of a fan
and the ends of a chain of layers (`Inside::pinned`, new). An edge on
a wall is cut at such points into pieces, and its cells are dealt out
to the pieces, one at least to each and the next always to the piece
whose cells are the longest for what they ask. So the cell over half
the top of a fan is as short as that half, and its neighbours across
the patch widen to the size asked: no thin strip through the part, as
a count per piece would give. An edge with fewer cells than pieces
gets a cell more through one of its strips, so the counts still fit
round every patch.

**The same machinery.** `block_quads::blocked` takes its blocks from
the centre lines or from the patches (`Source`); a patch is a stretch
of one block (`Part::Patch`, `Pattern::Patch`). Everything after that
is shared: blocks laid folded are untangled, the columns of the layers
are set under the wall nodes, the cells are split and smoothed, every
cell is checked, a patch with a cell below the limit is taken out and
its place filled with free quads, and the report lists the blocks as
they lie in the mesh.

### Measured on the six outlines (ALG-16)

The patches on the loops, before the join
(`--example mesh2d_patch_grid`, second table):

| Outline | Points that must have a node | Cells | Cells added for them | Farthest node moved, in cells | Least, raw and smoothed | Below 0.4 |
|---|---:|---:|---:|---:|---|---:|
| channel | 4 | 722 | 0 | 1.24 | 0.258, 0.642 | 0 |
| cylinder in a duct | 4 | 178 | 0 | 0.00 | 0.861, 0.840 | 0 |
| backward step | 8 | 341 | 0 | 0.57 | 0.482, 0.621 | 0 |
| airfoil | 10 | 638 | 2 | 1.17 | 0.305, 0.370 | 2 |
| plate with holes | 4 | 738 | 0 | 0.04 | 0.016, 0.313 | 18 |

The farthest move is a corner of the field at a rounding that the
cells resolve but the field's mesh does not: more than a cell on the
channel and the airfoil, and the worst cell of the channel drops from
0.76 to 0.64 before the join.

The whole meshes (`--example mesh2d_block_quads`, the wall layers are
the same in all three):

| Outline | Inside | Quads | Least | Mean | Flagged (0.2 to 0.4) | Irregular nodes | Blocks | Free quads | Time |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| channel | centre lines | 10,000 | 0.537 | 0.976 | 0 | 22 | 75 | none | 0.26 s |
| | patches | 6,824 | 0.676 | 0.964 | 0 | 22 | 40 | none | 1.2 s |
| | free quads | 7,871 | 0.591 | 0.970 | 0 | 203 | | | 0.12 s |
| cylinder in a duct | centre lines | 1,412 | 0.891 | 0.993 | 0 | 4 | 24 | none | 0.01 s |
| | patches | 1,544 | 0.801 | 0.993 | 0 | 4 | 8 | none | 3.1 s |
| | free quads | 1,568 | 0.642 | 0.971 | 0 | 33 | | | 0.02 s |
| backward step | centre lines | 3,266 | 0.575 | 0.981 | 0 | 4 | 12 | none | 0.06 s |
| | patches | 2,690 | 0.557 | 0.975 | 0 | 4 | 3 | none | 0.13 s |
| | free quads | 2,584 | 0.628 | 0.976 | 0 | 57 | | | 0.03 s |
| airfoil | centre lines | 5,678 | 0.436 | 0.967 | 0 | 11 | 18 | none | 0.16 s |
| | patches | 3,833 | 0.317 | 0.869 | 5 | 13 | 8 | none | 1.3 s |
| | free quads | 4,620 | 0.540 | 0.963 | 0 | 166 | | | 0.08 s |
| plate with holes | centre lines | 13,132 | 0.634 | 0.974 | 0 | 32 | 100 | none | 0.11 s |
| | patches | 12,488 | 0.325 | 0.949 | 53 | 40 | 56 | none | 0.88 s |
| | free quads | 12,893 | 0.578 | 0.961 | 0 | 197 | | | 0.06 s |
| three-element wing | centre lines | 11,401 | 0.415 | 0.944 | 0 | 92 | 28 | 2 places, 0.8 % | 1.2 s |
| | patches | no layout | | | | | | | |
| | free quads | 8,176 | 0.540 | 0.961 | 0 | 280 | | | 0.14 s |

All five meshes from patches are valid, of quads only, with every
patch kept: the join found a node wherever the layers need one, and no
cell fell below the limit of 0.2, so no place got free quads. The
irregular nodes are counted in the whole mesh here, the ones on the
tops of the layers included, which is why the channel has 22 with both
layouts.

Over the largest cell size (0.5, 0.71, 1.41, 2 and 3 times the one of
the tests; quads and least):

| Outline | Centre lines | Patches |
|---|---|---|
| channel | 14,856 to 7,369; 0.51 to 0.62; a place with free quads at 3 times | 10,832 to 4,940; 0.56 to 0.68; none |
| cylinder in a duct | 4,144 to 1,016; 0.79 to 0.92 | 3,488 to 908; 0.78 to 0.84 |
| backward step | 6,488 to 2,165; 0.56 to 0.66 | 5,901 to 1,598; 0.51 to 0.61 |
| airfoil | 8,162 to 4,927; 0.54 | 6,565 to 3,017; 0.28 to 0.35, 3 to 35 cells flagged |
| plate with holes | 15,880 to 13,132; 0.48 to 0.63 | 12,812 to 12,488; 0.33 to 0.36, 8 to 53 cells flagged |

Every one of these 25 meshes from patches is valid with every patch
kept.

- **Channel**: the patches are the better mesh at every size: a third
  fewer cells (6,824 against 10,000), a better worst cell (0.68
  against 0.54), 40 blocks against 75. The mean is a little lower
  (0.964 against 0.976): in the long leg the grid lines across lean.
  Read from the picture and not measured: the nodes on the two walls
  of the leg are spread by the sizes asked on each wall by itself.
- **Cylinder and step**: the same quality within 0.1, with a third of
  the blocks (the cylinder has the 8 of a blocking drawn by hand).
- **Airfoil and plate**: valid, but the centre lines are clearly
  better (0.44 against 0.32, 0.63 against 0.33), for the reasons found
  in part 3f: sheared cells behind the trailing edge, crescents
  between a hole and the outline.
- **Time**: the field costs 0.1 to 3 s, the centre lines 0.01 to 0.3 s
  for the whole mesh. The patches themselves, their cells and the move
  onto the loops are 1 to 13 ms of that.

Outcome: the patches are a second layout that meshes a part from the
wall to the wall, with the same guarantees as the first (every cell
checked, free quads where a block fails). Neither layout wins
everywhere: by the order of PL-20 (cell quality first, then blocks and
irregular nodes) the patches would be proposed on the channel and the
centre lines on the airfoil, the plate and the wing, with the cylinder
and the step close. **The centre lines stay the layout that is
proposed** until the pick is built: the proposal has to lay both and
name the better one.

### What part 3g leaves open

- **The pick** (PL-19, PL-22): the key `mesh2d.layout`, the second
  layout in `blocks.json` (`alternatives`) and in the picture, the
  rule that names the better one, the guide and a recipe.
- **Grid lines that lean** between two walls with different spacings
  (the leg of the channel, the airfoil): the nodes of an edge are
  spread edge by edge. Spreading them strip by strip, the same shares
  on every piece of a strip, would keep the lines across a strip
  straight.
- **A patch that fails**: on none of the 30 meshes a patch fell below
  the limit or could not be joined, so free quads in place of a patch
  were made on no part. The code is the one of the centre-line blocks;
  what is new and has not run is the point that names the place (the
  middle of the patch).
- **The time of the field** (up to 3 s on the cylinder) against 10 ms
  for the centre lines.
- The crescents of the plate, the sheared cells of the airfoil, the
  cells coarser than asked and the wing, as in part 3f.

## Step 2, part 3h: an edge has a node where a line of the field crosses it

Requirements section 4h, PL-19 (second part), ALG-16. Part 3g left
grid lines that lean: the nodes of an edge of the patches were spread
along the whole edge by the sizes asked, each edge by itself, so the
nodes on the two sides of a patch did not face each other. This part changes
where the nodes of an edge lie, and nothing else: the counts, the
patches, the join to the wall layers and the checks are those of
parts 3f and 3g. No command changes.

### Method

The counts of part 3f come from the strips of all lines traced to the
wall: an edge of the patches is made of the pieces between the lines
that cross it, and each piece has the whole number of cells of its
strip. In the quantization of Campen, Bommes and Kobbelt (2015) that
is the whole length of an arc of the T-mesh, and the ends of an arc
are points of the grid. Part 3g kept the counts and gave the ends up.

Now an edge has a **node where a line of the field crosses it**
between two strips that have cells: each piece takes its own length of
the edge, and inside a piece the nodes cut it into parts that ask for
the same number of cells, as before along the whole edge. A piece
whose strip has no cell gives its length to the others. The two sides
of a patch are crossed by the same lines, so their nodes face each
other there.

On a wall the points that must have a node (part 3g) are met after
that: the node nearest to such a point is moved onto it, and the nodes
between two that were moved keep their shares of the way between them
(`at_shares`). Before, the cells of the edge were dealt out to the
pieces between such points.

### Measured against the spacing along the whole edge (ALG-16)

The classical choice is the one of part 3g: the nodes of an edge by
the sizes asked along it, as a block mesher spaces an edge. Six
variants were run on the whole meshes of the five outlines that have
a layout (`--example mesh2d_block_quads`, the cell size as the
outlines ask; worst cell, mean, cells between the limits 0.2 and 0.4):

| Outline | part 3g: along the whole edge | **kept: a node at each line** | one spacing for a whole strip | evened with the pieces across, weight 0.5 |
|---|---|---|---|---|
| channel | 0.676, 0.964, 0 | **0.648, 0.978, 0** | 0.604, 0.983, 0 | 0.647, 0.978, 0 |
| cylinder in a duct | 0.801, 0.993, 0 | **0.802, 0.993, 0** | 0.819, 0.992, 0 | 0.811, 0.993, 0 |
| backward step | 0.557, 0.975, 0 | **0.563, 0.977, 0** | 0.663, 0.991, 0 | 0.619, 0.988, 0 |
| airfoil | 0.317, 0.869, 5 | **0.309, 0.875, 5** | 0.211, 0.985, 3 | 0.211, 0.962, 3 |
| plate with holes | 0.325, 0.949, 53 | **0.533, 0.963, 0** | 0.271, 0.942, 212 | 0.514, 0.955, 0 |

- **Kept.** The plate has no cell below 0.4 left (53 before) and its
  worst cell rises from 0.33 to 0.53; the centre lines have 0.63
  there. Every mean rises or stays. The worst cells of the channel
  and the airfoil fall by 0.03 and 0.01: the smoothing of the airfoil
  does not converge in its 300 steps, and its worst cell moved by as
  much between two runs that differ in the last digit of a share. At
  the five other cell sizes (0.5 to 3 times) all 30 meshes are valid
  with every patch kept and no free quads: channel 0.58 to 0.68,
  cylinder 0.77 to 0.84, step 0.51 to 0.68, airfoil 0.26 to 0.35 with
  3 to 26 cells between the limits, plate 0.53 to 0.54 with none.
- **One spacing for a whole strip** (the mean of what its pieces ask,
  so that the lines of the grid cross a strip at the same shares on
  every one of its sides) makes the lines across the leg of the
  channel straight, and it gives the best means: the airfoil 0.99 against
  0.88. It was not kept: a strip is long, and its pieces lie at
  places that ask for different gradings, which one spacing cannot
  follow. The plate has 212 cells below 0.4, and three cells behind
  the trailing edge of the airfoil fall to 0.21 at every cell size.
- **Evened with the pieces across** (each piece takes its own shares
  and, with a weight, those of the pieces on the far sides of its two
  faces, until that settles): weight 0.5 keeps the plate (no cell
  below 0.4) and lifts the step and the mean of the airfoil, but the
  three cells of the airfoil fall to 0.21 again. With weights of 2, 8
  and 32 the plate has 65, 186 and 206 cells below 0.4. Not kept as
  long as the three cells are not understood.
- **Thin strips are not the cause.** With one spacing for a strip and
  the cells of a piece held within 1, 1.5 and 3 times the even cell
  of its edge, the plate stays at 184 to 265 cells below 0.4 and the
  worst cell of the channel is 0.53, 0.57 and 0.60: the wider the
  bound, the better.

Before the join, on the loops (`--example mesh2d_patch_grid`, worst
cell after smoothing, cells below 0.4, mean; in brackets part 3g):
channel 0.65, 0, 0.96 (0.64, 0, 0.92); cylinder 0.84, 0, 0.99 (the
same); step 0.63, 0, 0.97 (0.62, 0, 0.96); airfoil 0.36, 2, 0.83
(0.37, 2, 0.82); plate 0.56, 0, 0.92 (0.31, 18, 0.86).

Outcome: the node at each line is far better than the classical
spacing on the plate and within 0.03 of it elsewhere, with a better
mean on every part, and it is kept. By the worst cell the centre lines still win on the
airfoil, the plate and the wing, the patches on the channel.

### What part 3h leaves open

- **Lines that lean between two lines of the field**: where the two
  sides of a patch ask for different gradings and no line of the field
  crosses them. The long leg of the channel is such a place (its two
  walls are one piece each, and the lines across it still lean), the
  airfoil another (mean 0.88). Evening the shares with the pieces
  across is the way; first the three cells behind the trailing edge
  that fall to 0.21 with any evening have to be understood.
- **A strip without a cell that stays without one** is on none of
  the test parts (every thin strip there is an edge by itself and
  gets a cell), so the step over such a piece has not run.
- The pick, a patch that fails, the time of the field and the wing,
  as in part 3g.

## Step 2, part 3i: the pick between the two layouts

The maintainer decided the default on a card (2026-12-29): the centre lines
unless the engineer picks. `--plan` lays both layouts and names the better
one in the order of PL-20 (`mesh_engine::mesh2d::blocks::field_is_better`):
the grade of the worst cell, its scaled Jacobian when the two differ by more
than 0.05 (the margin `block.propose` uses between the layouts of a region),
the area left to free quads, the blocks, the irregular nodes.

Through `kofl mesh --plan`, centre lines against cross field (blocks / cells
/ worst cell / irregular nodes):

| Part | Centre lines | Cross field | Better |
|---|---|---|---|
| channel, coarse | 75 / 8,140 / 0.59 / 22 | 43 / 6,580 / 0.69 / 22 | field, worst cell |
| channel, medium | 75 / 14,468 / 0.66 / 22 | 42 / 12,328 / 0.60 / 22 | centre lines, worst cell |
| channel, fine | 78 / 24,980 / 0.60 / 22 | 41 / 22,072 / 0.55 / 22 | field, blocks |
| slot with a rounded end | 4 + 8.8 % free quads / 703 / 0.77 / 8 | 4 / 736 / 0.83 / 2 | field, worst cell |
| hexagon | 6 / 384 / 0.86 / 7 | 9 / 236 / 0.86 / 8 | centre lines, blocks |
| half disc | 4 / 1,536 / 0.62 / 4 | 4 / 660 / 0.56 / 4 | centre lines, worst cell |
| quarter disc | 7 / 1,424 / 0.66 / 6 | 3 / 596 / 0.66 / 4 | field, blocks |
| L-shape | 9 / 1,294 / 0.69 / 4 | 3 / 1,098 / 0.48 / 4 | centre lines, worst cell |

- **The area with free quads is in the rule** though PL-20 does not name
  it. On a triangle the centre lines leave 98.4 % of the area to
  free quads: judged by the number of blocks, a layout that
  gives up nearly the whole part would win every near tie.
- **The better layout changes with the level** on the channel, by worst
  cells of 0.55 to 0.69 that are all good. This is what the default is for:
  picked anew at every level, a grid study would compare two layouts.

### What part 3i leaves open

- **Sections without a corner have no layout from the field**: an ellipse, a
  square with rounded corners, a slot with two rounded ends and a disc are
  refused because a line does not end (it spirals). A layout exists (the
  O-grid), so this is a limit of the tracing, not of the section.
- **A plain rectangle** is refused because no line starts anywhere. It is
  one block.
- The leaning lines, the weak spots and the wing, as in part 3h.

## Step 2, part 3j: sections without a corner

The indices of the singular points of a section without a corner add up to
4: four points where three blocks meet. The lines were refused as spirals
because their trace never met a wall within four perimeters. Measured, they
do not spiral: a line runs from one point to the next and passes it by less
than 0.1 length units on sections 20 to 60 across (cells of 1.6), then goes
on round the section past the same points again. What was missing is only
the order of the rules: a line without a wall was refused before rule 1
(part 3e), which ends a line at a place it passes within half a cell, had
run.

As built:

1. **A trace without a wall is kept** until the two rules have run. A line
   that has no end after them is refused as before.
2. **A line may end at the point it left**, after it has been away from it
   by twice the reach. In an egg the point in the narrow end sends two lines
   that each run a full lap and come back to it 0.015 and 0.018 off, past no
   other point within reach. One stands for both. Without this the two laps
   and the third line of the point cross each other within a tenth of a
   mesh size of the field, and one face has no four corners.
3. **A line that is left without an end stops where rule 2 stops it**, also
   in the partition the cells are counted on, where all other lines run to
   the wall. The face it stopped at has a node on one side, so the strips
   through that side and through the side that faces it must have the same
   number of cells in sum. These balances (one a line, at most) are solved
   in whole numbers: a strip per balance follows from the others, and those
   move by one, alone or in pairs, while that brings all strips nearer to
   what they ask (`patch_grid::settled`). Without such a line the counts are
   what they were.

Whole meshes, one wall with 8 layers, largest cell 0.8 (blocks / worst
cell); none has free quads or a flagged cell:

| Section | Blocks | Worst cell |
|---|---:|---:|
| disc | 5 | 0.82 |
| square 20, corner radius 4 / 8 | 5 / 5 | 0.86 / 0.82 |
| rectangle 40 x 20, corner radius 4 | 5 | 0.86 |
| slot 24 / 30 / 60 x 20, two round ends | 5 / 5 / 5 | 0.82 / 0.82 / 0.82 |
| ellipse 30 x 20 / 60 x 20 | 10 / 10 | 0.85 / 0.84 |
| egg, egg turned and skewed | 11, 12 | 0.86, 0.84 |
| two uneven sections | 10, 10 | 0.84, 0.83 |
| the first of these with a round body | 17 | 0.73 |

At a largest cell of 0.1 to 2 the sections tried (disc, slot, ellipse, egg,
square) stay valid with every patch kept; the ellipse of 3 to 1 falls to
0.65 at 0.1. The meshes of the six outlines have not changed.

Through `kofl mesh --plan`, level coarse, centre lines against cross field
(share of free quads / worst cell): square with radius 4 66.6 % / 0.28
against 0 / 0.85; radius 8 9.0 % / 0.47 against 0 / 0.83; slot 24 x 20
57.8 % / 0.74 against 0 / 0.82; slot 30 x 20 44.2 % / 0.77 against 0 / 0.83;
ellipse 13.6 % / 0.79 against 0 / 0.83; disc no blocks against 5 and 0.81.
The cross field is the better one on all of them. Outcome (ALG-16): kept.

### What part 3j leaves open

- **A strip that would have to be empty.** A bean-shaped section with a
  round body has a line without an end whose balance asks a strip of 1.8
  cells to have none. It is refused: no whole numbers of cells fit. The two
  places the line runs between would have to be put face to face.
- **A slot drawn as many short straight edges** (not recognised as arcs) has
  small cells at its round ends and large ones on its sides, and the lines
  of the grid lean between the two: worst cell 0.57. This is the leaning of
  part 3h.
- **A plain ring** has no line either, like the plain rectangle. The centre
  lines mesh it.

## Step 2, part 3k: the cross field where the centre lines give no block

Maintainer card, 2026-12-29: "Blocks for a disc without a setting". When
`mesh2d.layout` is left out and the centre lines keep no block of a part,
`mesh2d::build::laid_by_default` lays the cross field; the part gets free
quads only when that has no layout either. A part with even one block along
its centre lines is not touched, so no mesh that had blocks changes. The
report has a note, and `settings.json` holds the layout that was laid. A
layout that is picked is never replaced. A disc of 20 mm at level coarse:
320 quads in 5 blocks with the 4 irregular nodes it needs at least.

The test of the command found two runs of the same STL that differed in the
tenth digit of the worst cell: the outline was read off hash maps, so the
way round a loop and the flat face it is read from changed between runs
(`mesh2d::detect`). Both maps are ordered now. Six runs each of a disc, a
slot and an ellipse give the same section, blocks and picture.

## Step 2, part 4a: blocks given back, and their cells set by hand

PL-23, maintainer cards of 2026-12-29: the changes are kept in the blocks
file, a block is named by its number in the picture, a deleted block leaves
free quads. This part makes the file an input and sets counts; moving,
splitting and deleting follow.

### Method

The blocks of a proposal are a T-mesh, so they get their cells as the
patches of the cross field do (part 3f, after Campen, Bommes & Kobbelt
2015): edges that face each other across a block are one row with one
number, and a block with several edges on a side gives a balance.
`patch_grid::settled` finds the whole numbers nearest to what the rows want.
A row wants the cells it had, times the ratio of what the sizes ask along
its edges now and asked when the file was written; with the sizes unchanged
the ratio is 1 and every number stays. A number set by hand is wanted a
million times more; on a side of several edges it is a variable of its own
that their rows add up to. Of two numbers that do not go together the later
one holds: the older ones are taken back and set again one by one.

### Where the blocks start from

The blocks can be read from the finished, smoothed mesh or from where they
were laid before the smoothing. Worst cell (scaled Jacobian) when the blocks
are given back unchanged:

| Outline, layout | The proposal | Read as laid | Read from the smoothed mesh |
| --- | --- | --- | --- |
| Cylinder, centre lines | 0.891 | 0.891 | 0.883 |
| Cylinder, field | 0.802 | 0.802 | 0.783 |
| Step, centre lines | 0.575 | 0.575 | 0.659 |
| Step, field | 0.563 | 0.563 | 0.474 |
| Airfoil, centre lines | 0.436 | 0.434 | 0.540 |
| Airfoil, field | 0.309 | 0.310 | 0.232 |
| Plate, centre lines | 0.634 | 0.634 | 0.628 |
| Plate, field | 0.533 | 0.533 | 0.478 |
| Channel, centre lines | 0.537 | 0.539 | 0.544 |
| Channel, field | 0.648 | 0.649 | 0.510 |
| Wing, centre lines | 0.415 | 0.415 | 0.469 (96 cells fewer) |

Read from the smoothed mesh the blocks give another mesh: worse in seven of
the eleven, better in four. Read as laid they give the proposal again, with
the same cells and the worst cell within 0.003. The file therefore keeps the
blocks as they were laid, so what the picture shows is what is meshed and a
chain of edits does not drift.

### Trial of counts

Up to twelve blocks of each of the eleven layouts, both directions, with 2
cells fewer, 4 more and 20 more, one change at a time: 545 of 599 keep every
block. Of the other 54, 20 fold a cell, 19 put more nodes on a piece of a fan
of wall layers than its cells can take, 10 leave a cell below the quality
limit, 4 leave a hole that free quads could not fill and 1 does not fit the
corners of the wall. `section.set_blocks` refuses all of these.

### Open

- The step, the airfoil and the wing along their centre lines have a better
  worst cell after a second smoothing: the first stops before it is done.
- The spacing along an edge.

## Step 2, part 4b: a corner moved by hand

### Method

The distance counts from where the picture shows the corner, in the
finished mesh; the corner goes there also as the blocks are laid. The edges
at it bend with it (each node by its share of the way) and the nodes inside
its blocks follow the sides, as with every change of the walls (part 4a).

- **Inside** the corner is one more fixed node of the smoothing and of the
  untangling before it. Everything around it is smoothed as before.
- **On a wall** it goes to the nearest place of the loop its edges lie on.
  The corners keep their order along the loop: a move past the next one is
  refused. A block corner in a convex corner of the wall stays, as the cell
  there would get a flat side.

The counts stay, so a move never changes other rows. The mesh may be worse
than the proposal; the blocks must stay above the limits as after any other
change.

### Trial of moves

Up to ten corners of each of the eleven layouts, in four directions by 0.1,
0.25 and 0.5 of the shortest edge there, 1,224 moves:

| Corners | Moves | Every block kept | Refused, a block spoilt or a corner passed |
| --- | --- | --- | --- |
| inside | 264 | 264 | 0 |
| on a wall, along it | 605 | 591 | 14 |

The other 355 are 168 of corners in a corner of the wall, refused, and 187
square to a wall, which move nothing. The inner corners lie exactly where
they were put. Those on a wall end 1.5 % of the move from the nearest place
at the median and 12 % for nine in ten; a few snap to a node the wall layers
need (94 % once). The worst cell of the mesh does not change at the median;
one move in ten costs 0.17 or more at half the shortest edge, and 0.52 at
most.

### Open

- How far a corner can go is found by trying; the refusal does not name the
  furthest place that works.

## Step 2, part 4c: a block split, and one deleted

### Method

A split cuts a block at a line of the nodes it was laid with. The line ends
on the two sides it meets, in a corner that is there or a new one, so the
blocks beside stay whole and get a side of one edge more: a T corner, which
the balances of the counts (part 4a) already handle. A cut of the whole row goes on from such a corner into
the block that has it inside a side, at the node there, and ends at a wall, an
open place, or a corner that is an end of the sides around it. Every step takes
a line of nodes that is no side yet, so it comes to an end also when a row
crosses itself or closes to a ring. The nodes, the cells
asked for by the sizes and those set by hand are shared out between the
parts. A deleted block goes with the edges and corners no other block has;
its place is open, and open places get free quads as where a block fails.

### Trial

Up to ten blocks of each of the eleven layouts:

| Change | Tried | Every other block kept |
| --- | --- | --- |
| cut in the middle, both directions | 184 | 153, and 31 refused for want of 4 cells |
| then 4 cells more in the first part | 153 | 147 |
| the block deleted | 92 | 89 |

After every one of the 153 cuts the mesh has the same number of cells and a
worst cell within 0.005. With four cells more in one part the worst cell
loses 0.002 at the median and 0.21 at most, with a block deleted nothing at
the median and 0.17 at most. The three deletes that lose another block leave a
side that no longer follows the wall, and are refused by the command.

### Open

- Adding a block other than by a split.
