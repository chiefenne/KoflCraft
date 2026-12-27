# The memory of the polyhedral mesher

Date: 2026-12-25. Requirement: MD-06 (an assembly as one mesh), SW-06
(no partial result). Driver: the shell and tube heat exchanger of the
fixtures at the default sizes of `kofl mesh`.

## Why

At the default sizes the heat exchanger has 49,414 outer and 263,475
inner surface triangles (chord tolerance 0.06 mm) and a scaffold of
1.15 million tetrahedra. These sizes are not too fine: with them every
zone holds the volume of its body within 0.15 %, where the limit is
0.2 %. But the build was stopped by the system at 12 GB on a machine with
15 GB, six minutes in, while the cells were made. The recipes and tests
therefore used coarse sizes set by hand, with a wider limit.

## Measured

Every allocation was counted (a counting allocator, in a scratch build
only) on the coarse recipe mesh: 299,625 tetrahedra, 362,156 cells,
3.4 GB in use at the peak, 3.8 GB held by the process. That is 12.6 kB
for every tetrahedron of the scaffold.

| part | in use | what it is |
|---|---|---|
| surface mesh, scaffold, regions | 0.05 GB | flat arrays |
| wall layers and their split into sub-wedges | 0.41 GB | |
| corner pieces of the tetrahedra | 0.87 GB | a list per scaffold vertex, three lists per piece: 3 kB per tetrahedron |
| layer cells as polygon prisms | 0.37 GB | |
| core cells | 0.60 GB | every quadrilateral of a cell is a list of its own |
| face table of the first check | 0.52 GB | 56 bytes per face and the room of the hash table |
| second face table of the last check | 0.63 GB | on top of all of the above |
| the finished mesh | 1.09 GB | 3 kB per cell |
| the hand-off mesh while it is made | +1.02 GB | a copy of the faces of every cell |
| the hand-off mesh when made | 0.17 GB | flat arrays |

The process gives little of it back: after the build 1.09 GB were in
use and 2.56 GB held, because the freed blocks are small and lie between
blocks that stay. So the hand-off, with 1 GB of large new blocks, was a
second peak as high as the first.

## Candidates

1. **Corner pieces in flat tables.** A piece has three quadrilaterals to
   the other vertices and three on the faces of its tetrahedron, always:
   arrays of a fixed size in place of lists, and the pieces of a vertex
   side by side in one table for the whole scaffold (counted first, then
   filled, in the order of the tetrahedra as before). Built.
2. **Free the tables of the build before the last check.** The last
   check makes its own face table; pieces, the first table and the
   records of the splits are not read after the splits. Built.
3. **Move the faces into the hand-off.** Without `--paraview` or
   `--gmsh` nothing reads the mesh while the hand-off is made, and only
   the layer of each cell after it. The rings of the cells then move into
   the list of faces, where a copy of each was made twice (once per cell
   and once per face). Built; with the other files the writers read the
   cells at the same time and the hand-off still works on a copy.
4. **Vertex numbers of 32 bits in the pieces.** 176 bytes a piece in
   place of 320: 0.21 GB less on the coarse mesh. About thirty places
   read a piece. Not built.
5. **A smaller entry of the face table** (the two cells of a face as 32
   bit numbers, the stored hash left out): 40 bytes in place of 56,
   0.14 GB less. Not built.
6. **Cells with their faces in one block** (`Polyhedron.faces` is a
   list of lists, read in six crates): the finished mesh would be about
   a third of its size. The largest gain and a change of every reader.
   Not built.
7. **Coarser default sizes.** Not a candidate: the zones would miss
   their volumes (the coarse recipe sizes need a limit of 1.2 %).

## Result

The mesh is the same file, bit for bit, with candidates 1 to 3 (the
coarse heat exchanger, `foehncraft.vtkhdf`).

| coarse recipe mesh | before | now |
|---|---|---|
| corner pieces | 0.87 GB | 0.48 GB |
| peak in use | 3.41 GB (last check) | 2.50 GB (first check) |
| peak held | 3.77 GB | 2.58 GB |
| hand-off: peak in use | 2.04 GB | 1.03 GB |
| held when the build ends | 3.50 GB | 1.66 GB |

| heat exchanger at default sizes | before | now |
|---|---|---|
| outcome | stopped by the system at 12 GB after 351 s | 730,441 cells in 543 s |
| peak held | above 12 GB | 9.5 GB |
| FoehnCraft (`foehn mesh`) | | valid, no negative volume, no inverted face, 2,163 of 3.77 million faces above 70 degrees, 143 with a skewness above 0.9; read in 31 s with 1.1 GB |
| zones against the CAD volumes | | within 0.15 % (limit 0.2 %) |

With the tube walls, tube sheets and baffles as swept prisms (the
settings `domain.propose` suggests) the default sizes give 1,180,464
cells in 1,099 s with a peak of 11.4 GB held, valid in FoehnCraft (3,344
faces above 70 degrees). That mesh is larger because a swept solid
leaves less room in the check of the zone volumes (0.18 % in place of
0.198 %): the seven tubes miss by 0.22 % and their faces are meshed
finer once (219,290 surface points in place of 154,604).

## Found on the way

- The trace of a build (`KOFL_TRACE=1`) now ends every stage line with
  the memory the process holds (", 2.58 GB held"; Linux only).
- At default sizes with swept solids four of the seven tubes have
  columns cut into sectors again (18 columns, 98 inner faces above 70
  degrees, worst 82 degrees), and one tube sheet is not swept. With the
  recipe sizes and a limit of 0.5 % there are none (see
  [thin-swept-prisms.md](thin-swept-prisms.md), where both are taken up
  under "The cells on a narrow strip, and the end a plate starts
  from").
- FoehnCraft reads the mesh of 730,441 cells with 1.1 GB. The mesher
  needs nine times that to make it: the lists of lists of candidate 6.

## Limits

- 11.4 GB for the swept mesh is close to what a machine with 16 GB has
  free. Candidates 4 to 6 are the next steps (built, see the second
  round below).
- With `--paraview` or `--gmsh` the hand-off still copies the faces of
  the cells: on the coarse mesh that step then holds 2.37 GB in place of
  1.73 GB, below the peak of the build (2.57 GB), and the hand-off file
  is the same. At default sizes this was not run.
- The stirred tank with tubular baffles of the application gallery, which
  ran out of memory in the hand-off, was not run again.

## Second round: the cells and the tables (2026-12-25)

Driver: the swept heat exchanger at default sizes held 11.4 GB, close to
what a machine with 16 GB has free. Candidates 4 to 6 above were built,
and three more that the measurement of the first round pointed at.

4. **Corner pieces with 32 bit numbers** (candidate 4): 176 bytes a piece
   in place of 320. The pieces are read through a few methods that give
   `usize` numbers, as the points are indexed.
5. **A smaller entry of the face table** (candidate 5): the key of a face
   no longer keeps its hash (it is made from the vertices when a map
   asks, the same number as before), and the one or two cells of a face
   are 32 bit numbers in place: 40 bytes in place of 56.
6. **The faces of a cell in one block** (candidate 6, `duct::Faces`):
   the rings one after the other as 32 bit numbers and where each ends.
   A core cell of the dual has some seventy quadrilaterals; each was a
   block of its own with a header, 72 bytes for 16 of content. The cells
   are written straight into the block, with no lists in between.
8. **Hash maps that fit the faces.** A hash map has a power of two of
   places. With one map per thread the table of 4.4 million faces had
   8.4 million places. Now a thread has up to three maps of four, two
   and one units of places (a unit being a power of two), four to seven
   units in all, and every map gets the share of the faces that its
   places are of the whole: 6.3 million places for the same faces, and
   every thread still has the same share of the work. Tried first and
   dropped: five to seven equal maps on four threads; two threads then
   had two maps and the check took as long as those.
9. **No second list of the sub-wedges.** The record of where a layer
   cell comes from held a copy of its sub-wedges, which the cell has
   itself.
10. **Build tables freed when they were last read.** The middles of the
    scaffold's edges and faces, the moves onto the exact wall and the
    wall prisms by end triangle are hash tables of a tenth of a gigabyte
    each on the coarse mesh; they were kept until the splits were done
    and are read last before the cells are made.

Not built: the numbers of the sub-wedges of a layer cell and the node
list of a cell as 32 bit numbers (about 0.1 GB on the coarse mesh, read
in a dozen places), and a hand-off made from the blocks of faces (see
the limits).

### Result of the second round

The mesh is the same file, bit for bit, after every step, on the coarse
mesh and at default sizes (`foehncraft.vtkhdf`).

| coarse recipe mesh, peak held | |
|---|---|
| after the first round | 2.58 GB |
| faces of a cell in one block | 1.91 GB |
| corner pieces with 32 bit numbers | 1.79 GB |
| smaller entry and fitted maps of the face table | 1.53 GB |
| no second list of sub-wedges, tables freed early | 1.25 GB |

| heat exchanger at default sizes | first round | now |
|---|---|---|
| cells | 730,441 | 730,441, the same file |
| peak held | 9.5 GB | 4.1 GB |
| held when the build ends | 5.0 GB | 2.7 GB |
| time, back to back on one machine | 614 s | 590 s |

| with swept tube walls and plates | first round | now |
|---|---|---|
| cells | 1,180,464 | 1,180,464 |
| peak held | 11.4 GB | 5.5 GB |
| FoehnCraft (`foehn mesh`) | valid, 3,344 faces above 70 degrees | valid, no negative volume, no inverted face, 3,344 faces above 70 degrees |

Where the peak of the coarse mesh is made of now (held after each
stage): surface, scaffold and regions 0.17 GB; wall layers 0.30;
their split 0.48; corner pieces 0.82; cells made 0.90; with the face
table of the first check 1.25 GB.

The checks take the time they took: the first check 7.6 to 8.0 s on the
coarse mesh (8.5 to 9.3 s before), the face pairing 2.3 to 2.7 s (1.9 to
2.4 s). At default sizes two stages are slower and the rest makes up
for them: the making of the core cells (47 s before, 59 and 71 s in two
runs) and the hand-off (33 s before, 47 s), where every ring is now made
from the block of its cell in place of being moved out of the cell.
The first of the two has no known cause: with the build tables kept as
before it took 53 s, so freeing them early is not it. The time of the
swept mesh was not compared (tests ran beside it).

### Limits after the second round

- The hand-off still works on a list per ring. At default sizes it is
  the second peak (3.8 GB held, below the 4.1 GB of the build) and the
  slower stage named above. A hand-off that pairs the faces in their
  blocks is the next candidate (built, see the third round below).
- A mesh can have 4,294,967,295 points at most, since a cell numbers
  its points with 32 bits; `kofl mesh` refuses more. Such a mesh would
  need some hundred gigabytes for its points alone.
- Found on the way and not mended: the weld of the two sides of an
  interface renumbers the
  points of a polygon prism but not the sub-wedges it keeps for the
  Gmsh file.

## Third round: the hand-off in one block (2026-12-26)

The hand-off gives FoehnCraft one face between two cells. It is made from
the face rings of the cells, each ring listed by both its cells and
several rings between the same two cells (the dual has some seventy
quadrilaterals a core cell, the hand-off about ten polygons). Until now
every ring became a list of its own, went through one hash table of open
faces, and each set of rings between two cells through two more hash
tables that cancel its inner edges, all on one processor.

What is built (`mesh-io/src/rings.rs`):

11. **One block of rings.** The rings of all cells one after the other as
    32 bit numbers, with the end of every ring and of every cell: 20
    bytes a quadrilateral, 72 before. A cell of the mesh goes as soon as
    its rings are in the block.
12. **Matching by the lowest vertex.** A counting sort puts the rings in
    the order of their lowest vertices; the two rings of a face are then
    in one group of a few rings. The groups are matched in parallel, by
    a number that does not depend on the order of the vertices, and then
    by the vertices themselves. Array-based mesh structures find the
    opposite half of an edge or face the same way, by sorting on its
    vertices (the corner table, Rossignac et al. 2001) or by a list per
    vertex (half-facet arrays, Dyedov et al. 2015); it takes no hash
    table and reads memory that lies together.
13. **One polygon from several rings by a sort.** The edges of the rings
    between two cells are sorted by their two ends, edges run through
    both ways cancel, and the rest is walked from the lowest vertex: the
    same polygon as before, from the same vertex. The cells are shared
    out among the processors in pieces, and the pieces come out in the
    order of the cells, so the file does not depend on their number.
14. **The cells measured once.** The quality numbers of the evidence file
    took the volumes and centroids of all cells four times, on one
    processor, and the search for tangled cells gave each processor an
    equal run of cells: the layer cells come first and are quick, so one
    processor had most of the core. Both now take pieces as they come
    free.

### Result of the third round

The mesh file is the same, bit for bit, on the coarse mesh and at default
sizes. Four processors:

| heat exchanger | coarse, before | coarse, now | default sizes, before | default sizes, now |
|---|---|---|---|---|
| cells | 367,804 | the same | 777,104 | the same |
| hand-off mesh | 10.0 s | 1.8 s | 37.9 s | 7.3 s |
| most held while it is made | not taken | not taken | 4.1 GB | 3.4 GB |
| evidence (volumes, tangled cells) | 5.8 s | 1.8 s | 19.6 s | 6.4 s |

Of the 7.3 s, 2.1 s match the faces, 1.0 s join the shared ones and
0.9 s check the cells. The runs at default sizes were made one after the
other; tests ran beside other stages of the second and were held while
its hand-off was made, so the times of the whole runs do not compare.

The peak of the whole build is where it was, 4.7 GB while the core cells
are made and checked: the hand-off was the second peak and is now well
below the first.

### Limits after the third round

- All cells of a mesh together can have 4,294,967,294 face corners and as
  many face rings; a larger mesh is refused by name.
- With `--paraview` or `--gmsh` the mesh stays while its hand-off is made,
  so both are held, as before.
- Writing the file is the slowest part of the hand-off now (15 s at
  default sizes, one processor).
