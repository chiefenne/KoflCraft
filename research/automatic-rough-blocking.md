# Automatic rough blocking (B4): skeleton, sections, sweep

**Status:** design note and decisions, 2026-12-14. No code yet. The
maintainer decided the method and the scope on twelve decision cards and in
words the same day and gave the go: requirements first (BS-22 to BS-36 in
[section 4c](../docs/requirements.md#4c-block-structured-mesher-variant)),
then the build in small steps.

Builds on, and does not repeat:
[block-structured-gridpro-gap.md](block-structured-gridpro-gap.md) (gap
analysis, stages B0 to B7; this is stage B4),
[field-region-proposal.md](field-region-proposal.md) (`regions.propose`),
[sweep-fill.md](sweep-fill.md) (hexahedra in ducts),
[block-smoother-benchmark.md](block-smoother-benchmark.md) (the variational
smoother and the benchmark set),
[block-geometry-attachment.md](block-geometry-attachment.md) (wall sliding),
[block-triangle-split.md](block-triangle-split.md) (split pieces) and
[non-conformal-block-join.md](non-conformal-block-join.md) (polyhedra next
to blocks).

## 1. What rough blocking delivers, and what exists

Rough blocking turns a surface file into a coarse hexahedral wireframe that
the engineer confirms. It does not place grid points. The variational
smoother and wall sliding do that afterwards.

- **Input.** A closed STL, a MurmelCraft surface file (`.vtkhdf`) or a STEP
  file, with wall patches, openings and feature lines where they exist. A
  bare closed STL is enough (BS-35).
- **Output.** One `koflcraft.block-topology` that passes `block.check`:
  vertices in rough positions, hexahedral blocks, and for every corner, edge
  and face a wall patch, a feature line or "free". A report names what was
  blocked, what was filled with split pieces and what fell back to
  polyhedra.
- **Then.** The engineer looks at the proposal, accepts it or edits it with
  the `block.*` tools, and `kofl mesh` builds the grid.

| Existing piece | What it gives rough blocking | State on main |
|---|---|---|
| `regions.propose`: heat distance, flow potential, Reeb skeleton, second pass | where the domain is a sweep, a junction, a chamber or an obstacle | built; writes no block topology |
| Sweep fill of `--mesher auto`, square to round | hexahedra in ducts | built; its own model outside the block topology |
| Block topology, `block.check`, integer count solve | the target format, conformity by construction | built |
| Templates: pipe O-grid, elbow, C-grid, revolved rings, triangle, tetrahedron | ready pieces for skeleton branches and voids | built |
| Variational smoother (fold-free), warm start | turns a rough wireframe into a valid grid, corners float | built |
| Wall sliding on STL patches, creases and STEP faces; keep or relax edges | corners, edges and faces stay on their geometry | built |
| Triangle, prism and tet splits with a measured trigger | all-hex fill of voids | built |
| Non-conformal overlay join | polyhedral fallback next to blocks | built |
| Engine head template script | a hand-scripted pattern of a good proposal | built, not automatic |
| Feature lines in the surface file, heal checks | block edges that follow creases; a clean surface to start from | built |

The missing link is small to name and hard to build: **nothing writes a
block topology from geometry.** Every piece before and after that step
exists.

## 2. What the literature offers

No method blocks general CFD geometry in 3D reliably and automatically. The
finding of the November survey still holds in December 2026. What matters is
where the robust parts are: 2D layouts, skeletons and sweeps are solved
well; the full 3D problem is not.

| Family | What it does | Sources (abstract pages opened 2026-12-14) | Verdict for B4 |
|---|---|---|---|
| Skeleton and medial axis | blocks follow the medial axis or the curve skeleton; a distance iso-surface gives the wall ring | [Ali, Tucker, Shahpar 2017](https://www.repository.cam.ac.uk/handle/1810/262813) (medial axis blocking is the best of the compared methods for aero-engine domains, internal flows above all; a hybrid with a distance iso-surface), [Ali et al. 2017](https://www.repository.cam.ac.uk/handle/1810/265761), [Livesu et al. 2016](https://diglib.eg.org/handle/10.1111/cgf13021) (hexahedra from the curve skeleton of tubular shapes) | **Backbone.** Half built: heat distance ridge and Reeb skeleton in `regions.propose` |
| Cross-field quad layouts (2D) | a boundary-aligned cross field on a surface; its singular points and traced lines cut the surface into four-sided patches; integer counts by quantisation | [Queen's University Belfast](https://www.qub.ac.uk/research-centres/FiniteElementModellingGroup/ResearchTopics/Meshgeneration/AutomaticMulti-BlockDecompositionusingCrossFields) (blocks for CFD and FE from cross fields), Corman and Crane 2025 (Rectangular Surface Parameterization, [Crane's page](https://www.cs.cmu.edu/~kmcrane/)), [Couplet, Chemin, Bommes, Chien 2026](https://arxiv.org/abs/2604.03889) (feature alignment and sizing), Heuschling, Lim, Kobbelt 2026 (embedding of a given layout, [RWTH list](https://www.graphics.rwth-aachen.de/publications/)) | **Core new piece.** On duct sections and on walls. Robust in 2D |
| Sweeps and product structures | find a direction along which the domain is a section carried along a path; 3D blocking becomes a 2D layout times a 1D stack | turbomachinery practice, for example the public description of [TurboGrid ATM](https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/tg_user/tg_atm_chapt.html): the topology is computed on the hub and shroud layers | **Use.** Reduces 3D to the robust 2D case. Sweep fill exists |
| Block layers grown from the wall | a quad block layout on the body surface is extruded outward layer by layer, then curved | [Roche, Breil, Calderan, Hocquellet, Ledoux 2024](https://claireroche.github.io/research%20note/talk/2024/03/07/research-note-imr) | Use for the wall ring. Option for external flow later |
| Full 3D frame fields | frame field in the volume, singular lines, integer-grid map, motorcycle complex gives blocks | [Pietroni et al. 2022](https://arxiv.org/abs/2202.12670) (survey), [Brückler et al. 2022](https://arxiv.org/abs/2112.05793), [Mint 2025](https://diglib.eg.org/handle/10.1111/cgf70193), [NeurFrame 2026](https://arxiv.org/abs/2603.12820) | Research track (BS-18). Most general, not reliable on general parts, no control of wall layers |
| Polycubes | deform the part to an axis-aligned shape, cut it into cuboids | [Li, Zhang, Smirnov, Abulnaga, Solomon 2021](https://arxiv.org/abs/2109.06279), [Snoep, Speckmann, Verbeek](https://arxiv.org/abs/2410.16865), [PolycubeNet 2026](https://arxiv.org/abs/2605.20274) | Not the main path. No interior singular lines, so no O-grids. Fits box-like chambers |
| Learned decomposition | an agent or a network cuts a CAD part into blocks | [HexIt 2026](https://arxiv.org/abs/2611.10433), [DecompRL 2026](https://arxiv.org/abs/2611.12930), [Sandia 2025](https://www.osti.gov/biblio/2997308) | Research track. Planar CAD, no walls or layers, no guarantee |
| Symmetry detection | vote in the space of rigid motions, cluster, verify | [Mitra, Guibas, Pauly 2006](https://graphics.stanford.edu/~niloy/research/approx_symmetry/approx_symm_sig_06.html) | **Use.** Cheap; cuts a wheel to one passage |

Two observations from the key groups (OBJ-19). Crane's recent work has
nothing on blocking itself, but two usable parts: the rectangular surface
parameterisation above and a heat method for signed distance on imperfect
surfaces (Feng and Crane 2024). Lévy's page lists no hexahedral work after
2018.

The cuboid paper of Li et al. carries the one result about people: in a
study with 20 participants most preferred the mesh they made with guidance
over the fully automatic ones. That supports "propose, then the engineer
confirms" (BS-30).

**Clean room.** Only papers, abstract pages and public product
descriptions were read. No source code of any listed project was opened
(LIC-13), so the licence register needs no new entry for this note.

## 3. Blade passages and turbomachinery practice

A blade passage is a product: a blade-to-blade surface stacked from hub to
shroud. Turbomachinery meshers use exactly that. They block one periodic
passage, put an O-grid around the blade with H blocks towards inlet, outlet
and both periodic sides, and stack that layout across the span.

What a vaned wheel asks of rough blocking:

| Need | Why | State |
|---|---|---|
| Symmetry | the wheel repeats around its axis; one passage with periodic faces is enough, the rest is a rotated copy | detection is new; copy, rotate and periodic block operations are missing |
| A periodic patch role | the two cut faces of a sector must be paired | the role `periodic` with its partner and motion is in the patch map and the case skeleton (step 1c part 1); no mesh carries a pair yet |
| Span stack | hub and shroud are opposite walls; a harmonic field between them gives the stacking direction | new, same solver as the flow potential |
| Blade as an obstacle | seen from inlet to outlet the blade is a body in the passage: O-grid around it, H blocks around that | the obstacle class exists in `regions.propose`; the layout does not |
| Feature lines | blade edges and fillets must become block edges | derived by angle when the file has none |

The general method has to arrive at the standard passage topology on its
own. If it does, the same steps cover vaned diffusers, stators and fans. A
dedicated turbomachinery template would be faster to build but proves
nothing about the general path.

What `regions.propose` does today with such a passage (to be shown on the
scripted fixture of step 1c): it finds the structure along the flow, the
run before the blade, the split at the leading edge, the two channels
beside the blade as a loop around an obstacle, the merge behind the
trailing edge and the run after it. Every region is still handed to the
polyhedral mesher, because none of them is a pipe. That is the gap B4
closes, in three parts: the section layout in the third direction (BS-25),
reading a revolved or periodic sector as a sweep and not as a box (BS-24,
BS-26), and the O-grid around the blade with H blocks at the split and the
merge (BS-27, BS-28).

## 4. The method: skeleton, sections, sweep

Robust fields give two of the three block directions. The third is solved
as a 2D layout on a section, where the methods are reliable. The result is
carried through the volume and written as one block topology.

| Block direction | Comes from | Gives |
|---|---|---|
| Along the flow | flow potential between the openings (lowest Laplacian mode when there are none), Reeb skeleton | where sweeps start, end, branch and loop |
| Off the wall | heat distance | the wall ring (O-grid, layers) as a distance level set |
| Across the section | boundary-aligned cross field on one section per region | block corners and block edges in the section |

The steps, from surface file to confirmed blocking:

1. **Read.** Surface, patches, openings and feature lines; heal checks
   first. Exists.
2. **Symmetry.** Find rotations and mirror planes, keep one sector, mark its
   periodic faces. New (BS-26).
3. **Fields and skeleton.** Heat distance, potential, Reeb skeleton on the
   tet scaffold. Exists.
4. **Classify regions by product structure.** Sweep, revolved ring, stack
   between two opposite walls, body in a passage, chamber, junction.
   Extends `regions.propose` (BS-24).
5. **Section layout.** One representative section per region gets a cross
   field; its singular points and traced lines give the 2D blocks, reduced
   to the coarsest layout; a distance level set adds the wall ring. New,
   the core (BS-25).
6. **Carry.** The section layout is carried along the sweep, the revolution
   or the stack and written with block operations: O-grid insert, copy,
   rotate, periodic. Sweep fill and the templates end up in the one block
   model (BS-27).
7. **Join.** Known junction templates first; otherwise coarse tetrahedra
   and prisms split into hexahedra; otherwise polyhedra through the overlay
   join. Reported per region (BS-28). Mostly exists.
8. **Assemble.** One topology, `block.check`, rough counts; corners, edges
   and faces tied to patches and feature lines (BS-29). Exists.
9. **Confirm.** A picture, a short report and named alternatives where the
   topology is a real choice. The engineer accepts or edits, the smoother
   builds the grid, the gate decides (BS-30, BS-31). New.

**Benchmark rule (ALG-16).** The cross-field section layout (graphics
candidate) is measured against a small catalogue of section templates
(round to O-grid, four corners to one block, three corners to the triangle
split) and against a medial axis layout (classical alternatives). It is
kept only where no rung of the ladder gets worse. The measures are those of
the gate: `block.check`, folds after the variational smoother, minimum
scaled Jacobian, largest non-orthogonality, block count. The outcome is
recorded here even when a template wins.

**Gate (BS-31).** `block.check` passes and the variational smoother returns
no folds. Per region the minimum scaled Jacobian decides: 0.4 or more is
good, from 0.2 to 0.4 the region is kept and flagged, below 0.2 it takes
the next route (junction template, split pieces, polyhedra).

**Known risks.**

- Junctions are the hard part: the ring of a branch lands on the wall ring
  of another duct. First steps use split pieces or polyhedra there and say
  so.
- A section changes its topology along a sweep, for example at a blade
  leading edge. The region ends there and a new one starts.
- Traced lines of a cross field can spiral. They need stopping rules and
  coarsening.
- Without openings there is no flow potential. The Laplacian mode is a
  weaker guide.
- Thin gaps and small features inflate the block count.

## 5. Test ladder

Every fixture in the repository is synthetic: scripted with round numbers,
provenance beside it (BS-32, LIC-10). Confidential parts are never used
here (BS-36). A rung passes when the proposal passes `block.check`, the
smoother returns a grid without folds, and the worst cell stays above the
bound of the gate.

| Step | Fixture | In the repository | What it proves |
|---|---|---|---|
| 1a | pipe, elbow, square to round, cylinder in a duct, T-junction | exists ([block-bench](../test-fixtures/block-bench/README.md)) | the proposal reaches the hand blockings |
| 1a | closed coil: a tube that closes on itself, no openings | new | a sweep along a closed curve without a flow potential |
| 1b | revolved bowl sector with the axis on its edge | new | a meridional section layout carried around the axis, wedge piece at the axis |
| 1b | stepped round chamber with an offset pipe and a bend | new | O-grid sweeps with steps in the section, one eccentric join |
| 1b | the fandisk (public benchmark solid of the graphics literature) | when its source and licence are recorded | a solid with sharp creases and corners where convex and concave edges meet |
| 1c | vaned wheel sector as flow passage | new | symmetry, periodic faces, span stack, O-grid around the blade |
| 1d | vaned wheel sector as a solid | new | solid part by revolve and sweep |
| later | header with two flat tubes; shell with tubes inside; one junction of a jacket network | new | round to rectangle, O-grids around inner tubes, junction routes |
| later | four-valve engine head | exists | distance to the hand-made template |

## 6. Decisions (maintainer, 2026-12-14)

| # | Choice | Answer |
|---|---|---|
| 1 | Main method | skeleton, sections, sweep |
| 2 | Flow volume for a wheel | one passage with short inlet and outlet runs |
| 3 | Repeating geometry | detect the symmetry, block one sector, copy |
| 4 | How the engineer confirms | one proposal with named alternatives per region |
| 5 | First targets | examples chosen for the first step, small cut-outs and academic cases; a wheel both as flow passage and as solid part |
| 6 | Academic solid case | the fandisk |
| 7 | Solid part in the first step | wheel sector by revolve and sweep; no general thin-wall method yet |
| 8 | Mesh output for a periodic sector | both: the full part by copies and one sector with a periodic pair |
| 9 | Quality gate of a region | two levels of the minimum scaled Jacobian: 0.4 good, 0.2 minimum |
| 10 | How the engineer runs it | `kofl mesh PART OUT --mesher block --plan`; agents call `block.propose` |
| 11 | Path to main | one pull request per sub-step, merged when the checks pass |
| 12 | Go | requirements pull request first, then the build |

**Periodic pairs and FoehnCraft.** Decision 8 needs a patch role `periodic`
(BC-04) and a hand-off (FC-13). FoehnCraft pairs translated faces today
(its D29 and D109 (1): two boundaries of type `periodic` that name each
other, matched by face centroids moved by the translation). A rotated pair
is not read yet. Until FoehnCraft has it, KoflCraft checks the pair itself
(the same face set, node for node, under the rotation) and the full part by
rotated copies is the mesh FoehnCraft reads.

## 7. Built so far

### Step 1a, part 1: blocks for swept ducts (engine)

A pipe region of `regions.propose` gets the stations of the sweep fill
(level sets of the flow potential with their wall loops, ring corners and
the stations pinned to sharp wall edges across the flow). A section layout
is carried along them and written as a block topology: one block per layout
quadrilateral and segment, spline edges through the stations, the wall
faces as one STL surface with the input's wall patches. The layouts are
the two of the template catalogue: the O-grid for a round section and for
a transition, one block for a section with four sharp corners, with the
O-grid as its named alternative. The cross-field layout and its benchmark
(BS-25) are the next part.

A new segment starts at every station pinned to a sharp wall edge (a
mitre), where the path starts or stops to bend, where the section starts
or stops to change, and so that no piece turns more than about 30° (the
rule of the elbow template) and no changing piece is longer than about one
diameter.

Each region passes the gate on a trial grid that is not written:
`block.check`, the variational smoother without a fold, then the smallest
scaled Jacobian. A region below 0.2 tries its next layout; when none
passes it is listed as not blocked.

| Scripted duct | Proposal | Bar | Trial grid: smallest scaled Jacobian, largest non-orthogonality |
|---|---|---|---|
| straight round pipe | 5 blocks, 1 segment | pipe template, same counts | 0.808, 8.2° (template 0.808, 8.2°) |
| round pipe with a 90° bend (R/D 1.5) | 25 blocks: leg, three pieces of 30°, leg; breaks within 0.05 D of the bend's ends | elbow template, same counts | 0.806, 8.3° (template 0.807, 8.2°) |
| reducer (cone between two pipes) | 15 blocks, breaks at both ends of the cone | none by hand | 0.808, 8.3° |
| square to round | 20 blocks, ring corners on the square's corners, transition in two pieces | hand blocking of the benchmark set: 20 blocks | 0.707, 24.2° |
| square duct with a mitre bend | 2 blocks, one per leg, break at the mitre plane; alternative O-grid 10 blocks | none by hand | 0.703, 24.3° (O-grid: 0.302, flagged) |
| T-junction (square) | 3 arms blocked up to their cuts (66 % of the volume), junction not blocked | hand blocking: 29 blocks | arms 1.000, 0.2° |

The numbers are for 16 cells around a section with uniform edges, built
with the default variational grid. The T-junction and the cylinder in a
duct of the benchmark set need the junction and body routes, which are not
built; their proposals say so and are marked incomplete.

Three findings on the way:

- **Block corners belong on the smooth wall.** The grid slides on the
  STL's facets curved by Phong tessellation, and `block.check` wants the
  corners on that surface. A corner taken from a station's polygon, or
  from the flat facets, is off it by the chord's sag: every wall point of
  a proposal is projected onto the smooth surface.
- **The path, not the stations, says where a bend starts.** The level sets
  of the potential start to tilt about 0.7 diameters before a bend, so the
  normals of the stations turn where the path is still straight. The turn
  is taken from the centroids instead (chords over a quarter diameter to
  each side, none across a mitre), and a bend starts where the rate
  reaches half of the rate inside it.
- **A tilted station is not a changed section.** Next to a mitre and
  before a bend the stations cut the duct at an angle, which makes their
  loops longer. The change of a section is measured across the path.

### Step 1a, part 2: the command, the picture and the confirm

`kofl mesh PART PLAN_DIR --mesher block --plan` (tool `block.propose`)
writes the proposal as a plan folder: `blocks.json`, `blocks.svg`,
`proposal.json`, a copy of the surface with `patches.json` (the topology's
wall surface reads both from its own folder, so the folder moves as a
whole) and `settings.json` with the layout of every region
(`mesher.layouts`). Nothing is meshed.

**The confirm** (maintainer card of 2026-12-14: a flag on `kofl mesh` and
a tool). The proposed topology carries a state, `proposal: {confirmed,
complete, picture, report}`. `kofl mesh PLAN_DIR/blocks.json OUT` refuses
it while `confirmed` is false and names the picture and the command;
`--confirm` on that command is the engineer's confirm and grids it, with
the proposal file left as it was; `block.confirm` writes a confirmed copy
instead. The state is a key of the topology file and not a second file,
so that a proposal cannot lose it on the way through the edit tools: every
`block.*` edit keeps it, and `block.check` and `block.list` show it. A
proposal that blocks only part of the domain is not gridded by
`--confirm` (AG-08: its grid would be a mesh with holes); `block.confirm`
takes `incomplete` for the engineer who adds the missing blocks by hand
or wants the blocked regions alone, and the mesh then says that it is a
part. Over MCP the confirm is the person's: the server asks through the
client before `block.confirm` or a build with `confirm` runs, and refuses
when the client cannot ask (policy `confirm_blocking`, default `ask`).

**The picture** is the plan picture of `auto` (four views, one flat colour
per region) with the block edges drawn over it. An edge is tested against
the depth of the surface in each view: solid where it is in view, dashed
and faint where the surface hides it, so the O-grid inside a pipe reads as
inside. A pipe region that ends at a junction is blocked only between its
end stations; the stretch behind its last block is drawn in the colour of
"not blocked", and its line gives the blocked share beside the region's
(found on the T-junction, where the arms' regions are 93 % of the volume
and their blocks 66 %).

Times on the scripted ducts, 16 cells around: 3 to 4 s per proposal (the
scaffold and the fields take most of it), under 1 s for the grid of the
confirmed proposal.

Not built in this part: the cross-field layout and its benchmark (next),
closed loops without openings, half models with a symmetry plane (the
half T-junction of the test fixtures gets no sweep stations: its wall
loops are open at the plane), STEP input.

### Step 1a, part 3: the section layout from a cross field, and its benchmark

The third block direction of the method (BS-25): the 2D blocks of one
section, found from its outline alone. Built as an algorithm with its
tests and the benchmark of ALG-16; proposals do not use it yet (next
part).

**Method** (`mesh_algorithms::block::cross_field`). A cross is four
directions a quarter turn apart. A cross field that lies along the wall
and is as smooth as possible inside is smooth everywhere but at a few
singular points, where three or five blocks meet instead of four. The
lines that leave those points along the field, with the wall, cut the
section into four-sided patches.

1. *Count.* A sharp corner takes m quarter turns of the wall's full turn
   (m = its turning angle over 90°, rounded: 1 at a square corner, −1 at a
   re-entrant one). The singular points carry the rest: their indices sum
   to 4 − Σm quarter turns. A disc has four, a half disc two, a triangle
   and a quarter disc one, a square and an L-shape none. This is known
   before anything is solved, and the solver is checked against it.
2. *Start.* The field is the unit vector z = e^{4iθ} on a triangulation of
   the section (160 wall points, a lattice inside, cotangent Laplacian),
   fixed to the wall tangent, harmonic inside and normalised, then 40
   steps of "diffuse for a short time, normalise" (Merriman, Bence, Osher
   steps for the Ginzburg–Landau energy, as Viertel and Osting use them).
   Where z winds around a triangle there is a singular point.
3. *Refine.* Step 2 alone is not enough: its points stick to the mesh (on
   a disc between 0.75 and 0.82 of the radius, by mesh and time step).
   With the points a_j of index k_j/4 known, the cross angle is
   θ = Σ (k_j/4) arg(x − a_j) + H with H harmonic and known on the wall.
   The energy of the field is smallest where the gradient of the regular
   part of θ vanishes at every a_i (the renormalised energy of Bethuel,
   Brezis and Hélein). A Levenberg–Marquardt iteration moves the points
   there, one Laplace solve per trial. On a disc the four points land at
   0.850 of the radius on both mesh sizes tried, the value that energy
   gives for a disc, (3/11)^(1/8).
4. *Trace.* The lines leave a singular point at the angles
   φ = 4/(4 − k) · (c + m π/2), c the regular part there: three lines 120°
   apart for index +¼, five for −¼. They follow the field by midpoint
   steps of half a mesh size until they meet the wall or another singular
   point (caught within two mesh sizes); a line longer than four
   perimeters is refused, so none spirals. A corner with m ≤ 0 sends
   1 − m lines of its own (two from a re-entrant corner).
5. *Layout.* Lines, wall and crossings form a planar graph. Its faces are
   the patches; a face without four corners refuses the layout.

**Sources** (papers only, no code read): Kowalski, Ledoux, Frey, A PDE
based approach to multidomain partitioning and quadrilateral meshing
(21st International Meshing Roundtable, 2012); Fogg, Armstrong, Robinson,
Automatic generation of multiblock decompositions of surfaces (IJNME 101,
2015); Viertel and Osting, An approach to quad meshing based on harmonic
cross-valued maps and the Ginzburg–Landau theory (SIAM J. Sci. Comput.
41, 2019, [arXiv 1708.02316](https://arxiv.org/abs/1708.02316)); Bunin, A
continuum theory for unstructured mesh generation in two dimensions
(CAGD 25, 2008); Bethuel, Brezis, Hélein, Ginzburg–Landau Vortices
(1994). For the medial axis layouts: Tam and Armstrong, 2D finite element
mesh generation by medial axis subdivision (1991); Price, Armstrong and
Sabin (1995). **Opened:** the abstract page of Viertel and Osting, and
the search results that confirm the other titles. **Not opened:** the
full texts. The formulas of steps 1, 3 and 4 were derived for this note
from the statements above and checked by numbers: the count on ten
sections, the disc radius on two meshes, the wall alignment within 4°.

**Benchmark** (ALG-16). Ten sections, three layouts each: the cross
field (graphics candidate), the template catalogue (the O-grid as
proposals place it today, ring corners on the diagonals and the core half
way in; one block for four sharp corners; the triangle split for three),
and a medial axis layout (classical alternative). Each layout becomes a
straight duct of that section (`block::section::extrude`, 48 cells
around, two layers), gridded, smoothed by the variational smoother and
measured like any block topology. Run:
`cargo run --release -p mesh-algorithms --example section_layout_benchmark [-- DIR]`
(45 s; with DIR a picture of every layout).

![The thirty layouts](../docs/figures/research/section-layouts.png)

Blocks / smallest scaled Jacobian / largest non-orthogonality of the
smoothed grid. No layout has a folded corner.

| Section | Singular points | Cross field | Catalogue | Medial axis |
|---|---|---|---|---|
| disc | 4 at 0.850 R | 5 / 0.85 / 12.1° | 5 / 0.82 / 15.8° | 12 / 0.85 / 11.1° |
| square | 0 | 1 / 1.00 / 0° | 1 / 1.00 / 0° | 4 / 1.00 / 0° |
| rectangle 3:1 | 0 | 1 / 1.00 / 0° | 1 / 1.00 / 0° | 6 / 1.00 / 0° |
| triangle | 1 at the centroid | 3 / 0.87 / 11.7° | 3 / 0.87 / 11.5° | 3 / 0.87 / 11.5° |
| half disc | 2 | 4 / 0.86 / 12.3° | none (2 sharp corners) | 6 / 0.85 / 11.2° |
| quarter disc | 1 | 3 / 0.86 / 12.2° | 3 / 0.85 / 11.4° | 3 / 0.83 / 13.7° |
| slot 3:1 | 4, inside the end caps | 5 / 0.84 / 13.1° | 5 / 0.63 / 40.3° | 20 / 0.85 / 10.4° |
| ellipse 2:1 | 4, on the major axis | 10 / 0.85 / 16.0° | 5 / 0.76 / 20.9° | 12 / 0.79 / 17.5° |
| rounded square (fillet 0.3 of the half width) | 4, close to the fillets | 5 / 0.84 / 16.7° | 5 / 0.82 / 19.8° | 44 / 0.71 / 19.0° |
| L-shape | 0 | 3 / 1.00 / 0° | none (6 sharp corners) | 9 / 0.71 / 18.8° |

The cross-field layout takes 0.01 to 0.9 s per section.

**Outcome: the cross-field layout is kept.**

- On the sections of the catalogue it gives the catalogue's topology
  (O-grid, one block, triangle split) with the corners where the field
  puts them, and its quality is never below the catalogue's (tested with
  a margin of 0.02). On the slot the catalogue's square core costs 0.21
  of scaled Jacobian and 27° of non-orthogonality; the field stretches
  the core on its own.
- It lays out the sections the catalogue has no entry for (half disc,
  L-shape; any number of sharp corners), which today make a sweep region
  "not blocked".
- The medial axis layouts reach the same quality but need 1 to 9 times
  the blocks, because every branch of the axis and every touching circle
  adds lines (44 blocks on the rounded square). They were built by hand
  here from the axis in closed form; no general medial axis code stands
  behind them, so the comparison is of the best the method gives.
- One section goes the other way: the ellipse 2:1 gets 10 blocks instead
  of the O-grid's 5 (its singular points sit on the major axis and their
  lines cross), at a better quality (0.85 against 0.76).

The measure is the section alone. The rungs of the ladder (BS-32) are
measured when the layout enters the proposals, and BS-25 keeps it only
where no rung gets worse.

**Limits, as built.**

- *Thin rings at small fillets.* The singular points sit about 0.15
  radii of curvature off a curved wall, so a rounded square gets a ring
  only 0.03 half widths thick at its corners. The quality after smoothing
  is good (0.84), but the ring is thinner than an engineer would draw it.
  BS-25 asks for the wall ring from a distance level set and for the
  coarsest layout that keeps the corners; neither is built.
- *No reduction.* The layout is what the lines give (ellipse: 10 blocks).
- *Corners by quarter turns.* A sharp corner counts as one quarter turn,
  none, or one back (re-entrant) by rounding its turning angle; a cusp
  counts as a square corner, and a corner near 45° is a judgement the
  rounding makes silently.
- *One wall loop.* A section with a hole (an annulus, a body in the
  passage) is refused.
- A layout with a face that has not four corners, or with a line that
  does not end, is refused with its reason, so that a caller can fall
  back to the catalogue.

**Read-back of the grids of part 2 by FoehnCraft** (by hand, `foehn mesh
FILE --json`; not in the tests). The confirmed proposals of five scripted
ducts were gridded and read: pipe 960 cells, bent pipe 1,536, reducer
1,728, square to round 1,104, mitred square elbow 480. All cells are
hexahedra, no inverted face, no warning, every cell closed to 1e-16, the
cell volumes sum to the volume inside the boundary; largest
non-orthogonality 8.2°, 8.3°, 8.2°, 29.5° and 30.7°.

Not built in this part: the layout inside `block.propose` (the sweep
takes sections with four sharp corners or none today, so it needs anchors
for any corner count and inner vertices that follow a changing section),
the wall ring, the reduction, sections with holes.

### Step 1a, part 3, continued: the cross-field layout in the proposals

`block.propose` now offers the layout of part 3 as `cross_field`, beside
the two templates, for every pipe region whose sections keep their sharp
corners.

![Four proposals with the cross-field layout](../docs/figures/research/cross-field-proposals.png)

**Stations with any number of sharp corners.** The sweep stations
(`fields::sweep::skeleton`, option `any_corners`) no longer refuse a
section with another number of sharp corners than four or none, as long
as the number is the same at every station. Each station's loop has
*anchors*: its four ring corners as before, or its sharp corners, numbered
alike from station to station (the turn of the numbering that keeps them
nearest to the station before). The sweep fill of `--mesher auto` still
takes four corners or none; its section grid has no other form.

**Carrying a layout.** A wall vertex is a loop parameter between two
anchors, as before, now for any number of anchors. An inner vertex of a
template stays what it was (a share of the way from the section's centre
to a wall vertex). An inner vertex of a cross-field layout (a singular
point, a crossing) has no wall vertex to hang on, so it is carried by its
**mean value coordinates** in the loop: weights of 128 points of the loop
(the same loop parameters at every station) that give the vertex as their
weighted mean. ALG-16 for this choice:

- *Graphics candidate:* mean value coordinates (Floater, Mean value
  coordinates, CAGD 20, 2003; Hormann and Floater, Mean value coordinates
  for arbitrary planar polygons, ACM TOG 25(4), 2006). Closed form, smooth
  in the point and in the polygon, valid for a polygon that is not convex,
  and the same weights give the same place in any affine image of the
  section.
- *Classical alternative:* the template rule above. It needs a vertex
  under a wall vertex of a star-shaped section, which a singular point of
  a half round or an L-shape is not. A third way, harmonic coordinates
  (Joshi et al. 2007), needs a Laplace solve per station and was not
  built.
- *Benchmark:* on a half-round duct that turns 90° while its section
  shrinks by 30 %, every singular point sits at the image of its place in
  the first section within 1e-9 of the radius at every block station; the
  L-shape (not convex) is carried and grids at 1.00. The templates keep
  their rule, so no number of the ladder below moved.
- *Outcome:* kept for the cross-field layout. The papers' full texts were
  not opened; the formula is the tangent half-angle form with signed
  angles, tested for giving the point back, weights that sum to one,
  affine images and a polygon that is not convex.

**Curved lines.** Beside a curved wall the lines of the field bend with
it: the line between the two singular points of a half round bows by a
twelfth of its length. Such a line becomes a curved block edge: seven points
of it at equal arc length are kept by their mean value coordinates, like
the inner vertices, and the edge is the spline through their images at
each block station. A line that leaves its chord by less than a
thousandth of it stays a straight edge (all lines of the L-shape). With
the chords instead of the curves the blocks under a curved wall are
thicker in their middle than the field made them, and the trial grids
measure it: half-round duct 0.769 with chords and 0.847 with the curves,
slot 0.725 and 0.804, the cross-field layout of a round pipe 0.753 and
0.850. The largest non-orthogonality of these grids rises by 3° to 4.5°,
to 9.5° to 11.4°.

**Which layout is recommended** (maintainer card of 2026-12-14: "best
measured quality", chosen over "template first" and "cross field first";
BS-30). Every layout a
region can have is carried and measured on the trial grid, and the one
with the best smallest scaled Jacobian is recommended. The layouts come in
the order of the catalogue, and a later one must be better by more than
0.05 to take the place of an earlier one. The report lists every layout
with its numbers (`tried`), and the picture names the others with what
they reached. A layout chosen by name (`mesher.layouts`) is taken as
chosen and nothing else is measured.

The ladder, 16 cells around, smallest scaled Jacobian and largest
non-orthogonality of the trial grid:

| Duct | Template | Cross field | Recommended |
|---|---|---|---|
| straight round pipe | `ogrid` 0.808, 8.2° | 0.850, 9.5° | `ogrid` (inside the margin) |
| round pipe with a 90° bend | `ogrid` 0.806, 8.3° | 0.843, 9.6° | `ogrid` (inside the margin) |
| reducer | `ogrid` 0.808, 8.3° | 0.845, 9.5° | `ogrid` (inside the margin) |
| square to round | `ogrid` 0.707, 24.2° | none: the field of the square end has no singular point, that of the round end four | `ogrid` |
| square duct with a mitre bend | `h_block` 0.703 (`ogrid` 0.302) | the same one block | `h_block` |
| T-junction, three square arms | `h_block` 1.000 | the same one block | `h_block` |
| slot 3:1 | `ogrid` 0.499, 44.5° | 0.804, 10.0° | `cross_field` |
| half-round duct | none | 4 blocks, 0.847, 11.4° | `cross_field` |
| half-round duct with a 90° bend | none | 20 blocks, 0.846, 11.4° | `cross_field` |
| quarter-round duct | none | 3 blocks, 0.855, 13.2° | `cross_field` |
| L-shaped duct | none | 3 blocks, 1.000, 0° | `cross_field` |

So no rung of the ladder got worse (BS-25): every hand-blocked duct keeps
its layout and its numbers, and five ducts that had a poor layout or none
are blocked. On a round pipe the cross field's O-grid, with its curved
core edges, measures 0.04 above the template with a third fewer cells and
1.3° more non-orthogonality. That is inside the margin, so the pipe keeps
the blocking of its hand template, also at 24 and 32 cells around (the
cross field ahead by 0.041, 0.037 and 0.031 on the straight pipe, by
0.038, 0.035 and 0.029 on the bent one). The margin is what decides
here; without it the pipes would change their blocking for a gain an
engineer would not see.

**Wall spacing.** With a wall spacing asked for (`first_height`), a block
edge has it at every end that has a wall across it: the end on the wall
of an edge that runs into the section, both ends of an edge from wall to
wall (the two lines from the re-entrant corner of an L), and the end in a
sharp corner of an edge along the wall (the corner's other wall is across
it). The templates needed the first case only. The spacing is set on the
block edges; between two of them the first cell follows the thickness of
the block. The proposal therefore measures what the trial grid reached
(`gate.wall_spacing`: asked, median, largest), and the picture says it
when a wall cell is more than 1.5 times as tall as asked. For 0.005 on
these ducts: L-shape 0.0056 median and 0.0064 largest, round pipe with
the template 0.0061 and 0.0061, half round 0.0052 and 0.0098 (under the
arc, where the block is 2.3 times as thick in its middle as at the
singular points), slot 0.0089 and 0.0098 (the ring is 2.8 times as thick
along the flat sides as at the singular points beside the round ends).
The cross field puts its singular points close to a curved wall, so its
rings vary more in thickness than those of the templates. This is a
limit of this step, named below.

**Read-back by FoehnCraft** (by hand, `foehn mesh FILE --json`; not in
the tests) of the five new grids: half-round duct 475 cells, with the
bend 779, quarter-round duct 432, L-shaped duct 192, slot 504. All cells
are hexahedra, no inverted face, no warning, every cell closed to 1e-16;
largest non-orthogonality as FoehnCraft measures it 12.0°, 12.0°, 13.6°,
0° and 28.9°.

Times: 2.3 to 5.2 s per proposal of these ducts (3.8 s for the straight
pipe, where two layouts are now measured, as before).

**Limits.** The sharp corners must stay the same along the pipe (a square
that rounds off keeps the O-grid; any other change is not blocked, with
the reason). The layout is made on the first section. Corners are matched
from station to station by distance, which a section that twists by half
a side between two stations would break. The wall spacing holds on the
block edges and follows the thickness of the block between them (above):
exact spacing along a curved wall needs either the spacing set on every
grid line by the grid generator or a wall ring of constant thickness (the
wall ring from a distance level set of part 3), a choice for the next
step. The maintainer chose the spacing on every grid line (decision card,
2026-12-14, 12:46 Vienna); it is built in part 5 below, and the numbers
above are those of the grids before it. The thin ring at small fillets and the missing reduction of part 3
remain.

### Step 1a, part 4: a closed tube cut open, and its benchmark

A coil or a ring that closes on itself has no opening, so it has no inlet
and no outlet for the flow potential, and with that no regions and no
sweep stations. This part adds the step that makes such a part an
ordinary pipe: `mesh_algorithms::fields::loop_cut::cut_loop` cuts the
tetrahedral scaffold open at one section of the tube. The two sides of
the section become boundary faces, an inlet where the loop starts and an
outlet where it ends, on the same surface. Algorithm, tests and benchmark
only in its own pull request; `block.propose` uses it from the next
section on.

**Method.**

1. *A seam.* The distance of every node from a seed node along the edges
   of the mesh (Dijkstra 1959) has a front, at half the largest distance,
   that runs both ways round a loop and crosses the tube twice. The
   tetrahedra the front crosses come in connected pieces. A piece is a
   section of a loop when it does not cut the mesh in two, which a count
   decides: walking along the edges with +1 for each crossing upward and
   -1 downward gives every node one number if the piece separates the
   mesh, and a contradiction if a walk can cross it once and come back. A
   part with no such piece is refused as "not a closed tube".
2. *The potential round the loop.* A harmonic function with a jump of
   one across the seam: the Dirichlet energy of the nodal values plus the
   jump is minimised, which is one Laplace solve with the jump on the
   right-hand side, no flux anywhere and one node pinned. In the words of
   the graphics literature this is a discrete harmonic 1-form that is not
   the gradient of a function (Tong, Alliez, Cohen-Steiner and Desbrun,
   *Designing quadrangulations with discrete harmonic forms*, SGP 2006;
   Gu and Yau, *Global conformal surface parameterization*, SGP 2003, use
   the same forms on surfaces). The seam only says where the jump is
   counted: moving it changes the values by a whole number on part of the
   mesh and no level set.
3. *The section.* 24 levels of that potential are looked at, and the
   flattest one (largest distance from its best plane over its reach)
   whose crossed tetrahedra are one piece is taken.
4. *The cut.* Each crossed tetrahedron is split by the section into a
   tetrahedron and a prism, or into two prisms. A prism becomes three
   tetrahedra with the diagonal of each four-sided face through its node
   of the smallest number, so two neighbours cut their shared face alike
   (Dompierre, Labbé, Vallet and Camarero, *How to subdivide pyramids,
   prisms and hexahedra into tetrahedra*, IMR 1999). The nodes on the
   section exist twice, once per side. A cut point stays 5 % of an edge
   away from its ends, so no piece is flat.

After the cut the potential from the inlet to the outlet is the same
harmonic function, so its level sets do not notice the cut: on a torus
the potential of the cut mesh is the angle round the ring within 0.02
(test). The volume is kept to 1e-9, both caps have the same nodes in
space, and a part with an opening or without a loop is refused with the
reason.

**Sources, and what was opened.** The papers above were looked up for
title, authors and venue only; their full texts were not opened. The
jump formulation, the separation count and the prism table were written
here and are checked by the tests (the prism rule on all six numberings
of a prism: same three diagonals, each through the smallest node of its
face, volume kept).

**Benchmark (ALG-16): three ways to choose the section.**
`cargo run --release -p mesh-algorithms --example loop_cut_benchmark`
(20 s) cuts five structured rings of square section, side 1: a torus, a
coil of five lobes that also rises and falls, a ring twice as wide over
a quarter of its loop, a ring squeezed to half its width at one place,
and a long coil with as many tetrahedra as the scaffold of a real coil.
*Harmonic* is the section above. *Front* takes the piece of the distance
front itself, the classical way to find a loop of a shape (a wave from a
seed point). *Spectral* takes a nodal section of the Fiedler vector
(Fiedler, *Algebraic connectivity of graphs*, 1973). Flatness is the
largest distance of the section from its best plane over the section's
side; tilt is the angle between that plane and the plane square to the
centreline.

| Ring | Tetrahedra | Section | Crossed | Flatness | Tilt | Side there / smallest | Time |
|---|---|---|---|---|---|---|---|
| torus | 9216 | Harmonic | 96 | 0.000 | 0.0° | 1.00 / 1.00 (at 278°) | 0.03 s |
| torus | 9216 | Front | 228 | 0.065 | 39.1° | 1.00 / 1.00 (at 91°) | 0.02 s |
| torus | 9216 | Spectral | 114 | 0.017 | 0.5° | 1.00 / 1.00 (at 90°) | 0.02 s |
| coil of five lobes | 9216 | Harmonic | 112 | 0.024 | 3.2° | 1.00 / 1.00 (at 154°) | 0.02 s |
| coil of five lobes | 9216 | Front | 98 | 0.094 | 31.5° | 1.00 / 1.00 (at 95°) | 0.01 s |
| coil of five lobes | 9216 | Spectral | 120 | 0.050 | 3.3° | 1.00 / 1.00 (at 0°) | 0.03 s |
| wide over a quarter | 9216 | Harmonic | 96 | 0.000 | 0.0° | 1.00 / 1.00 (at 161°) | 0.02 s |
| wide over a quarter | 9216 | Front | 300 | 0.123 | 40.9° | 2.00 / 1.00 (at 84°) | 0.01 s |
| wide over a quarter | 9216 | Spectral | 96 | 0.003 | 0.2° | 1.00 / 1.00 (at 181°) | 0.09 s |
| squeezed at one place | 9216 | Harmonic | 96 | 0.003 | 0.0° | 1.00 / 0.50 (at 262°) | 0.02 s |
| squeezed at one place | 9216 | Front | 180 | 0.054 | 34.4° | 1.00 / 0.50 (at 90°) | 0.01 s |
| squeezed at one place | 9216 | Spectral | 96 | 0.004 | 0.0° | 1.00 / 0.50 (at 20°) | 0.23 s |
| long coil of five lobes | 245760 | Harmonic | 466 | 0.011 | 0.2° | 1.00 / 1.00 (at 81°) | 2.16 s |
| long coil of five lobes | 245760 | Front | 384 | 0.014 | 30.3° | 1.00 / 1.00 (at 91°) | 0.59 s |
| long coil of five lobes | 245760 | Spectral | 528 | 0.012 | 0.3° | 1.00 / 1.00 (at 0°) | 3.29 s |

The harmonic section is flat within 0.024 of the side and square to the
centreline within 3.2° on every ring. The front is tilted by 30° to 41°
everywhere (its distance runs along mesh edges and from one point, not
along the tube), crosses up to three times the tetrahedra and lands on
the wide part of the third ring. The spectral section is nearly as flat
and as square (0.050 and 3.3° at worst), since the Fiedler vector of a
ring is close to a harmonic function, but it is one fixed level, and it
costs more: 1.5 to 2 times the harmonic section on the long structured
coil (two runs), and far more on a real scaffold. In a trial of the next step on the
scripted closed coil (a round tube of diameter 1, five lobes, 35
diameters long; scaffold of 268,588 tetrahedra; timers in the code for
one run, not part of the example) the Fiedler vector took 86.9 s (40
rounds of inverse iteration, 40,771 solver iterations), the front 0.19 s
and the harmonic potential 2.0 s (976 iterations), and the harmonic
section was the same with either seam (720 tetrahedra crossed, area
0.7802 against 0.7804 of the fixture's 32-sided section). The whole cut
takes 4 s there.

**Outcome (ALG-16): the harmonic section is kept**, with the front as
its seam. It is the only one of the three whose section is a level set
of the potential the sweep then uses, so the stations next to the cut
are parallel to it. The front alone is too tilted to start a sweep from,
and the spectral section brings nothing the harmonic one lacks at many
times the cost. Both stay in the code as the benchmark's alternatives.

**Why not a distance skeleton.** The draft of BS-34 named the distance
skeleton for tube-like parts without openings. Sections square to a
skeleton cross each other on the inner side of a tight bend; level sets
of one harmonic function never cross. And the cut makes the closed tube
a case of the pipe route that is already measured on the ladder, with
nothing new after the cut except that the blocks have to close.

**Limits.** One loop: a part with two loops (a ring with a bridge) is
cut at one section and keeps its other loop, which the regions will not
see as a pipe. The section is the flattest of 24 levels, with no search
between them. The seam depends on the numbering of the nodes (the seed
is the first node); the section does not.

### Step 1a, part 4, continued: blocks that close on themselves

`block.propose` now takes a part without openings when it is one closed
tube. `kofl mesh coil.stl plan --mesher block --plan` with a patch map of
walls only (`patch.propose` writes it for a bare STL) proposes one pipe
whose last blocks end on its first.

![The proposal of a closed coil](../docs/figures/research/closed-coil-proposal.png)

**From the cut to the blocks.**

- *Regions.* `regions::analyse` (option `closed_loops`, on for
  proposals) cuts the scaffold of a part without inlet and outlet with
  `cut_loop` and solves the wall distance and the potential on the cut
  mesh. A closed surface without a handle cannot be a tube round a loop
  (its vertices less half its facets are 2 per shell); such a part is
  refused before the scaffold is built, with what to do.
- *Stations.* `fields::sweep::skeleton` (option `closed_loop`) marks a
  region that runs from one side of the cut to the other as closed. Its
  last station is the first once more, loop and anchors, and neither is
  put into a plane, since the section is no end of the part.
- *The frame of a round section.* The ring corners of a round section
  come from a frame carried along the stations without twist. Round a
  loop that does not lie in a plane such a frame comes back turned (the
  holonomy of the curve). The turn is taken back evenly along the
  stations, so the O-grid meets itself. On the scripted coil the turn is
  175° over 360 stations, half a degree per station.
- *Sections with sharp corners* need no frame: their corners are matched
  from station to station. If they come back on other corners (a square
  tube twisted by a quarter turn round its loop), the region is not
  blocked and says so.
- *Blocks.* `block::propose::carry` leaves out the block station at the
  end of a closed sweep; the blocks of the last segment take the
  vertices of the first station. There are no start and finish patches.
  The turn of the path is measured across the cut, so the segments
  beside it are as long as the others (a torus: twelve segments of 30°).

**Measured** on the scripted coil (a round tube of diameter 1 along a
closed curve of five lobes that rises and falls, 35 diameters long, 32
sides, 15,360 facets): one region, 29 segments, 145 blocks, O-grid
recommended with the quality of the pipe template (smallest scaled
Jacobian 0.806, largest non-orthogonality 8.6°; the straight pipe has
0.808 and 8.2°), cross-field layout 0.843, volume 1.9 % under the
scaffold's (16 straight cells around a circle). The proposal takes 30
to 35 s: scaffold 18 to 21 s, cut and fields 6 s, blocks and gate 4 s.
Confirming and gridding takes 2 s.

**Read-back by FoehnCraft** (by hand, `foehn mesh FILE --json`; not in
the tests): 8,112 cells, all hexahedra, one boundary (`walls`, 2,704
faces), no inverted face, no negative volume, no warning, every cell
closed to 1e-16, largest non-orthogonality 8.6°.

**A bug found on the way.** The last station of every sweep took its
direction from the way from the first station to the last. Round a loop
that way is nothing; at the end of a pipe that turns back past its start
it points against the flow, which turned the last loop over. A round
pipe bent to a hook of 270° was not blocked for that reason (every
layout folded in the smoother, after 135 s); it now has the template's
quality (0.806, 55 blocks in 11 segments, 6 s). The direction is taken
from the station before. Bends up to 90°, which is all the fixtures had,
are not affected. The sweep fill of `--mesher auto` uses the same
stations and has the same fix: it now fills the hook with 20,992
hexahedra from port to port (smallest scaled Jacobian 0.70, no inverted
face, 6 s; by hand, and what it did before the fix was not checked).

**Limits.** The turn of a round section is taken back whole. The O-grid
looks the same after a quarter turn, so at most 45° would do, at the
price of renumbering the layout's vertices where the loop closes: not
built, and not needed at half a degree per station, but a short loop
with a large turn is twisted more. A part with two loops, or a closed
tube with a chamber on it, is cut at one section and blocked as far as
its regions are pipes (tried by hand on a ring with a bulge three times
as wide over 60°: the bulge is listed as a chamber that is not blocked,
the pipe on either side of it is blocked up to its cuts, and the
proposal says it is not a whole blocking; no test). `--mesher auto` and
`regions.propose` do not take a closed tube. A bare STL still needs its patch map (one call of
`patch.propose`); a proposal straight from the bare file belongs to
BS-35.

### Step 1a, part 5: the wall spacing on every grid line

The maintainer chose on a decision card (2026-12-14, 12:46 Vienna) that
the grid generator holds the wall spacing on every grid line, not only on
the block edges, knowing that this changes every block grid a little.
The alternatives on the card were a wall ring of constant thickness and
leaving the grids as they were with the report of part 3.

**Where the spacing was lost.** Measured first, on the trial grids of the
proposals for 0.005 (a pipe of diameter 1): the transfinite interpolation
(TFI) blends the fractions of a block's edges, so a line in the middle of
a block takes the edges' first cell as a share of its own length. Where
a block is thicker between its edges than at them the first cell grows
by that ratio: 23 % on the pipe template, whose ring is thicker in the
middle of each side than at the core's corners, 86 % with the
cross-field O-grid on the same pipe, up to 3.2 times along the flat
sides of a slot with the O-grid. The variational smoother changed these
heights by less than 4 %, because its spacing term takes the TFI grid's
own first cell as the target. So the place to fix it is the TFI.

**Candidates** (ALG-16). The graphics literature that gives the layouts
(cross fields, parameterisations) places nodes by a size field and has
no first cell at a wall; this is classical algebraic grid generation,
where stretching functions along grid lines are the tool (Thompson,
Warsi and Mastin, *Numerical Grid Generation*, 1985, chapter 8; Vinokur,
J. Comput. Phys. 50, 1983). One search found no source that names the
two forms below; both are built here and judged by numbers.

1. *The edges' law on every line.* Each line between edges that carry a
   law with a spacing is spaced by that law for its own length (the
   blend of the edges' fractions, each shifted by what its law changes
   from the edge's length to the line's).
2. *The end cell on every line (kept).* Each line keeps the distribution
   the TFI gave it, mapped by a smooth function t(x) of its fractions,
   t(0) = 0, t(1) = 1, whose slope at an end makes the cell there the
   edges' one (their end cells blended like the node beside the end): a
   cubic (Hermite) whose two end slopes are solved so that the node
   beside an end with the edges' cell goes where that cell asks and the
   node beside an end without one stays where it is, so the line meets
   the block beyond that end as before; softened toward the line as it
   is if it would put nodes out of order. Only ends on a boundary face
   count (the block face across the line is in a patch); clustering
   toward a face between two blocks, or along a wall toward a leading
   edge, keeps the blend. Letting the other end follow (a parabola with
   one slope, tried first) changes the cell there as much as the wall
   cell changes and cost the slot's O-grid 0.09 instead of 0.03.

In both, the nodes slide along the line: on the cubic through its nodes
(Hermite pieces in the chord length with Bessel's tangents, de Boor, *A
Practical Guide to Splines*, 1978, chapter IV), placed by the length
along that cubic, so a line along a curved wall stays on it (within 2 %
of a chord's sagitta on a quarter circle of 12 cells; the cubic's
parameter alone runs 0.6 % fast at its ends, which the length table
takes out). Faces first, then block interiors, each line family once
(twice, alternating, where two directions of a face or block carry a
law). A block whose lines are corrected is interpolated from its faces
as they were before their own correction, then its lines are corrected:
interpolating from the corrected faces and correcting again gives a
different interior than a block split in two at the same place, whose
cut is a face corrected once (2.3e-4 on a split pipe of radius 0.05,
where the grids were the same before).

**Benchmark.** `cargo run --release -p mesh-engine --example
wall_spacing_benchmark` (2 minutes): seven scripted ducts, each layout,
0.005 asked, heights of all wall cells after the variational smoother
(median / largest) and the smallest scaled Jacobian:

| duct, layout | before | 1. law per line | 2. end cell (kept) |
|---|---|---|---|
| pipe, O-grid template | 0.0061 / 0.0061, 0.820 | 0.0049 / 0.0049, 0.811 | 0.0049 / 0.0049, 0.817 |
| pipe, cross field | 0.0093 / 0.0093, 0.858 | 0.0049 / 0.0049, 0.854 | 0.0049 / 0.0049, 0.858 |
| bent pipe, O-grid | 0.0061 / 0.0062, 0.816 | 0.0049 / 0.0049, 0.808 | 0.0049 / 0.0050, 0.814 |
| reducer, O-grid | 0.0061 / 0.0062, 0.818 | 0.0049 / 0.0050, 0.810 | 0.0049 / 0.0050, 0.816 |
| half round, cross field | 0.0052 / 0.0099, 0.832 | 0.0050 / 0.0051, 0.843 | 0.0050 / 0.0051, 0.836 |
| quarter round, cross field | 0.0051 / 0.0059, 0.807 | 0.0050 / 0.0051, 0.813 | 0.0050 / 0.0051, 0.810 |
| slot, cross field | 0.0089 / 0.0098, 0.803 | 0.0050 / 0.0050, 0.799 | 0.0050 / 0.0050, 0.803 |
| slot, O-grid | 0.0122 / 0.0162, 0.646 | 0.0048 / 0.0049, 0.573 | 0.0048 / 0.0049, 0.613 |
| L-shape, cross field | 0.0056 / 0.0064, 0.828 | 0.0056 / 0.0063, 0.825 | 0.0056 / 0.0063, 0.827 |

Both reach the spacing. What decided is what else they change. The law
on every line changes the whole line: a longer line grows faster all
the way out. On the coarse airfoil C-grid of the unit tests (24 cells
round, 12 off the wall from 0.001 to 5 chords) the smallest scaled
Jacobian of the TFI grid dropped from 0.50 to 0.34, and splitting a
block no longer reproduced the grid (the cut gets a fitted two-sided
law, which a whole line then follows: nodes 2.9e-3 apart on a pipe of
radius 0.05, 0.22 chords on the airfoil). The end cell touches only the
ends; with every end that carries a law counted, the airfoil still
dropped to 0.39, because the rows along the airfoil, clustered toward
its leading and trailing edges, were changed too. Counting only ends on
a boundary face leaves the airfoil grids as they were (the smallest
scaled Jacobian of every block the same to three digits at 24, 48 and
96 cells round) and a split pipe grids as the whole again. Splitting the
airfoil's front block moves its interior nodes by up to 5.0e-2 chords,
2 chords from the airfoil where the cells are 1.2 to 2.3 chords tall
(2.2e-3 before): the cut gets a geometric law from the wall cell for its
own length, which is candidate 1 on that one line; the wall nodes stay.
Hence 2, at boundary ends.

Read by FoehnCraft (`foehn mesh`, by hand) after `kofl mesh --mesher
block --plan` and `--confirm` with a first cell of 0.005, the confirmed
grids are all hexahedra without an inverted face, and the largest
non-orthogonality drops where the wall cells were uneven: half round
59.5° to 28.8°, slot 74.8° to 61.1°, pipe 45.5° to 11.2° (the generator
of main against this one, same proposals and cell counts).

The cost is the slot's O-grid, which is not the recommended layout
there: with the wall cells even all round, its thick sides grow faster
toward the core, 0.65 to 0.61. Every other duct changes by less than
0.005, up or down.

The L-shaped duct does not improve: its lines run from wall to wall with
the two-sided law of Vinokur, whose end spacings are slopes, so the
edges themselves have first cells of 0.0057 for 0.005. That is the law,
not the interpolation; a law that hits its end cells is a step of its
own (part 6).

**Limits.** The cell at the boundary holds on every line; the rest of a
line keeps the shape of its interpolated spacing, so the growth away
from the wall differs from line to line by a smooth factor. The coarse
faces of T-junctions are not corrected. A face shared by two blocks is
corrected as the first block that grids it sees its boundary faces.

### Step 1a, part 6: the two-sided law hits its end cells

The maintainer chose on a decision card (2026-12-14, 15:27 Vienna) to fix
the two-sided law everywhere, knowing that every grid with it changes a
little; the alternatives were an exact variant for proposals only and
leaving the law with its report.

**What was off.** The law is Vinokur's two-sided stretching (J. Comput.
Phys. 50, 1983): the end spacings it takes are the slopes of the
stretching function at the ends, and on a strongly stretched edge the
first and last cells come out longer than those slopes: 0.0064 for 0.005
on 16 cells over half a diameter, 0.0095 on 8, 0.0024 for 0.002 on 20
cells over 1 (12 % to 90 % on the edges measured). The topology format
and the tools call the two numbers cell lengths, and the block report
gave the cells the grid got, so the law did not do what it said.

**How.** The slopes are corrected until the cells are the lengths asked:
each slope is scaled by the ratio of the cell asked to the cell made, to
1e-12 of the cell, at most 100 steps (a fixed point). Edges of one or two cells keep the plain law, because two
cells cannot take two free end cells. A block split no longer corrects
the slopes itself: it gives the cut the end cells it measures.

**What changed.**

- The L-shaped duct's wall cells, from wall to wall with this law: 0.0050
  median for 0.005 asked (0.0056 before), 0.0050 everywhere in the
  interpolated grid, up to 0.0055 after the variational smoother (0.0063
  before). The other ducts of part 5 do not use the law and are
  unchanged.
- The channel template with a wall spacing of 0.002 on 20 cells: first
  cell 0.0020 (0.0024), largest growth 1.43 (1.39).
- The airfoil C-grid (clustering along the wall toward the leading and
  trailing edge): the smallest scaled Jacobian of every block within
  0.013 of before at 24, 48 and 96 cells round (NACA 0012 at 24: 0.503
  to 0.492; NACA 2412 at 24: 0.432 to 0.419).
- The multi-element airfoil template chose its spacings on the old law.
  With the cells as asked, the gap between the main element and the flap
  folds in both cases with a flap: the outer lines through the gap get
  last cells 0.0019 instead of 0.0026 to 0.0030, and the flap's convex nose bulges
  past them; giving only the gap's lines their old cells is not enough
  for the case with slat and flap, and the layout optimisation does not
  untangle it. So the template asks for the end cells the old law made
  (`as_tuned`): its grids before the layout optimisation are the same as
  before. The optimisation scales cells now instead of slopes and ends a
  little differently: largest non-orthogonality 59.8, 44.9, 60.4, 62.8°
  (62.0, 45.5, 65.7, 62.7° before), smallest scaled Jacobian 0.47, 0.58,
  0.25, 0.20 (0.46, 0.56, 0.24, 0.21). Spacings chosen for the exact law
  in that template are a step of their own.

### Step 1b, part 1: a sector of a part of revolution, blocked round its axis

Many parts are bodies of revolution, or repeat round an axis, and are
meshed as one sector cut between two planes through the axis, the cut
faces symmetry planes (later periodic ones): a bowl, a combustion
chamber, a wheel passage. Such a sector has no inlet and no outlet, and
until now `block.propose` refused it. It now takes a part whose patches
are walls and two plane symmetry faces that are not parallel
(`mesh_algorithms::block::sector`): the axis is the line the two planes
meet in, and the sector runs from the first face round to the second
through the part. No scaffold and no fields are needed.

**Method.**

1. *Stations.* The half-planes through the axis at equal angles, the
   first and the last in the cut planes. The slice of the wall facets by
   the half-plane at the angle a is the meridional section there: a path
   from the axis back to the axis when the part reaches the axis, a
   closed loop when it does not. The angle round the axis is harmonic, so
   these half-planes are the level sets that a potential between the two
   cut faces would have, without its trouble at the axis (below). A
   vertex closer to a cut plane than 1e-6 of the part's size counts as in
   it, one that close to the axis as on it, and a station in a cut plane
   is sliced a little inside and turned back. An STL holds single
   precision, which puts the vertices of a cut plane on either side of it
   by rounding, more so near the axis; without that rule a slice there
   fell into two pieces (unit test on a turned cylinder sector with
   rounded coordinates).
2. *Anchors.* The two ends on the axis and the sharp corners of the wall
   between them (a turn of more than 30° within 1 % of the perimeter).
   Every station must have as many; otherwise the sections may change
   round the axis (a bowl with bumps on its wall that is no revolution).
3. *Layout.* The layout of the first section, from the template
   catalogue (four anchors: one block) or the cross field (any number,
   BS-25), carried round the axis as along a sweep: the wall vertices by
   their loop parameter between the anchors, the inner ones by their mean
   value coordinates in the section. Block stations come in pairs of
   segments that turn at most 90° together; the cells along the turn are
   counted on the longest path through the stations, the outer arc.
4. *Blocks at the axis.* A block with a side on the axis would lose a
   face there: turned round the axis, that side stays where it is.
   `block.check` refuses such collapsed blocks, and a cell of a solver
   needs a volume. Seen along the axis, a block over a pair of segments
   is a slice of a pie; it is split as a triangle: a kite at the axis
   (the axis edge, a point on each outer station at the fraction f of the
   way out and one on the middle station at f / cos(β/2), β the turn of
   the pair) and two blocks between the kite and the outer side. This is
   the hexahedral split of a triangle that `block::tri_center` already
   makes in a section (BS-20); f is the core fraction of the O-grid
   (0.5). Every cell is a hexahedron, the edges round the axis are arcs
   through the stations, and neighbouring kites share their edges.

**Benchmark (ALG-16): stations from the angle against the potential.**
The route of step 1a would take the two cut faces as an inlet and an
outlet and sweep between them along the level sets of the flow
potential. On a scripted bowl sector of 45° (radius 4, depth 2, a head,
a liner, a crown and a floor, every section with six sharp corners), by
its own route and by that of step 1a with the cut faces as inlet and
outlet, at the default 16 cells around a section:

| Bowl sector | Route | Time | Regions | Blocked | Smallest scaled Jacobian | Largest non-orthogonality | Volume |
|---|---|---|---|---|---|---|---|
| plain | sector (half-planes) | 0.16 s | 1 | 8 blocks, all | 0.61 | 16.9° | -0.5 % |
| plain | potential (step 1a) | 3.7 s | junction 67 %, body in the flow 33 % | nothing | | | |
| bumps on the wall | sector (half-planes) | 0.21 s | 1 | 8 blocks, all | 0.59 | 18.2° | -0.6 % |
| bumps on the wall | potential (step 1a) | 4.4 s | junction 64 %, body in the flow 36 % | nothing | | | |

The two cut faces meet along the axis, so the inlet and the outlet
touch there: the potential jumps from 0 to 1 across the axis, every
level set runs into it, and the skeleton sees a junction and a body in
the flow where there is one sector. The angle round the axis is the
potential such a sector would have without that seam, and it needs no
scaffold. **Outcome: the half-planes are kept** for a part that is one
sector. The potential stays the route of parts with openings.

**Collapsed blocks or the split.** A block that degenerates to a prism at
the axis (two of its vertices the same) is how a structured mesh of a
revolution is often built, and what the draft of BS-24 named (a wedge
piece). It needs the block model, the grid generator and the solver to
take faces of no area; `block.check` refuses them today. The split needs
none of that, costs two blocks per block at the axis, and keeps every
cell a hexahedron: it is kept, and BS-24 says so (requirements v1.18).

**More numbers.** The bowl with bumps and a wall spacing of 0.01 (growth
1.2): 5,584 cells, smallest scaled Jacobian 0.59, largest
non-orthogonality 49° on the trial grid, wall cells 0.0098 median and
0.0127 largest, volume -0.6 %; FoehnCraft reads the grid back as 5,584
hexahedra with no inverted face, largest non-orthogonality 64.0° and no
face above 70° (by hand). Counting the cells along the turn on the path
of the section's centroid instead of the outer arc gave one cell per
22.5° at the rim, -2.4 % of the volume and faces of 76°. The same bowl
with a fillet of radius 0.5 between its floor and its wall is not
blocked: its cross field leaves a patch with 10 corners, and the report
says so.

**Limits.** A section that rounds off at a fillet has no layout yet: the
singular points of its cross field sit beside the fillet; the wall ring
from a distance level set (BS-23) is the next step. Only a part that is
one sector between two symmetry faces in two planes: a half model (both
cut faces in one plane), a full revolution, periodic cut faces (BS-26)
and a revolved region inside a larger part (a chamber with a pipe) are
not taken yet; `regions.propose` and `--mesher auto` do not know
sectors. The sections must keep their number of sharp corners round the
axis. With a wall spacing the cells grow by up to 3.8 from one to the
next (above); where that happens has not been looked at yet.

### Step 1b, part 2: rounded sections of a sector

A bowl is rarely sharp where its floor meets its wall: a fillet rounds
the corner, and part 1 then found no layout (its cross field left a patch
of 10 corners). A rounded corner now counts as a corner of the section,
and the layout is made as if it were sharp; a second layout lines the
wall with a ring of thin blocks, for the cells a wall spacing asks for.

**Method.**

1. *Soft corners* (`block::sector`, `corners_at`). Beside the sharp
   corners (part 1), a stretch of the wall that turns by more than 60°
   within 5 % of the perimeter on either side of a vertex is a corner too,
   with its anchor at the vertex where half of that turn is reached. It is
   not one where a sharp corner in reach explains the turn (the turn of
   the stretch less that of the sharp corner is 20° or less), and a sharp
   corner within a soft corner's reach is part of it, not a second
   anchor, except an end on the axis. A fillet in 8 facets of 11° each is
   one anchor in the middle of its turn on every station (unit test with
   fillet radii 0, 0.2 and 0.5).
2. *Laid out sharp* (`block::propose`, `sharpen`; replaced in part 5 by
   corners of the field on the rounding itself). The section is laid
   out with each rounded corner replaced by the point where the straight
   runs on either side of it meet: from the anchor the walk goes back and
   on while consecutive pieces of the wall turn by more than 3° (at most
   half way to the next corner), and the runs leave the fillet in the
   directions of the first straight pieces. The cross field of that
   section has the corners of a sharp one (the bowl's six), and its
   layout is carried to the real wall by the loop parameter between the
   anchors, as every layout is. Before the section is sharpened its
   pieces shorter than 1e-3 of the perimeter are dropped: a half-plane
   that cuts a curved wall through a facet edge leaves a piece of a
   ten-thousandth in any direction, which took the direction of a run.
3. *No wall spacing along a rounded corner* (`carry`). A sharp anchor
   gets the wall spacing along the wall, so that the cells across the
   corner are as small as those against it. Along a rounded corner that
   clustering is wrong: the corner is no edge, and the cells crowd on the
   fillet in a fan (smallest scaled Jacobian 0.03 on the rounded bowl).
   The plain layout keeps the spacing at sharp anchors only.
4. *A ring along the wall* (`cross_field_ring`, BS-25). Each wall edge of
   the layout, except a side on the axis, gets a block between the wall
   and a copy of the edge moved in along the inward mitre by 0.3 of the
   distance from a wall node to its nearest other node; a node at the end
   of the side on the axis slides along the axis instead. The blocks of
   the layout keep to the inside of the ring. The inner side of a ring
   block takes the cell law of its wall side, so that the lines across the
   ring stand on the wall; with even cells inside and clustered ones at
   the wall the smoother folded the ring (10 minutes of trial grid and no
   result). Close to the wall the ring is the distance level set of
   BS-23; at a reentrant corner it is cut off along the mitre, not
   rounded.
5. *Which one is recommended* (`block_propose`, BS-30). Both are trial
   gridded. With a wall spacing asked, a layout whose tallest wall cell is
   smaller than the other's by more than a factor of 2 is recommended
   whatever the scaled Jacobians; otherwise the best scaled Jacobian is,
   as before. The wall cell height is now measured normal to the wall
   (the lift of the first node off the wall, along the normal of the wall
   quad), not along the grid line, which leans on a fillet.

**Benchmark (ALG-16): the plain layout against the ring.** The scripted
bowl sector of part 1 (45°, radius 4, depth 2), its floor-to-wall corner
sharp or rounded, at the default 16 cells around a section, and with a
wall spacing of 0.01 (growth 1.25, the default). Smallest scaled Jacobian of the trial
grid, tallest wall cell when a spacing is asked:

| Bowl sector | Plain cross field | Ring | Recommended | Time |
|---|---|---|---|---|
| sharp corner | 0.61 | (none: no rounded corner) | plain | 0.15 s |
| fillet 0.5 | 0.57 (volume -3.7 %) | 0.44 | plain | 2 s |
| fillet 0.5, wavy wall | 0.53 | 0.36 (flagged) | plain | 2.9 s |
| fillet 0.2 | 0.59 | 0.54 | plain | 0.3 s |
| fillet 0.5, spacing 0.01 | 0.31 (flagged), 0.219 | 0.49, 0.020 | ring | 25 s |
| fillet 0.2, spacing 0.01 | 0.59, 0.216 | 0.49, 0.020 | ring | 9 s |
| sharp corner, spacing 0.01 | 0.61, 0.0117 | (none) | plain | 2.4 s |

Before this step a rounded bowl was not blocked at all. Without a wall
spacing the plain layout is better and is recommended. With one, its
cells on the fillet stand 22 times taller than asked: the layout's
blocks reach the fillet with a corner, not with a side, so no block edge
there carries the wall law, and the spacing on every grid line (part 5)
works only between the ends of block edges that do. The ring puts a
block side along every piece of the wall: its wall cells are 0.0095 in
the median and 0.020 at the tallest, which sits at the convex sharp
corners of the rim (r = 4), where the mitre lengthens the ring.
**Outcome: both are kept,** the ring as a named alternative that is
recommended by the rule of step 5.

**Bugs the tests found.** The end of a ring line at an axis copy was
drawn to the section's centre (block 16 not right-handed: the unit test
fails without the fix). At a convex corner the inner line of the ring ran
back behind its copies (folded cells on a rounded square): it is now cut
between the copies. Without the wall spacing at the rounded anchor the
ring's last cells there were coarse, and the grid's own crease (wall
quads meeting at more than 30°) snapped a wall node onto the STL's 32°
crease between fillet and cone: the ring keeps the spacing at rounded
anchors, the plain layout does not.

**Read back.** The bowl with a fillet of 0.5 by the commands of recipe
190 (patch map from `patch.init`, `patch.set_role` and two
`patch.select_plane`, then `--plan` with a wall spacing of 0.01 and
growth 1.2, then `--confirm`): 22 blocks, the ring recommended (0.46,
wall cells up to 0.0224; the plain layout 0.28 with wall cells up to
0.199), proposal 43 s, grid 8 s, 9,536 cells. FoehnCraft reads it back
as 9,536 hexahedra with no inverted face, largest non-orthogonality
48.5° and no face above 70°, volume -0.5 % (by hand). Six cells have a
skewness above 0.9 (largest 0.98): at the axis end of the cone, on the
middle station, where the ring's block on the axis is split into a kite
and two blocks; the sharp bowl by the same commands has none (largest
0.68). The cells grow by up to 7.6 from one to the next at the reentrant
corner of the rim, where the ring is cut off along the mitre.

**Limits.** The ring lines the whole wall, not only the fillet: on the
bowl it costs about 0.1 of the scaled Jacobian where no spacing is asked,
and it is not offered for sections without a rounded corner. Its wall
cells at convex sharp corners are up to twice as tall as asked; at its
reentrant corners the cells grew by up to 7.6 (above), and the kite of
its block on the axis was skewed (above): both are the subject of part
3. A section that rounds off
completely (a thin disc with a half-round rim: two soft corners that
meet) still has no layout, and the report says why
(`ducts::half_round_rim_sector`; blocked since part 5). The ring is offered in sectors only;
the sweeps of step 1a do not find rounded corners in their sections yet.

### Step 1b, part 3: cell sizes where the ring meets the axis and at its corners

The read-back of part 2 left two findings on the bowl with a fillet and
a wall spacing of 0.01: six cells with a skewness above 0.9 where the
ring's block on the axis is split, and cells 7.6 times the volume of
their neighbour at the lip of the bowl. Both come from cell sizes that do
not fit across a block edge, not from the layout.

**What skewness measures here.** FoehnCraft (as every finite-volume
solver) takes the distance from a face's centroid to the point where the
line through its two cell centroids crosses the face, over the distance
of the two centroids. For thin layer cells of thickness t and width w
whose thickness changes by a share c across the width, the centroid lies
c·w/12 off the middle of the width and the two centroids are t apart: a
skewness of (w/t)·c/12. A layer 30 times wider than thick that is 40 %
thicker on one side is skewed by 1. The corner averages KoflCraft used
for its non-orthogonality do not see this (they stay in the middle), so
the gate now measures skewness between the centroids of the volumes and
of the face areas (`quality3d`, `max_skewness`; the same number
FoehnCraft's reader reports, 0.325 for 0.3253 on the bowl below) and the
picture names it above 0.9.

**Causes and changes** (`block::propose`).

1. *The ring was thicker in the middle of a block than at its ends.* The
   inner side of a ring block was drawn between the copies of its two
   wall vertices on the section made sharp. Where the wall side holds
   half a fillet (the cone's block: the cone and the fillet up to its
   anchor) that line is a chord, 1.8 times the ring's depth off the wall
   where the fillet starts. The inner side is now the wall side moved in
   by the ring's depth: 15 points at equal steps of the loop parameter,
   each off the wall along the wall's normal there (one-sided at the
   ends, so a corner does not tilt it), a point dropped where it would
   fall behind the one before it or beyond the end of the side (inside
   a reentrant corner the moved wall overlaps itself). The ring's cone
   block is 0.103 to 0.118 thick along its lines (0.104 to 0.172 before).
2. *Even cells left the ring's inner corner at the lip.* The ring's
   inner sides take the cell law of their wall sides, so at the copy of
   a sharp corner they end with the wall spacing. At a corner where the
   wall turns away from the section (the lip) two more lines leave that
   copy into the section, and they had even cells: a cell of 0.1 beside
   one of 0.01. A line that leaves the copy of a sharp corner between
   two walls now starts with the wall spacing (not the line to the
   corner itself, which starts with it at the wall, nor the ring's inner
   sides).
3. *The kite at the axis had two wide cells beside a side of twenty.* A
   block with a side on the axis is split into a kite and two blocks
   (part 1). The kite ended at half of each side that leaves the axis,
   with as many cells along a side as across the turn (2 here), and the
   rest of the side took half of the side's cells with its wall law
   squeezed into that half: on the bowl, cells of 0.6 in the kite beside
   cells that grow by 1.46 from 0.01. Where a wall spacing from another
   wall crosses the kite (32 layers 0.017 thick from the bowl's side
   wall cross the block between the cone and the lip, whose side on the
   axis is 0.54 long and its far side 1.44) those wide wedge-shaped
   cells are skewed. The kite now takes the first cells of a side, as
   many as it has across the turn: it ends at the share (cells across
   the turn)/(cells of the side), never beyond the core fraction, and
   the rest of the side keeps the other cells. A rest that ends with the
   wall spacing starts with the kite's cell length (the two-sided law of
   part 6). With no wall spacing and a side of 4 cells the kite is where
   it was (half the side).

**Benchmark (ALG-16): the kite at a fixed half against the kite of the
first cells,** with changes 1 and 2 in both columns' "after". The bowl
sector of part 2 (45°, radius 4), wall spacing 0.01, growth 1.2, default
16 cells around; trial grid after the variational smoother. Skewness and
growth as the gate reports them, volume ratio and faces above 0.5 from
the same grid, before | after:

| Bowl sector | Layout | Cells | Scaled Jacobian | Skewness | Faces above 0.5 | Growth | Volume ratio |
|---|---|---|---|---|---|---|---|
| sharp corner | cross field | 5,056 \| 6,928 | 0.61 \| 0.61 | 0.68 \| 0.22 | 53 \| 0 | 3.6 \| 1.9 | 4.0 \| 2.0 |
| fillet 0.2 | ring | 9,536 \| 11,984 | 0.46 \| 0.46 | 0.91 \| 0.33 | 34 \| 0 | 8.8 \| 2.9 | 7.2 \| 2.9 |
| fillet 0.5 | ring | 9,536 \| 11,984 | 0.46 \| 0.46 | 0.98 \| 0.33 | 39 \| 0 | 8.9 \| 3.0 | 7.6 \| 2.8 |
| fillet 0.5 | plain (flagged) | 4,432 \| 5,836 | 0.28 \| 0.27 | 0.52 \| 0.34 | | 4.5 \| 4.1 | |
| sharp corner, wavy wall | cross field | 5,584 \| 7,528 | 0.59 \| 0.60 | 1.13 \| 1.17 | 72 \| 28 | 3.8 \| 1.9 | 4.3 \| 2.0 |

The largest non-orthogonality of the ring rises from 48.5° to 50.9°, the
tallest wall cell stays (0.0225 for 0.01 asked), and the proposal of the
bowl with the fillet of 0.5 takes 7 s instead of 22 s (the smoother
starts from a grid that fits). With no wall spacing nothing changes on
these bowls (0.61, 0.59 and 0.57 as in parts 1 and 2; a side has 4 cells
and the kite half of it). **Outcome: the kite of the first cells is
kept;** it costs a quarter more cells, all of them on the sides that
leave the axis, where the wall law had too few.

**Read back.** The bowl with a fillet of 0.5 by the commands of recipe
190: 22 blocks, the ring recommended (0.46, wall cells up to 0.0225;
the plain layout 0.27), proposal 7 s, grid 5 s. FoehnCraft reads it back
as 11,984 hexahedra with no inverted face, largest non-orthogonality
50.9° and no face above 70°, largest skewness 0.325 and no face above
0.9, largest volume ratio 2.76 (by hand).

**Limits.** The bowl with bumps on its wall keeps two faces above 0.9
(1.17, at the floor corner): four cells span the turn of a wall that
waves, so the thin cells at the corner are 40 times longer along the
turn than thick, and uneven by the wave. The picture now says so; more
cells along the turn is the way out today (0.52 at `--level medium`,
11,130 cells; 0.36 at `--level fine`, 14,624), a count along the turn
that follows the wall is not built. At the ring's convex sharp
corners the wall cells are still up to twice as tall as asked. Without
a wall spacing the ring's cells grow by up to 6.5 into the section (one
thin cell beside the plain ones); the plain layout is recommended there.

### Step 1b, part 4: the cut faces of a bare sector

Until here the engineer gave the blocking its sector by hand: two calls
of `patch.select_plane` with a point and a normal each, because a patch
proposal knew planes on the bounding box only and put a cut face at 45°
into the walls. `patch.propose` now finds the two cut faces of a sector
that reaches its axis and writes them as `symmetry_1` and `symmetry_2`
with the role symmetry, one patch per plane (FoehnCraft warns about a
symmetry boundary that is not flat). A bare bowl sector is blocked with
`patch.propose`, one `patch.set_role` for its flat head and
`kofl mesh sector.stl plan --mesher block --plan`; the blocks are the
ones of the map written by hand. The six tests a pair of faces must
pass, the parts each test is there for, the general symmetry search it
was weighed against and the limits (a ring, a half model) are in the
[note on patch proposals](bc-03-patch-proposals.md#the-cut-faces-of-a-sector-2026-12-14).

### Step 1b, part 5: roundings as corners of the section

Part 2 took a fillet for a corner and laid the section out with the
fillet made sharp. That holds for a fillet between two straight walls
that turns by a quarter turn. A re-entrant piston bowl has three
roundings that are none of that: a small one right beside the sharp rim
(no straight run between them), a rounded lip that turns the other way,
and a torus so wide that the wall never turns by 60° within a tenth of
the loop. On such a section (`ducts::reentrant_bowl_sector`, dimensions
made up) part 2 found four corners: the rim stood for its rounding too,
the torus was none. The cross field then left a singular point beside
a rounding it was not told about, within 1.5 of its mesh sizes of the
wall, and the lines from there ran past the corners in slivers: every
layout failed the gate. And a rounding that is just a corner by its turn
in one section and just none in the next changed the number of corners
round the axis, which refused the sector outright.

**Method.**

1. *A rounded corner is a corner of the cross field on the wall as it
   is* (`cross_field`, `Field::with_rounded`; replaces `sharpen`). The
   field is given the point of the wall and the quarter turn it stands
   for (+1 convex, -1 re-entrant), and its wall condition turns by that
   much there, as at a sharp corner. The diffusion start does not see
   the label and leaves the singular point of the smooth wall beside the
   rounding; that point is the corner, so each rounded corner takes the
   nearest singular point of its sign within 5 % of the loop and removes
   it. Measured on an L with its inner corner rounded and on a square
   with rounded corners, radii from 1.3 % to 14 % of the loop: the start
   leaves the point within 2.2 % of the loop of the rounding's middle
   every time. A rounding with no such point beside it (a small one next
   to a sharp corner, whose turn the corner's label already covers)
   takes none, and never the point of another rounding further along:
   that was the failure of the first version, which gave every rounded
   corner its nearest point at any distance. No straight runs are
   needed, so a rounding beside a corner and one that turns by 50° or by
   130° are laid out like a fillet.
2. *Sharp or rounded* (`propose`, `corner_kinds`). A corner of the
   section is rounded when the wall turns, within 5 % of the loop on
   either side (at most half way to the next corner), by more than 20°
   beyond its turn at the point itself; the sign of that turn is its
   quarter turn. The turns are summed along the loop without its pieces
   shorter than a thousandth of it: a slice through two facets of a
   curved wall leaves such a piece beside a facet edge, and counting a
   corner's turn at both ends of it made the sharp corners of the bowl
   "rounded" (a ring where none belongs, and no wall spacing).
3. *A sharp corner keeps its place beside a rounding* (`sector`,
   `corners_at`). A corner where the wall turns by 45° or more at the
   point stands for a quarter turn by itself (the field rounds a
   corner's turn to quarter turns) and is not taken into a rounding
   within reach; the rounding beside it is a corner of its own when it
   turns by 45° or more without the sharp corner's share, and none when
   it turns by less.
4. *A rounding that turns by 135° or more is more than one corner*
   (`corners_at`). A half round is two. Its corners are not guessed from
   the turn but left to the field (5).
5. *The field's corners* (`propose::field_corners`). With the corners so
   far the field is laid on the first section. A singular point closer
   to the wall than 2 of the field's mesh sizes (the loop in 160 pieces)
   is moved onto the wall: the point of the loop nearest to it becomes a
   rounded corner with the sign of the singular point, and the field is
   laid again (at most 8 rounds; a point whose place on the wall is
   within that reach of a corner stays). This is the relaxed singular
   point of Lyon, Campen and Kobbelt (2021), whose layout step may move
   the irregular vertices it was given within a radius, or remove them,
   where the layout gets better or valid at all; here in the one
   direction a section needs: onto the wall. Viertel, Osting and Staten (2019) simplify a separatrix
   partition by collapsing chords and rule this move out on purpose (a
   chord is collapsible only if "no singularity is connected to a
   boundary across any transverse rung", so that the singularity set of
   the field is kept); here the set is what is wrong, because the wall
   was read as smooth where the part has a corner.
6. *The corners are found once and followed round the axis* (`sector`,
   `follow`). The first section gives the corners (3 to 5). In every
   other section a corner it shows itself is the nearest one of its own
   within 5 % of the loop of where the first section has it (closest
   pairs first: a corner may move with the wall), and a corner it does
   not show, or one the field gave, is the point of its loop nearest to
   that place, between its neighbours. A sector is refused only when a
   section has no room for the corners in their order.

**Where the threshold of step 5 lies.** The distance of the singular
points from the wall, in mesh sizes of the field, with the corners of
steps 3 and 4 given:

| Section | Singular points | Wall distance | Taken as corners |
|---|---|---|---|
| half-round rim of a thin disc (radius 0.1, loop 6.5) | two +1 | 0.1 and 0.5 | yes |
| re-entrant bowl, torus (radius 0.8, loop 12.1) | one +1 | 1.4 | yes |
| round section (a pipe) | four +1 | 3.8 | no: the O-grid's |
| half-round section (a D) | two +1 | 4.6 | no |

A singular point sits about 0.15 radii inside a rounding, so 2 mesh
sizes are a radius of about 8 % of the loop: a tighter rounding is a
corner of the section, a wider one keeps its singular point and gets a
block of its own in front of it. No local measure was found that tells
the two apart better; the gap between 1.4 and 3.8 is what the rule
stands on, and the gate measures what comes out.

**Benchmark (ALG-16): the section made sharp (part 2) against corners of
the field on the wall (this part).** Sectors of 45°, default 16 cells
around; "spacing" is a wall spacing of 0.01 with growth 1.2. Smallest
scaled Jacobian of the recommended layout's trial grid, before | after:

| Sector | Corners | Without a spacing | With the spacing | Time |
|---|---|---|---|---|
| bowl, sharp corner | 6 \| 6 | 0.61 \| 0.61 | 0.61 \| 0.61 | 0.2 s, 2.2 s |
| bowl, sharp corner, wavy wall | 6 \| 6 | 0.59 \| 0.59 | 0.60 \| 0.60 | 0.2 s, 2.2 s |
| bowl, fillet 0.5 | 6 \| 6 | 0.57 \| 0.57 | ring 0.46 \| ring 0.46 | 1.6 s, 7 s |
| bowl, fillet 0.2 | 6 \| 6 | 0.59 \| 0.59 | ring 0.46 \| ring 0.46 | 0.3 s, 17 s |
| thin disc, half-round rim | 3 \| 4 | not blocked \| 0.71 | not blocked \| ring 0.71 | 0.2 s, 2.7 s |
| re-entrant bowl | 4 \| 6 | not blocked \| not blocked (0.03) | not blocked \| ring 0.42 | 9 s, 75 s |
| disc with a knife-edge rim | 3 \| 3 | not blocked \| not blocked | same | 0.04 s |

The four bowls of parts 1 to 3 keep their numbers to the third digit
(cells, wall cells, skewness and growth too): on a fillet between two
straight walls the corner on the wall and the corner made sharp give the
same layout. The disc with the half-round rim is one block in its section
(two corners on the half round, on either side of its tip); with the
spacing its ring keeps wall cells of 0.0102 at the tallest for 0.01
asked, where the one block alone has cells 0.39 tall at its corners. The
re-entrant bowl has three blocks in its section and 22 with the ring;
with the spacing the ring's grid is good (0.42; wall cells 0.026 at the
tallest, 11,020 cells), the plain layout is not kept (0.11). **Outcome:
the corners of the field on the wall replace the section made sharp;**
`sharpen` is removed.

**Read back.** The re-entrant bowl by the commands of recipe 199 (bare
STL, `patch.propose`, a wall spacing of 0.05 with growth 1.3): 22 blocks,
the ring recommended (0.47; the plain layout 0.21, flagged), proposal
16 s, grid 14 s. FoehnCraft reads it back as 2,168 hexahedra with no
inverted face, largest non-orthogonality 45.0° and no face above 70°,
largest skewness 0.558 (the gate's 0.558), and a largest volume ratio of
15.5 at one face (mean 1.39) (by hand).

**Two rules that were built and taken out again.** A second pairing pass
gave a rounded corner that found no singular point in reach the nearest
one that brought the index sum closer, however far; and a fallback moved
the nearest three-block singular point onto the wall when the layout
still failed. With either removed every test and every section above
gives the same result, so neither is in the code.

**Limits.** *The default level.* Without a wall spacing the re-entrant
bowl was not blocked when this part was merged: both layouts stayed
under 0.2 (0.03 and 0.01), and `--level medium` or `fine` alone ran the
gate's smoother for more than two minutes. The cause was not the layout
and not the cell counts but the smoother's wall attachment; part 6
below has it, and the bowl is blocked at every level since. *Growth.* The ring is thin where two corners of the layout
lie close (the rim and its rounding are 0.3 apart): beside it the cells
grow by up to 15 from one to the next (12 with the spacing of 0.01,
where the most skewed face is at 0.94 and the picture says so); the
fillet bowls have 3. *One threshold* decides which roundings are
corners (above). *Knife edges.* A corner that turns by nearly half a
turn at one point has no layout: a block corner stands for a quarter
turn. The report says so in those words (`ducts::knife_rim_sector`).
*Sweeps.* Corners of the field and the ring are offered in sectors only;
the sweeps of step 1a do not look for rounded corners in their sections.

**Opened:** the full text of Viertel, Osting and Staten, [Coarse Quad
Layouts Through Robust Simplification of Cross Field Separatrix
Partitions](https://arxiv.org/abs/1905.09097) (2019), and the abstract
page of Lyon, Campen and Kobbelt, [Simpler Quad Layouts using Relaxed
Singularities](https://graphics.rwth-aachen.de/publication/03336)
(Computer Graphics Forum 40(5), SGP 2021). **Not opened:** the full text
of the latter and their Quad Layouts via Constrained T-Mesh Quantization
(2021), on which it builds. No code of either group was read.

### Step 1b, part 6: a rounding beside a sharp edge on a coarse grid

**Finding.** The re-entrant bowl of part 5 was not blocked without a
wall spacing. Measured per block with the gate off, its trial grid is
fine before the smoother: 0.63 for the plain layout (64 cells), 0.59 for
the ring (120 cells), no fold. The variational smoother (the grid the
gate measures) takes them to 0.03 and 0.01 in 3,200 and 7,900 steps.
With wall sliding off it leaves them at 0.63 and 0.51 in 40 and 130
steps; the wall terms make no difference. So the sliding of wall nodes
is what fails, and it fails before the first step: the projection alone
moves the three inner nodes of the block edge on the rim's rounding by
0.31, onto the rim.

**Cause.** A wall node at which the grid's wall quads meet at more than
30° is on a crease, and slides along the feature curve of the wall there
(B2, part 3): the nearest curve within two of its quad edges that runs
along the grid's crease. At the default level a cell is 0.76 long, so
the grid turns by more than 30° at the rounding too, where the wall has
no crease, and the nearest feature curve within 1.5 is the rim, 0.3
away. Two rows of nodes then hold the same curve, the blocks between
them are closed, and the smoother spends its steps on unfolding them.

**Fix.** A node takes a feature curve only when no wall neighbour across
the grid's crease is nearer to that curve (`attach::crease_curve`). A
curve nearer to the next row is that row's, or lies between the two;
pulled onto it, the node would close the cells between them. Such a node
stays where it is, as every crease node without a curve does. Rows that
lie on their crease are not touched: their neighbours across are a cell
away from it.

**Numbers (ALG-16), before | after,** scaled Jacobian of the trial grid
and time of the proposal, both layouts tried:

| Case | Before | After |
|---|---|---|
| Re-entrant bowl, default level | not blocked (0.03, ring 0.01), 9 s | **0.63** (ring 0.53), 1 s |
| Re-entrant bowl, `--level medium` | no result after 130 s | 0.50 (ring 0.52), 1 s |
| Re-entrant bowl, `--level fine` | no result after 130 s | ring 0.50 (plain 0.44), 1.5 s |
| Re-entrant bowl, wall spacing 0.05, growth 1.3 | ring 0.47, 16 s | the same |
| Re-entrant bowl, wall spacing 0.01, growth 1.2 | ring 0.42, 75 s | the same, 79 s |
| Sharp bowl, bowl with bumps, fillet 0.5, fillet 0.2 (default and 0.01) | 0.61, 0.59, 0.57, 0.59 | the same to the third digit |
| Thin disc with a half-round rim | 0.71 | the same |

The grid of the default level, read back by FoehnCraft (by hand): 64
hexahedra, no inverted face, largest non-orthogonality 42.2°, largest
skewness 0.231, largest volume ratio 2.0. The thirteen cases of the
smoother benchmark (`block_smoother_benchmark`, 65 rows) keep every
number.

**Limits.** With a wall spacing the gate still takes 16 to 80 s on this
bowl, and the cells beside the thin ring between the rim and its
rounding still grow by 12 to 15 (part 7 takes that on): the grid is fine
enough there that the rounding is no crease of the grid, so this fix
does not reach it. A row
that is a crease of the grid alone stays where it is; it does not slide
on the rounding. Literature: none needed, the rule is one of nearest
neighbours.

### Step 1b, part 7: cell sizes across and beside a thin wall ring

**Finding.** With a wall spacing the ring of the re-entrant bowl (part
5) passed the gate slowly and with a jump in cell size: 16 s and a cell
15 times its neighbour with a spacing of 0.05, 79 s and 12 with 0.01.
Measured on the block edges and block by block, with the spacing 0.05
and the growth 1.3:

- The ring is 0.092 thick (0.3 of the distance to the nearest node of
  the layout). The edge across it at the rim stands on a mitre and is
  0.151 long. Counted on its own length it takes three cells, and every
  edge across the ring has that count. The grid lines between two such
  edges are normal to the wall, 0.092 long, and take the first cell of
  the edges as it is (the line sliding of the transfinite interpolation
  copies the end cells of a block's sides to the lines between them):
  0.05, 0.028, 0.014. The cells shrink away from the wall, and the
  core's cell beside the last one is up to 0.25.
- The lines that leave the ring into the section had even cells, of the
  plain size, where the wall has no corner.
- The wall between the rim and its rounding is 0.3 long and has the
  twelve cells of the line across the bowl, its opposite side in the
  blocks. With the wall spacing asked at both its ends its cells were
  0.05 at the ends and 0.02 between them: the wall spacing turned round.
  The start grid of the smoother was folded in the block under the head
  (scaled Jacobian -0.05), and the smoother took 5,040 steps to unfold
  it.

**Rules** (`propose::carry`), each with a unit test that fails without
it:

1. *Cells across the ring.* An edge across the ring on a mitre (at a
   sharp corner of the wall) takes no more cells than fill the ring's
   thickness without shrinking: the larger of the count grown from the
   wall spacing over the thickness and the thickness divided by the
   spacing, rounded down. Where the ring has room for the mitre's own
   count (the fillet bowls) the count stays.
2. *Lines that leave the ring.* A line from the copy of a wall vertex
   into the section starts with the ring's last cell where the wall has
   no corner there (at the copy of a corner that turns away from the
   section it starts with the wall spacing, part 3). The cells grow on
   from the ring into the core, with Vinokur's two-sided law where the
   line ends at a wall or at another copy.
3. *No end cell longer than the even cell.* The cell length asked at
   the end of an edge is at most the edge's length divided by its cell
   count, at the station where the edge is shortest. The edge keeps its
   law (now even): an edge without a law switches the line sliding off
   for the lines beside it.

**Tried and dropped (ALG-16).** (a) The first cell on a mitre scaled by
the mitre's slant, so that its height normal to the wall is the spacing:
the lines between take that longer cell as it is, and the wall cells in
the middle of a wall come out 40 % too tall (rim disc 0.0102 to 0.0134,
fillet bowl 0.0096 to 0.0112 in the median). (b) Every mitre counted on
the ring's thickness: the fillet bowls lose a cell across the ring and
their largest growth goes from 2.9 to 4.6. (c) A law turned even where
its end cell is longer than the even cell: the wall cells between two
such sides bulge. (d) Each rule taken out in turn, the re-entrant bowl
with the spacing 0.05 and the growth 1.3 (smoothed trial grid of the
ring; the time is the proposal's, both layouts tried):

| Rules | Scaled Jacobian | Largest growth | Largest skewness | Cells | Median wall cell | Time |
|---|---|---|---|---|---|---|
| none (before) | 0.47 | 15.3 | 0.56 | 2,168 | 0.049 | 16 s |
| **all three** | **0.51** | 9.1 | **0.42** | 2,304 | 0.045 | 4 s |
| without 1 | 0.49 | 4.8 | 0.50 | 2,708 | 0.031 | 3.5 s |
| without 2 | 0.52 | 5.6 | 0.36 | 1,888 | 0.046 | 3 s |
| without 3 | 0.53 | 3.5 | 1.03 | 2,304 | 0.049 | 20 s |

Without rule 1 the wall cells are 0.031 where 0.05 is asked, with 18 %
more cells. Without rule 3 a solver warns about the skewness, and the
proposal takes 20 s. Rule 2 costs at this coarse spacing (more
cells, a larger step in size at one place) and pays at a fine one: with
the spacing 0.01 and the growth 1.2 the grid without it has 0.42 and a
cell 12 times its neighbour, as before, and with it 0.46 and 5.8. All
three are kept.

**Numbers (ALG-16), before | after,** the ring's smoothed trial grid:

| Case | Before | After |
|---|---|---|
| Re-entrant bowl, spacing 0.05, growth 1.3 | 0.47, growth 15.3, skewness 0.56, 2,168 cells, 16 s | **0.51**, 9.1, 0.42, 2,304 cells, **4 s** |
| Re-entrant bowl, spacing 0.01, growth 1.2 | 0.42, growth 12.0, skewness 0.94, 11,020 cells, 79 s | **0.46**, 5.8, 1.09, 13,216 cells, 90 s |
| Bowl with a fillet of 0.5, spacing 0.01, growth 1.2 | 0.458, growth 3.2, skewness 0.33, 11,984 cells | 0.460, 2.8, 0.33, 11,984 cells |
| Bowl with a fillet of 0.2, same spacing | 0.458, growth 3.0 | 0.461, 2.9 |
| Thin disc with a half-round rim, same spacing | 0.707, tallest wall cell 0.0102 | 0.707, 0.0100 |
| Sharp bowl, bowl with bumps, same spacing (no ring) | 0.61, 0.60 | the same |
| Every case without a wall spacing (default, medium, fine) | | the same to the third digit |

The grid of the first row, read back by FoehnCraft (by hand): 2,304
hexahedra, no inverted face, largest non-orthogonality 44.4°, largest
skewness 0.420, largest volume ratio 8.0 (15.5 before). The grid of the
third row: 11,984 hexahedra, 52.4°, 0.326, 2.8, as before.

**Limits.** The largest step in size left on the re-entrant bowl (9
with the spacing 0.05) is where the block under the head ends in a tip
between the rim and its rounding: the tip is 0.15 wide and has the
twelve cells of the line across the bowl, 0.012 each, beside the last
cell of the ring on the rim's mitre, 0.10. It is a property of the three
blocks of this section; a layout with a triangle block or a T-junction
there is not built. With the spacing 0.01 the start grid is still folded
in that block (24 cells on its tip), the gate takes 90 s, and the
smoothed grid keeps a skewness of 1.09, which the picture names. Rule 2
looks at the ring's last cell only, not at the plain cell size it meets:
at a coarse spacing it adds cells that a looser rule would save.

**Literature.** No new source: the rules are the practice of multi-block
structured grids that the cell size is continuous across a block
interface, written for a ring whose blocks are thinner than the layer
stack asked for, with the two-sided law of Vinokur (1983) that the edge
laws already use (`block::distribution`). The graphics literature on
quad layouts (parts 3 and 5) stops at the layout; it sets no cell
sizes.

### Step 1b, part 8: a half model and its axis

**Task.** A part of revolution is often cut by one plane through its
axis, not by two: half a bowl, half a tank. It is the sector of half a
turn, and the blocking of a sector takes any angle. What it lacks is the
axis: the two cut faces of a sector meet in it, the cut face of a half
model is one plane face that holds it somewhere. The axis has to be read
from the walls.

**Method** (`sector::axis_in_plane`). Every normal of a surface of
revolution meets its axis. Two lines with the directions d and n through
the points q and c meet, or are parallel, when d . ((c - q) x n) = 0,
which is linear in the Plücker coordinates (d, q x d) of the first line.
The line that the normals of a surface meet best is therefore an
eigenvector, the fit Pottmann and Randrup (1998) use to tell cylinders,
surfaces of revolution and helical surfaces in scanned points. Here the
line lies in a known plane, which leaves three numbers instead of six: a
direction in the plane (a, b) and the distance k of the line from a
point of the plane. The residual of a facet with the normal n at the
point c is a u.g + b v.g + k N.n with g = (c - p) x n, where u, v span
the plane, N is its normal and p a point of it; k drops out, and the
direction is the eigenvector of the smallest eigenvalue of a 2 x 2
matrix. Three details carry the result:

- *The integral over the facet.* The residual is linear in the point, so
  its square is integrated over a triangle exactly by its three edge
  midpoints. With the facet's centroid alone the axis of a lofted wall
  was off by 7e-5 of the size (the two triangles of a quad lie either
  side of its middle and differ in area on a cone); with the integral it
  is exact to rounding.
- *Which facets are round.* A flat facet of a surface of revolution is a
  chord: its normal lies in the plane through the axis and the middle of
  the facet, and at its corners it points round the axis by half the
  facet's span, one way at one side and the other way at the other. A
  facet counts as part of a surface of revolution about a line when the
  sines of those angles at its corners lie evenly about zero, within 5°
  (`REVOLVED_DEG`), and are spread over no more than 30°
  (`REVOLVED_SPAN_DEG`). A first rule, every corner within 5°, refused a
  cylinder of 36 facets round the circle (6 % of its wall "round"). A
  face square to the line (within 5°) is round about every line along
  it: it counts as round, and not among the walls that can tell where
  the axis is.
- *Bumps, pockets and flat faces.* The fit is repeated without the
  facets that are off the last line by more than 10°, at most 8 times,
  and the line about which the largest share of the wall is round is
  kept. Both halves of that are measured (the half bowl, radius 4;
  angle to the true axis and distance from it at mid height; in
  brackets the share of the walls that can tell):

  | Wall | First fit alone | Repeated, last line | Repeated, best line (built) |
  |---|---|---|---|
  | bowl and a flat plate 2 x 2 | 0.13°, 0.05 (87 %) | exact (88 %) | exact |
  | bowl and a plate 4 x 4 | 1.1°, 0.11 (52 %) | exact (64 %) | exact |
  | bowl and a plate 6 x 6 | 5.2°, 0.08 (20 %) | exact (44 %) | exact |
  | bowl with 8 bumps of 0.15 | 0.008°, 4e-4 (52 %) | 0.03°, 0.063 (49 %) | 0.009°, 0.002 (52 %) |
  | bowl with 7 bumps of 0.15 | 0.007°, 4e-4 (50 %) | 0.004°, 9e-4 (50 %) | 0.007°, 4e-4 |
  | bowl with 8 bumps of 0.3 | 0.02°, 0.0014 (35 %) | 0.004°, 0.0016 (35 %) | the same |

  A flat face that is no part of the surface of revolution pulls the
  first fit off by up to 5° and 3 % of the radius, and the repeats set
  it right to rounding. On a wall that is bumps for half, the repeats
  drift: each drops facets, the rest lean the line a little more, and
  after eight rounds it is 0.06 beside the axis with a share under
  half. Keeping the best line costs one more pass over the facets a
  round. A version that weighs the facets softly first (Cauchy weights)
  gave the same lines as the plain repeats on the plates (five sizes,
  three tilts) and was dropped.

**The rule** (`sector::half_model`, one function for the blocking and
for `patch.propose`). A part with one cut plane is a half model when

1. its walls turn about a line in the plane (the fit finds one: not
   every direction fits alike, as for a ball, and the normals leave the
   plane's direction),
2. at least half of the walls that can tell are a surface of revolution
   about it (`HALF_TURNED`; the share is `AxisFit::turned`), and
3. the cut face lies on both sides of the line: on its shorter side it
   reaches at least half as far out as on the longer (`HALF_REACH`). A
   sector with one of its two cut faces marked fails here.

The sector is then `Sector::half`: the axis, half a turn, starting in
the half of the cut face from which the turn runs through the part. The
blocking of parts 1 to 7 does the rest. `patch.propose` asks the same of
every plane face the whole part lies behind, openings among them (the
cut face of half a tank is bounded by one wall, as a capped opening is),
and proposes the face as `symmetry` when exactly one passes.

**Sections of a wall with no vertex on the axis.** The walls of a
sector have vertices on the axis, since its two cut faces meet there. A
half model from a CAD system has none: the axis is no edge of the part,
and the flat ends are triangulated across it. The slice of parts 1 to 7
needs no change for it: the axis lies in the cut plane, so it crosses
the rim of the cut face inside an edge of the wall, and every station's
path ends there, on the axis to rounding (checked through the command
line with such an STL). A cut of the crossings at the axis, written for
this, changed no result and was taken out again; a full body of
revolution, where the axis runs through the inside of facets, will need
it.

**Benchmark (ALG-16).** The classical way to the axis of a half model
uses the cut face alone: it is the meridional section and its mirror
image, so the axis is its mirror line, one of the two principal axes of
its area moments through its centroid. Both methods on the wall of a
chamber with a bowl (radius 4, 48 facet lines over the half turn, 4,320
facets) and on a can (radius 1); the error is the angle to the true axis
and the distance from it at mid height:

| Half of | Fit to the walls' normals | Principal axes of the cut face |
|---|---|---|
| bowl, sharp or with a fillet of 0.5 | 1e-14°, 1e-15 | 1e-16°, 1e-16 |
| can, height 1.1 diameters | 1e-13°, 1e-15 | 1e-14°, 1e-16 |
| can, height = diameter (the cut face is a square) | 1e-14°, 1e-16 | no direction: the two moments are equal, rounding decides (1.3° here) |
| bowl with 8 bumps of 0.06 (the cut face stays mirrored) | 0.0015°, 6e-6 | 1e-15°, 1e-16 |
| bowl with 7 bumps of 0.06 (a bump in one half of the cut face) | 0.0007°, 4e-5 | 0.13°, 0.018 |
| the same, bumps of 0.15 | 0.007°, 4e-4 | 0.31°, 0.042 |
| the same, bumps of 0.3 (refused: 43 % of the walls) | 0.01°, 2e-4 | 0.51°, 0.067 |

On a cut face that is its own mirror image both are exact. The moments
have no answer on a square cut face, do not say which of their two axes
is the axis, and move with everything that is in one half of the cut
face only: the axis of the bowl with a bump at one side is off by 0.5 to
1.7 % of the radius, 100 to 500 times the error of the fit. They also
say nothing about whether the part is a body of revolution at all (every
mirror-symmetric face has such axes), so the walls must be read in any
case. Outcome: the fit is kept; the moments are not built in. Neither
takes more than a few milliseconds on these walls.

**Each rule taken out in turn** on the final code, and the tests that
then fail (unit: `sector.rs`; engine: `tests/block_propose.rs`;
proposal: `tests/proposals.rs`):

| Change | Fails |
|---|---|
| the residual at the facet's centroid, not its integral | unit (the axis of the lofted bowl and of the coarse disc); proposal (the axis is (-7e-5, 0, 1)) |
| a round facet spans at most 10°, not 30° | unit (half a disc of eight facets is refused) |
| no limit on the span | unit (a flat box becomes a half model) |
| the largest lean at a corner, not the middle of the corners | unit (the disc of eight facets); engine (the half bowl is not blocked) |
| the share 0.3 instead of 0.5; 0.8 | unit (the bowl with bumps of 0.3 becomes a half model; the one with 0.06 none) |
| no share | engine (the bowl with deep bumps is blocked; the head of the half bowl passes as a second cut face); proposal (no `symmetry`) |
| flat faces square to the line counted in the share | unit (a box); engine; proposal |
| no reach of the cut face | unit (the sector of 100° is a half model); engine (a third of the bowl with one cut face marked is taken for a half) |
| the half turn started in the other half of the cut face | unit; engine (no stations) |
| a corner on the axis given a direction round it | unit (the lofted bowl is not round to the last facet) |
| one fit only | unit (the plate); engine (a share in a refusal) |
| the last line, not the best | unit (the bumps of 0.15) |
| `patch.propose`: the part need not lie behind the plane | proposal (the flat of a round shaft becomes a symmetry plane) |
| `patch.propose`: the first face that passes, not exactly one | proposal (the dome with two faces) |
| `patch.propose`: openings are no candidates | proposal (half a tank keeps `opening_1`) |

In `patch.propose` the reach of the cut face decides no case alone (each
end of half a ring fails it, and "exactly one" as well); it is the same
function as the blocking's, where the unit and the engine test read it.

**Numbers** (release build, container; the gate's trial grid unless a
grid is named):

| Half of | Result |
|---|---|
| chamber with a bowl, sharp corners (`bowl_half`, 8 wide, 3,822 facets) | axis to rounding; 16 blocks, 0.78, good, volume -0.5 %, proposed in 0.3 s; confirmed grid of 224 hexahedra read back by FoehnCraft (by hand): no inverted face, largest non-orthogonality 16.6°, largest skewness 0.17, largest volume ratio 2.5 |
| the same, wall spacing 0.01, growth 1.2 | 0.66, 26,880 hexahedra, median wall cell 0.0098, tallest 0.0120, proposal 14 s; FoehnCraft: no inverted face, 47.3°, 0.20, 1.8 |
| the same, turned by 0.7 about (1, 2, 3) and shifted | the same blocks, the axis where it was put |
| the same with eight bumps of 0.06 on the bowl's wall | 74 % of the walls that can tell (89 % of all), 16 blocks, good |
| the same with bumps of 0.1, of 0.25 | refused: 48 %, 23 % |
| the same with a fillet of 0.5 | plain layout 0.70, ring 0.49, 6 s |
| tank with domed ends | 22 blocks, 0.75 (default level, trial volume -11.9 %), 0.79 (medium, -3.2 %), 0.79 (fine, -1.4 %) |
| disc, STL with and without a vertex on the axis (command line) | blocked, the axis that `patch.propose` named |
| disc with 16, 12, 8 flat facets round the full circle | blocked (0.81); read as round for 89 % and not blocked; refused |

**Limits.**

- Half a ring, a half model that does not reach its axis, was not
  blocked when this part was written. `patch.propose` gives it no cut
  face (each of its two end faces lies on one side of the axis, as the
  ends of a pipe bent by half a turn do). With the role set by hand the
  axis is found, and then a square section failed where a station falls
  on a facet line ("does not have the corners of the first one in their
  order": a closed loop starts at a point that depends on rounding), and
  a round one had no layout (no corners). Both are lifted in part 9.
- One number, 50 %, decides. A bowl whose bumps cover half its wall is
  refused (48 % with bumps of 0.1, 23 % with 0.25) although the sector
  code blocks it well once it has the axis (0.78 and 0.77 with the gate
  taken out). An axis given by hand in the settings is
  the way out, built in part 10.
- A sector of 45° with only one of its two cut faces marked is refused
  with a share (7 %), not with "the symmetry face lies on one side":
  its second cut face is larger than its piece of wall, and the fit
  does not find the axis among them. Sectors of 100° and of 120° get
  the message that names the side. Every such refusal ends with the
  sentence on the two cut faces of a sector.
- A dome under a flat head is recognised, and its proposal misses
  `block.check` by a hair (a block vertex 5.5e-4 off the wall where
  4.9e-4 is allowed). Fixed in part 11: a corner of the kite at the axis
  lay on a chord of the dome.
- A wall of flat facets is read as round up to a span of 30° a facet;
  at 12 facets round the circle the spread sits on the limit.
- A bowl that sits off centre by a little passes as a surface of
  revolution where its wall leans within 5° (pushed 0.15 to one side:
  97 %), and the axis found lies between the two centres, 0.085 from
  the chamber's. The tolerance of 5° is the one the sector's share has
  had since part 4.
- A half model of a duct, with a symmetry plane along the flow, is a
  sweep and not this.

**Literature.** H. Pottmann and T. Randrup, *Rotational and helical
surface approximation for reverse engineering*, Computing 60, 1998 (DOI
10.1007/BF02684378): the fit of a line complex to the normals of a
surface, from which the axis of the best surface of revolution follows.
Read: the abstract and the record of the journal; the three-number form
for a line in a known plane and the integral over a facet are worked out
here from the condition that two lines meet. N. Gelfand and L. Guibas,
*Shape segmentation using local slippage analysis*, SGP 2004 (DOI
10.2312/SGP/SGP04/219-228), the same idea in geometry processing: the
motions that slide a surface along itself are the small eigenvectors of
a matrix of its points and normals, and a surface of revolution has
one, the turn about its axis. Read: the abstract. The search for the
symmetries of a whole part that BS-26 names (Mitra, Guibas, Pauly 2006)
is not needed here for the reason of part 4: the cut face is a face of
the part. No source code was opened.

### Step 1b, part 9: sectors of a ring

**Task.** A sector whose section does not reach the axis is a sector of
a ring: a ring chamber, a gallery, a groove cut out between two planes
through the axis, or half a ring cut by one. Its sections are closed
loops, and the blocking of a sector (part 1) took them in its text and
refused them in practice: "the section at 45.0° does not have the
corners of the first one in their order". A round section had no layout
at all.

**Cause.** A slice chains the crossings of the wall's facets with the
half-plane of a station into a path. A section on the axis starts on the
axis. A closed one has no such place, and the slice starts it at the
crossing of the facet edge with the lowest vertex numbers, to start
every station alike. That holds only while every station crosses the
same kind of edge: it fails when the file numbers the vertices of one
facet line from another place than those of the next, and when a station
falls on a facet line, where rounding decides for each vertex on which
side of the half-plane it lies. The corners were then asked to rise by
their place in the loop from its first point, as along a section from
the axis to the axis, and a loop that starts between other corners than
the first one has them in the same order round the loop with one step
back.

**Method.** The corners of a closed section are in order when they come
once round the loop from the first of them, wherever the loop starts
(`sector::follow`). A corner the section does not show itself is the
point of its loop nearest to where the first section has it, between
its neighbours round the loop, across the loop's start where they lie
either side of it. The anchors of a station then are arc lengths that
may step back once, which the layouts read as they are: the stations of
a sweep have always started anywhere (`propose::Param`).

A closed section without corners (a round one) gets what a round pipe
gets in a sweep: four anchors, which are no corners, at 45° + 90° m
about its centroid (`sector::quarters`), and with them the O-grid of
the catalogue. A sweep carries the directions with a frame that does
not twist; a sector has its frame in every half-plane, the direction of
the axis and the direction away from it, so the ring sides of the
O-grid face along the axis and across it at every station. An anchor is
where its ray from the centroid meets the loop, as an arc length (a
point between two points of a coarse loop, not the nearer of them). A
ray that meets the loop more than once has no anchor and the sector is
refused with that reason; a ray through a point of the loop meets the
two pieces that end there and counts once.

**Benchmark 1 (ALG-16): the corners round a closed loop.** The classical
way is to give every loop the same start: turn each loop so that it
starts at its point nearest to the start of the first loop, and count
the corners from there. Tried on 15 ring sectors (quarter, third and
half rings; square, round, rounded square, D, L, ellipse, a 12-gon and a
square whose outer side waves round the axis):

| | blocked of 15 |
|---|---|
| a common start, corners counted from it | 5 |
| corners once round the loop from the first of them (kept) | 14 |

The common start fails all ten sections whose loop starts at a corner,
at the second station: the corner is the first point of one loop and the
last of the next. A loop starts at a corner as a rule, not by
accident: the facet edges with the lowest numbers lie on the feature
lines of the wall, and those are the corners of the section. A start
moved to the middle of a side would do for sections that keep their
shape and is one more place that can slide past a corner where they do
not. The one section neither blocks is the 12-gon (below).

**Benchmark 2 (ALG-16): round the axis, or along the ring as a bent
pipe.** A ring sector can also be given an inlet and an outlet on its
two end faces and blocked by the sweep route of step 1a, which is how a
bent pipe is blocked (for a sector that reaches the axis that route sees
a junction, part 1). The same STLs, default level, proposal times on the
cloud machine:

| ring sector | round its axis | as a bent pipe |
|---|---|---|
| quarter, square | 2 blocks, 1.00, 0.2 s | 3 blocks, 1.00, 2.4 s |
| half, square | 4 blocks, 1.00, 0.4 s | 6 blocks, 1.00, 3.6 s |
| quarter, square, one facet to a side | 2 blocks, 1.00, 0.3 s | not blocked (`block.check`) |
| quarter, round | 10 blocks, 0.81, 2.1 s | 15 blocks, 0.81, 6.2 s |
| half, round | 20 blocks, 0.81, 2.7 s | 30 blocks, 0.81, 10.3 s |
| quarter, square with fillets of 0.15 | 2 blocks, 0.89, 1.7 s | 15 blocks, 0.81, 7.0 s |
| quarter, D (half round on a flat side) | 8 blocks, 0.84, 0.8 s | 12 blocks, 0.85, 3.7 s |
| quarter, L | 6 blocks, 1.00, 0.1 s | not blocked (`block.check`) |
| quarter, ellipse 2:1 | 8 blocks, 0.85, 2.2 s | 15 blocks, 0.74, 5.3 s |
| quarter, square whose outer side waves | 2 blocks, 0.98, 1.0 s | 4 blocks, 0.97, 4.1 s |

Outcome: the half-plane stations are kept for a ring as for a bowl. The
quality is the same where both block the part (a round section has the
pipe template's 0.81 either way), the sector route needs no scaffold and
is 2 to 12 times faster, takes pairs of segments of up to 90° where the
sweep breaks a bend into pieces of 30°, and blocks two sections the
sweep does not. It is also the right reading of the part: the end faces
of a ring sector are symmetry planes, not openings.

**Rules taken out, one at a time.** Each fails a test.

| change | caught by |
|---|---|
| corners counted from the loop's first point | unit (square ring), engine |
| a lost corner sought between its neighbours without going round the loop's start | unit (a fillet that widens round the axis) |
| no anchors for a section without corners | unit (torus), engine |
| anchors at 0° + 90° m | unit (torus, rectangle) |
| anchors called sharp corners | unit (torus: one block instead of the O-grid) |
| angles counted from the direction away from the axis towards it | unit, engine |
| the outermost crossing of a ray taken | unit (a rectangle with a slot) |
| the two pieces that end at a point on a ray counted as two crossings | unit (square), engine |

A first version took the outermost crossing of a ray and then checked
the order of the four anchors; no test saw either, because a section
without corners that a ray meets twice is not one that occurs (a loop
that folds back that far has corners). One crossing per ray, or a
refusal, is the simpler rule, and with it the order follows.

**Numbers** (default level, cloud machine). A quarter of a ring of
radius 2 with a square section of side 1: 2 blocks, one to a segment of
45°, quality 1.00 (the O-grid, the other layout: 0.70), proposed in
0.2 s. Half of that ring, a half model whose axis is read from its
walls: 4 blocks, 1.00, 0.3 s, 512 hexahedra, read back by FoehnCraft
with no inverted face, a largest non-orthogonality of 1.7° and a largest
skewness of 0.02 (by hand). A quarter of a torus (section radius 0.5):
10 blocks, O-grid, 0.81 (the cross-field layout reaches 0.84, inside the
margin of 0.05), 2.1 s to propose and 0.2 s to grid, 864 hexahedra,
read back with no inverted face, 8.3°, 0.16 and a largest volume ratio
of 2.3. The trial grid of the torus is 2.3 % short of the part's volume
at the default level (few cells on a wall that curves both ways). With a
wall spacing of 0.01 and a growth of 1.2 the torus has 3,168 hexahedra
with a median wall cell of 0.0099 (quality 0.82, 2.8 s; FoehnCraft:
10.8°, 0.26) and the half ring 25,088 with wall cells of 0.0100 (1.00,
18 s; 2.8°, 0.03).

**Limits.**

- `patch.propose` does not find the cut faces of a ring: they are told
  from the ends of a bent pipe by nothing a surface shows. It names them
  openings (round ends) or box sides, and the engineer gives them the
  role symmetry (recipe 204).
- A round section of 12 flat pieces is not blocked: its points turn by
  30°, the corner limit, and rounding makes six of them corners, for
  which the cross field has no layout; nor is one of 13. With 14 and
  with 16 pieces it has no corners and is blocked as the torus above
  (0.81). The ring of a real part is finer.
- A section without corners that is not convex enough for the four rays
  (a ray meets it twice) is refused. None was found that has no corner.
- The anchors of a section with corners still step from point to point
  of the loop (the corners are points of it); only the four of a round
  section lie between points.

**Literature.** Nothing new was needed: the O-grid of a round section
and its four anchors are those of step 1a, and the order of points round
a closed loop is plain bookkeeping. No source code was opened.

### Step 1b, part 10: the axis of a half model named by hand

**Task.** Part 8 finds the axis of a half model from its walls and asks
that at least half of the walls that can tell are a surface of
revolution about it (`HALF_TURNED`). A chamber whose bowl has bumps or
pockets over most of its wall fails that rule although the sector code
blocks it well once it has the axis. The maintainer chose on a card
(2026-12-15): keep the 50 % rule for the automatic case, and let the
engineer name the axis by hand. The other options on the card were a
lower gate of about 20 % and taking any axis found and letting the trial
grid judge.

**The setting.** `mesher.axis` in the settings of a proposal, a point
and a direction (any length, either way):

```json
{"mesher": {"default": "block", "axis": {"point": [0, 0, 0], "direction": [0, 0, 1]}}}
```

The tool `block.propose` takes the same object as its input `axis`. The
proposal's `settings.json` writes it back when the engineer gave it, so
a rerun with those settings blocks round the same line; an axis found
from the walls is not written there (a later edit of the part finds its
own).

**The rule** (`sector::half_about`). The engineer says where the axis
is, so the walls are not asked: the 50 % rule does not apply. Two
things are still asked, because without them the blocking fails later
with a message that names no cause:

- the line lies in the cut plane, within the rounding of its numbers:
  its direction within 1° (`AXIS_OFF_DEG`), its point within 1 % of the
  diagonal of the part's box (`AXIS_OFF`). It is then laid into the
  plane (the direction's part along the plane's normal taken out, the
  point moved onto the plane), its origin the point nearest the cut
  face's centroid and its direction the one of the two that the fit
  gives (the largest component positive): the line the fit finds, named
  by hand, is the same sector;
- the cut face lies on both sides of the line (`HALF_REACH`, as in part
  8): a line beside the cut face, or outside the part, has no half
  model about it.

The shares of the wall that turn about the named line are measured as
for a fitted one and reported (`sector.revolved`); the report says where
the axis came from (`sector.axis_from`: `walls` or `settings`, and
`axis.from` in the region), and so does the picture ("half model
blocked round the axis the settings name").

The key belongs to a half model alone. A part with an inlet or an
outlet, without a symmetry face, or with two symmetry planes (a sector,
whose axis is the line its planes meet in) refuses it with the reason
instead of ignoring it, and so do the polyhedral and auto meshers and a
block topology. When the walls give no half model and no axis is named,
the refusal of part 8 now ends with the way out: `When the part is a
half model all the same (bumps, pockets), name its axis in the settings:
mesher.axis {"point": [0, 0, -0.66912], "direction": [0, 0, 1]}, a line
in the symmetry plane (these numbers are the best line found here: check
them against the part)`. The numbers are written to a hundred-thousandth
of the part's size.

**Benchmark (ALG-16).** In the established block meshers the axis of a
revolved part is picked by the engineer from the CAD (a line or two
points); KoflCraft finds it, and the hand pick is the fallback. The
three options of the card on the half bowl 8 wide (default level,
FoehnCraft read-back not repeated here: the blocks are those of part 8):

| case | walls only (50 %, built in part 8) | axis named (built here) | gate of 20 % or any axis (not built) |
|---|---|---|---|
| plain half bowl | 16 blocks, 0.78 | the same blocks (corners within 1e-5 of 9), 0.78 | the same |
| bumps of 0.1 | refused, 48 % | 16 blocks, 0.78 (79 % of all the wall round about it) | blocked (0.78 with the gate out, part 8) |
| bumps of 0.25 | refused, 23 % | 16 blocks, 0.77 (69 %) | blocked (0.77, part 8) |
| bumps of 0.4 | refused, 23 % | 16 blocks, 0.76 (69 %) | blocked at 20 % |
| a sector of 45° with one cut face marked | refused, 7 % | refused: two planes are no half model, when marked | refused at 20 %; any axis: blocked round a wrong line |

All three block the bumpy bowls of this fixture, whose bumps lie
evenly about the cut plane, so the best line from the walls is the
axis. The hand axis is the one that also holds when the walls point the
fit elsewhere, and it keeps the automatic rule as strict as part 8
made it: a lower gate lets more parts through as half models without
anyone saying so.

**How exact the named axis must be.** On the bowl with bumps of 0.25
(0.77 about the exact axis):

| the line named | outcome |
|---|---|
| the axis, from another of its points and the other way round | the same blocks |
| moved in the plane by 0.01, by 0.02 | 0.77, 0.78 |
| moved in the plane by 0.05 to 0.5 | not blocked by `block.check` (on the plain bowl moved by 0.05: the block corner where the axis meets the cone 2.7e-3, and one on the rim of the head 1.3e-3, off the curved wall, where 9.2e-4 is allowed) |
| turned in the plane by 0.5°, 1° | 0.77, 0.77 |
| turned in the plane by 2°, 5° | not blocked (`block.check`); 10°: the section has 7 corners and no layout |
| turned out of the plane by 0.5°, 0.9° | laid into the plane: 0.77 |
| turned out of the plane by 1.1°, 5° | refused: "leaves that plane by 1.1°" |
| its point 0.01, 0.05 off the plane | laid into the plane: 0.77 |
| its point 0.1 off the plane | refused: 0.1, where 0.092 (1 %) is taken as rounding |
| along x (square to the axis) | refused: the cut face lies on one side of it |

An axis named from the CAD is exact; one off by 0.5 % of the part's size
in the plane is not blocked, and the region's reason then names the
named axis and gives the line the walls give
([what an engineer reads](#limits-of-part-10)).

**Rules taken out one at a time** (each must fail a test):

| rule taken out | caught by |
|---|---|
| the line not checked against the cut plane | unit (a line out of the plane is taken) |
| the line used as given, not laid into the plane | unit (the sector of a line 0.5° off the plane is not the one the fit gives) |
| the origin where the line was given, not nearest the centroid | unit (another point of the line gives another origin) |
| the shares not measured about the named line | unit (the bumpy bowl reads as round all over) |
| the cut face's reach not asked of a named line | unit (a line beside the cut face is taken) |
| the named axis ignored (the walls asked) | engine (the bumpy bowls are refused) |
| the axis taken on a part with two symmetry planes | engine (the third of the bowl is blocked round the named line) |
| the axis ignored on a part with an inlet and an outlet | engine (the bent pipe is proposed, the key ignored) |
| the axis not written back into the settings | settings unit test |
| no reason when the blocking fails about a named axis | engine (the tilted line's reason) |
| no line of the walls beside a named one | engine (the report and the reason) |
| the direction not turned to the one the fit gives | unit (the line named the other way round is another sector) |

**Numbers.** A proposal about a named axis takes as long as one about
a found axis (0.3 to 0.5 s on the half bowl, 0.5 s on half a tank). From
the command line (recipe 206), the bowl with bumps of 0.25: 0.5 s to
propose, 0.3 s to grid, 224 hexahedra; FoehnCraft by hand: no inverted
face, largest non-orthogonality 20.9°, largest skewness 0.15. With a
wall spacing of 0.01 (growth 1.2): 27,520 hexahedra, quality 0.53,
median wall cell 0.0097, tallest 0.0126, 92 s to propose and 95 s to
grid; the trial grid's skewness is 5.88, and FoehnCraft reads the grid
with no inverted face, 85.3° and 5.88 (320 faces above 70°, 624 above a
skewness of 0.9). The bowl with bumps of 0.06, its axis found from the
walls, with the same spacing: quality 0.64, skewness 0.76, 8 s.

<a id="limits-of-part-10"></a>
**Limits.**

- The named axis is trusted. A line in the plane but off the part's own
  axis by more than 0.2 % to 0.5 % of its size gives blocks with corners
  off the curved wall (where the axis meets a cone; part 12 checked that
  this still holds once a corner on a sharp rim is measured from either
  side) or turned inside out (a tilt of 2°): `block.check` refuses them,
  and the region's reason says that the axis came from the settings and
  gives the best line from the walls for comparison.
- Found while measuring, and not caused by this part: a block corner on
  a sharp rim of the wall between two facet lines can lie on the flat
  facet and still miss `block.check`, which measures against the curved
  (Phong) surface of one of the two triangles at the edge. The half
  bowl with 47 facets round fails so (48, 50 and 31 pass); fixed in
  part 12. The dome under a flat head of part 8 fails for another
  reason, a corner of the kite at the axis on a chord of the dome, fixed
  in part 11.
- Deep bumps under thin wall cells: the bowl with bumps of 0.25 and a
  wall spacing of 0.01 passes the gate (0.53) with cells skewed up to
  5.9 and takes 92 s, against 0.76 and 8 s for bumps of 0.06. The block
  stations lie every 45° on the crests of the bumps, so each block spans
  a whole bump round the axis. This holds for the sector blocking
  whether its axis is named or found, and the picture warns of it.
- A half model of a duct, with a symmetry plane along the flow, is a
  sweep, and `mesher.axis` does not apply to it.

**Literature.** No new method: the line is taken as named. The share of
the wall about it is the measure of part 8 (Pottmann and Randrup 1998).

### Step 1b, part 11: the corners of the blocks at the axis on a curved wall

**Task.** Part 8 found that a dome under a flat head is recognised as a
half model and still refused by `block.check` by a hair, and part 10
put that down to the sharp rim between the dome and the head. Measured
vertex by vertex, the refusals have two causes. This part takes the one
at the axis; the rim is the next part.

**Cause.** Where the section of a sector or a half model touches the
axis, the block with a side on the axis is split over each pair of
segments into a kite at the axis and two blocks outside it (part 1).
The kite's corners lie on the two sides that leave the axis, at a share
of each side's length: at the stations that end the pair at the share
of part 3, in the middle of the pair further out, so that the kite has
right angles at its other corners. A side along the wall is a path of
17 points that the stations' wall closure puts on the wall, and the
corner was taken between two of them, on the chord. Where the wall
along that side is flat (the flat head, the cone of the bowl's floor
along its line) the chord lies on the wall. On a dome it does not: the
corner in the middle of the turn lay 8.7e-4 under the curved (Phong)
surface of the dome of depth 1, where `block.check` allows 4.6e-4, and
5.2e-4 under the half ball (4.9e-4 allowed). Every dome under a flat
head was refused so, at every number of facets round the axis.

**Rule.** A corner of the kite on a side along the wall is moved onto
the wall at its station, as every other corner of a wall face is: the
stations' wall closure (the curved surface, then the station's plane).
A side inside the section keeps its corner where it was.

**Numbers** (the half models of `ducts::revolved_half` and of
`sector_of`, default level, quality the smallest scaled Jacobian of the
trial grid):

| part | facets round | before | after |
| --- | --- | --- | --- |
| half a dome of depth 1 under a flat head of radius 2 | 31, 47, 48, 50 | refused (`block.check`) | 16 blocks, 0.809 |
| half a ball of radius 2 under a flat head | 31, 47, 48, 50 | refused (`block.check`) | 16 blocks, 0.795 |
| half a chamber with a bowl (flat head, cone at the axis) | 31, 48, 50 | 16 blocks, 0.778 | the same |
| the same | 47 | refused (`block.check`, the rim) | refused (the rim, part 12) |

The other parts of the engine's tests are unchanged to six digits (a
sector of 45° of the chamber with a bowl, sharp, with a fillet of 0.5
and with bumps; a third of it; half of it, plain and with bumps of
0.06; the re-entrant bowl; the disc with a half-round rim), except half
a tank with domed ends, whose wall is curved at the axis too: 0.748454
to 0.748460, skewness 0.247755 to 0.247728. Its corners lay on chords
as well, within what `block.check` allows. The fast tests of the five
crates that propose blocks pass (466, 3 ignored).

**Tests.** The unit test `the_corners_of_the_kite_at_the_axis_lie_on_a_curved_wall`
carries a quarter of the half ball with a wall closure onto the exact
ball and asks that every corner of a wall face lies on it; without the
rule the kite's corner in the middle of the turn lies 5.2e-4 inside.
The engine test `a_half_dome_under_a_flat_head_is_blocked_round_its_axis`
blocks half the dome and half the ball through the Phong surface and the
gate; without the rule both are refused by `block.check`.

**Literature.** No new method: a corner of a block face on the wall is
put on the wall, as part 1 does for the others.


### Step 1b, part 12: a block corner on a sharp rim, from either side

**Task.** The second cause of part 11's refusals: half the chamber with
a bowl is blocked with 48 facets round and refused with 47.

**Cause.** `block.check` measures how far a block corner lies from an
STL wall from the curved surface the grid slides on: the facets curved
by Phong tessellation, with one normal per side at a corner on a sharp
edge (B2). It took the Phong point of the flat triangle nearest the
corner. At a sharp edge each side curves on its own: the flat head and
the flat crown end on the chords of their rims, and the liner between
them, round, bulges past those chords by up to the sag of a facet
(2.2e-3 at 47 facets round a radius of 4). A corner on the rim lies on
the flat triangles of both sides, a tie that rounding decides, and the
side that won was not always the side the corner was put on. With 47
facets the stations every 45° fall between facet lines: one corner on
the crown's rim, put on the liner's bulge by the wall closure, was
measured from the crown's chord, 2.2e-3 off; one on the head's rim, on
the chord, was measured from the liner's bulge, 1.7e-3 off; 9.2e-4 is
allowed. Where the stations fall on facet lines (48, 50 facets) the
two sides meet and the tie does no harm; at 31 it fell the right way.

**Rule.** A corner is as far from the wall as from the nearest of the
Phong points of the triangles near it, each taken at its own closest
flat point (`TriSurface::distance`): a point on either side of a sharp
edge lies on the surface. The search starts from the closest point's
distance and looks at the triangles whose flat point is no further than
that plus the largest bulge of any triangle off its plane, a bound that
holds because the Phong offset at a point is a mean of the corners'
offsets. Only the measure of `block.check` changes; the closest point
the grid slides to is the one it was, so no grid that passed changes.
Away from sharp edges the distance is the closest point's (the sides
meet), and it is never larger than before, so no topology that passed
`block.check` is refused now.

**Numbers** (default level):

| part | facets round | before | after |
| --- | --- | --- | --- |
| half a chamber with a bowl | 45, 47, 49, 63 | refused (`block.check`) | 16 blocks, 0.778 |
| the same | 31, 48, 50 | 16 blocks, 0.778 | the same |

The axis named by hand (part 10) is as tolerant as before: a shift of
0.02 in the plane and a tilt of 1° pass, a shift of 0.05 fails at the
axis's end on the cone (the corner on the axis lies on a facet beside the
cone's tip, 1.9e-3 off its curved surface) and a tilt of 2° turns a
block inside out.

**Tests.** The unit test `a_point_on_either_side_of_a_sharp_rim_is_on_the_surface`
takes a round post of 16 facets with a flat top and asks that the
side's point on the rim and the top's point on the chord, 1.9e-2 apart
half way along a facet, both lie on the surface; with the old measure
the top's point is 1.9e-2 off. The engine test
`a_half_bowl_is_blocked_whatever_number_of_facets_its_rims_have`
blocks the half bowl with 45, 47, 49 and 63 facets round; with the old
measure each is refused.

**Literature.** No new method. Phong tessellation (Boubekeur and Alexa
2008) curves each triangle from its own corner normals, so a surface
with one normal per side at a sharp edge has a crack there by
construction; the measure takes either side of it.


### Step 1b, part 13: a whole part of revolution

**Task.** A part of revolution that is not cut at all: a whole bowl, a
tank, a dome under a flat head, without openings and without symmetry
faces. It was refused as a part without openings and without a loop to
cut open. The maintainer chose on a card (2026-12-15) how it finds its
axis: from the walls, as a half model does, or named by hand with the
same key (`mesher.axis`).

**What a whole part is.** A part without an inlet, an outlet and a
symmetry face, and without a handle: its vertices less half its facets
are 2 (the count the closed tube of BS-34 already used to refuse a part
without a loop). A ring or a coil has a handle and keeps the route of a
closed tube, as before: its results do not change, and a ring's axis
does not meet the part. A whole part is a sector of a whole turn
(`Sector::whole`): its stations go round from an angle 0 taken from the
coordinate direction the axis is furthest from (no plane says where to
start), the last station is the first one again, and the sweep is
carried as one that closes on itself, with no end patches.

**The axis in space** (`sector::axis_of_revolution`). No plane holds
the axis now, so the line has its six numbers back. Taken about the
walls' centroid p, a line through p + r along the unit vector d has the
moment m = r x d, and the residual of a facet is d.g + m.n with
g = (c - p) x n, linear in (d, m): the normals of a helical surface
belong to a linear complex, those of a surface of revolution to one
whose pitch is nil (Pottmann and Randrup 1998, as in part 8). The sum of
the squared residuals over the facets (again integrated exactly by the
edge midpoints) is a 6 x 6 form with the 3 x 3 blocks A, B, C; m is
eliminated (m = -C^-1 B^T d), the direction is the eigenvector of the
smallest eigenvalue of A - B C^-1 B^T, and the line's point nearest p is
p + d x m (a part of m along d, a pitch, does not move it). The repeats of
part 8 keep the line about which most of the wall is round, and the
rule is the half model's: at least half of the walls that can tell
(`HALF_TURNED`). `None` comes back when two directions fit alike (the
two smallest eigenvalues within a factor of 2: a ball turns about every
line through its centre). Where the normals keep to a plane (an open
tube) C is singular along the axis, and m along it is a pitch no
residual sees: C is inverted on the rest. On walls of revolution turned
by 0.7 rad and moved off the origin the line is exact to 1e-15, the open
tube's too. Three quarters of a turn, whose
centroid lies 0.82 off the axis, give it to 5e-6 (3e-7 with three times
the facets): the normal through a flat facet misses the axis by a
little, which a whole turn evens out.

**The section at the axis.** A station's section is the slice of the
wall by a half-plane through the axis; where it crosses the axis it
must end there. The half model and the sector end their sections on a
vertex of the axis or on the rim of the cut face. A whole part need not
have a vertex there: CAD programs tessellate a flat round face as a fan
from one point of its rim, and an axis named by hand misses the vertex
anyway. The slice now keeps a facet's piece when it reaches the near
side of the axis (it kept it when its middle did) and cuts an end piece
across the axis at the axis; a piece that only touches the axis from the
far side is left out, as before. Every section that ended on a vertex of
the axis ends there as it did, so no other proposal changes.

**Named by hand** (`sector::whole_about`). The settings key of part 10
also names the axis of a whole part: the point of the line nearest the
walls' centroid and the direction the fit would give (so the line the
walls give, named, is the same sector), the shares measured and
reported, no 50 % rule. A part with a handle refuses the key (it is
blocked as a closed tube), and the key's text names both kinds of part.

**Refusals and reasons.** A part that is no whole part of revolution is
still refused as a part without openings and without a loop, and the
message says why it is no part of revolution: the share of its walls
that turns about the best line, with that line in the form of the key,
or no single line (a ball), with the key to name one. When a whole part
or a half model is not blocked about the line its walls give, and some
of its walls do not turn about that line, the region's reason now gives
the line and the key: a pocket on one side pulls the line off the part's
own axis (below). A part all of whose walls turn about the line (a disc
with a knife edge, not blocked for its section) gets no such sentence.

**Numbers** (default level; time of the proposal with its trial grid):

| part (96 facets round) | blocks | gate | time |
| --- | --- | --- | --- |
| whole bowl | 32 | 0.78 good | 0.5 s |
| whole tank (balls at both ends) | 44 | 0.73 good | 0.7 s |
| whole dome under a flat head | 32 | 0.81 good | 1.8 s |
| whole ball under a flat head | 32 | 0.80 good | 0.7 s |
| whole bowl, flat head as a fan (no vertex on the axis) | 32 | 0.78 good | 0.5 s |
| whole bowl with a rounded floor corner | 32 | 0.74 good | 14 s |
| bowl, 8 bumps of 0.06 (89 % of the wall round) | 32 | 0.78 good | 0.7 s |
| bowl, 8 bumps of 0.1 / 0.25 | refused: 48 % / 23 % | named: 0.77 for 0.25 | |
| ball (48 facets round) | refused: no single line | named: 44 blocks, 0.78 | 0.5 s |
| bowl, one pocket of 0.1 / 0.3 / 1.0 | 32 / not blocked / not blocked | named: 0.76 for 0.3, 0.03 for 1.0 | |
| torus, coil (a handle) | closed tube as before (torus 60 blocks, 0.81) | key refused | |

The trial grid of the tank has 144 cells and 12 % less volume than the
part (its half lost the same since part 8): coarse cells on its two
balls. A whole bowl is a closed tube's worth of blocks in a second where
the route of a closed tube would not take it at all.

**Benchmark** (ALG-16): the fit against the classical axis of a solid,
the principal axis of inertia that stands out from the other two,
through the centroid. Parts turned by 0.7 rad about (1, 2, 3) and moved
by (3, -2, 5), 96 facets round, radius 4 for the bowls; direction off
(the sine of the angle) and place off (the distance of the true axis
from the line's point):

| part | fit: direction / place | inertia: direction / place | inertia: spread of eigenvalues |
| --- | --- | --- | --- |
| bowl, round bowl, dome, tank | 1e-15 / 1e-14 | 3e-13 / 1e-14 | 0.49 to 0.93 |
| cylinder, height sqrt 3 times the radius | 7e-16 / 9e-17 | 3e-10 / 1e-14 | 7e-4 |
| cylinder, height 1.7 | 3e-15 / 2e-16 | 4e-12 / 6e-15 | 0.036 |
| bowl, one pocket of 0.1 | 3e-4 / 0.011 | 1.5e-3 / 0.009 | 0.90 |
| bowl, one pocket of 0.3 | 8e-4 / 0.023 | 4.5e-3 / 0.026 | 0.89 |
| bowl, one pocket of 1.0 | 2e-4 / 0.014 | 1.4e-2 / 0.075 | 0.86 |
| bowl, 8 bumps of 0.06 | 6e-16 / 5e-15 | 9e-15 / 1e-14 | 0.91 |

Both are exact on parts of revolution, also where the inertia is
nearly the same about every axis (the cylinder of height sqrt 3: the
faceted section keeps a spread of 7e-4, and symmetry keeps the
eigenvectors). With a pocket on one side the inertia's direction is 5
to 70 times further off than the fit's and its place up to 5 times; at
a pocket of 0.1 the two places are alike. The inertia cannot tell a part
that is no part of revolution (a box has principal axes too) and has no
share to refuse it by; the fit says how much of the wall turns about
its line. Outcome recorded: the fit is kept. Neither is exact with a
pocket: the pocket's own facets that lean by less than 10° stay in the
fit, and tighter repeats (5°, or halving the threshold each round)
changed nothing at 0.3 and halved the error at 1.0, at the risk of
dropping the facets of a CAD tessellation, whose irregular triangles
lean by up to half their span. A pocket of 0.3 pulls the line 0.023 off,
and the corner at the cone's apex lies 1.3e-3 off the wall where 1.1e-3
is allowed: the bowl is not blocked, the reason gives the line and the
key, and named, the bowl is blocked (0.76).

**A named axis off the part's own** (whole bowl, diagonal 11.5): a shift
of 0.001, 0.005 and 0.01 and a tilt of 0.5° and 1° are blocked (0.78);
a shift of 0.02 and 0.05 put the corner at the cone's apex 1.2e-3 and
2.7e-3 off the wall (1.1e-3 allowed). The half model took a shift of
0.02 in its plane (part 12); here the shift also moves the axis out of
the plane of every station.

**Rules taken out** (each alone, 21 tries; the test that fails):

| rule | fails |
| --- | --- |
| a piece of the slice kept when its middle is on the near side | engine, fan head (95 facets round: no edge of the fan is a diameter; with 96 the axis met a fan edge and nothing failed) |
| no cut of an end piece at the axis | engine, fan head |
| the line through the walls' centroid (no moment) | unit, three quarters |
| the direction from A alone (no Schur complement) | unit |
| no ball rule (two directions alike) | unit, ball |
| C inverted on every direction | unit, open tube along z (0/0) |
| no 50 % rule on a whole part | unit, bumps of 0.3 |
| a named point kept as given / a named direction as given | engine, the bowl named from (0, 0, 5) along -z |
| no handle rule | engine, coil with the key |
| the last station sliced once more | unit, `the_stations_of_a_whole_turn_end_on_the_first` |
| the sweep not closed / end patches on a whole turn / `whole_part` not reported | all three engine tests |
| no line in the reason for a fitted axis / the line also for walls all round / no note on a refusal / a named axis ignored | engine, named |

Two lines went out as dead: the pitch dropped from m (a part of m along
d does not move d x m), and a whole turn's own nudge of 0 (it is now
nudged like a sector: its first station is sliced a thousandth of a step
on and turned back, which a part of revolution does not see). One
change failed nothing and is no rule: a piece that only touches the axis
from the far side kept or not (kept, the cut at the axis and the merge
of points that fall together take it back to the axis).

**Tests.** The unit test `the_axis_of_a_whole_part_is_the_line_its_walls_turn_about`
fits the turned and moved walls (four of revolution exact, three
quarters to 1e-5, a ball none, small bumps a whole part, large bumps
refused with the line). The engine tests block the four whole parts of
the table (`a_whole_part_of_revolution_is_blocked_round_the_axis_its_walls_turn_about`),
refuse the ball and the deep bumps with the way out and block them with
the axis named, give the bowl named as found, refuse the pocket with the
walls' line and block it named, and refuse the key on a coil
(`a_whole_part_is_blocked_round_the_axis_the_settings_name`), and run
the chain from a bare whole bowl (`the_patches_proposed_for_a_bare_whole_part_block_it`:
its flat head comes out as an opening without a role, made a wall).

**Literature.** No new source: the line geometry of part 8 (Pottmann
and Randrup 1998) in its six-number form, the linear complex of the
normals with its pitch dropped. The principal axes of inertia are the
textbook method the benchmark compares against.

### Step 1b, part 14: sections with sudden steps

**Finding.** A part of revolution with sudden steps (a pipe that steps
out into a chamber and back into a pipe) was not blocked when its meridional
section has two re-entrant corners whose lines meet. Each re-entrant
corner of a section sends two lines of the cross field into it, along
the two walls that meet there (part 3). The line along the wall of the
inlet pipe crosses the chamber to the step on the other side. With the
two pipes alike it runs straight into the other step's corner, did not
stop there, and ran on along the outlet pipe's wall (the field lies
along the wall, so the line stays on it) to the next corner; the other
step's line did the same the other way. The two lines gave two edges
between the same corners with nothing between them, and carrying the
layout round the axis found "an edge open inside the section". With
the outlet pipe 0.05 narrower (a tenth of the field's mesh size) the
two lines pass each other: each ends on the wall beside the other's
corner, is merged into that corner (line ends within half a mesh size
of a node are that node), and the strip between them, crossed by the
line down from the step, was "a patch with 3 corners".

**Rules** (`block::cross_field`):

1. *A line that reaches a sharp corner ends there* (`Field::trace`), as
   one ends at a singular point it reaches: within one mesh size of the
   corner no cell fits between the line and the corner. Twice that
   changes no test.
2. *Two lines that join the same two nodes and run within a mesh size
   of each other are one* (`arrange`; the distance is the largest of a
   point of either from the other). The first is kept (since part 21,
   where the two left from opposite nodes, a blend of the two). The distance
   matters: without it, two lines that join the same two singular
   points on either side of a patch (in the layout of an ellipse) were
   merged and the layout broke.

This is the narrowest case of what Viertel, Osting and Staten (2019)
do in general: they collapse a chord of the separatrix partition (a
strip of patches between two near lines) when no singular point is
connected across it to the wall. Here the strip has no patch at all or
one of three corners, so the two lines are merged before the patches
are formed. A general chord collapse (strips of four-sided patches
narrower than a cell) is not built.

**Before and after** (whole parts of revolution, 96 facets round, made-up
sizes; `block.propose` at the default level; quality is the smallest
scaled Jacobian of the trial grid):

| part | main | now |
| --- | --- | --- |
| one step out, closed end | 32 blocks, 0.78 | the same |
| pipe into a chamber, closed end | 32, 0.80 | the same |
| out into a chamber and back, pipes alike | not blocked: an edge open | 44 blocks, 0.78 |
| the same, outlet pipe 0.05 narrower | not blocked: a patch with 3 corners | 44, 0.78 |
| three steps (pipe, chamber, wider chamber, pipe 0.05 narrower) | not blocked: a patch with 3 corners | 72, 0.78 |
| orifice plate in a pipe | 52, 0.78 | the same |
| two chambers in a row | not blocked: an edge open | 76, 0.78 |

Every proposal takes 0.2 to 0.5 s. Where main blocked a part, the
blocks and the quality are the same (0.7783, 0.795184, 0.778091), and
every other test passes unchanged.

**Benchmark** (ALG-16): the classical partition of a section bounded by
straight lines parallel to two directions cuts it along the extension
of every wall at each re-entrant corner (the partition into rectangles
by chords from reflex vertices). On the sections above it gives the same
patches as the field where the steps line up; where the two pipes differ
by 0.05 it keeps both extensions and leaves two strips 0.05 thick on
each part, the longer 1:120 and 1:440 against its length, which hold no
cell. The field's layout has no such strip. The classical partition
does not reach curved sections at all, which the field takes as before.

**Tests.** `cross_field::lines_that_join_the_same_corners_side_by_side_are_one`
lays out the two stepped sections in the plane (four and seven patches,
no singular point); the engine test
`a_stepped_chamber_is_blocked_round_its_axis` blocks the whole stepped
chamber with the outlet pipe alike and 0.05 narrower (44 blocks each)
and its half model (22 blocks; fixture `ducts::stepped_section`). Both
fail on main with the two messages above. Taken out one at a time: rule 1 and rule 2 each fail the unit
test, and rule 2 without its distance fails the layout of the ellipse
(`sections_without_a_template_get_four_sided_patches`). Three things
that failed nothing went out: ending lines at re-entrant corners only
(every sharp corner is as good), sparing a line its own corner (it
leaves at one mesh size and never comes back), and sparing a line that
starts and ends at one node.

**Literature.** Viertel, Osting and Staten (2019), as opened in part 5
(chord collapse in a separatrix partition). The partition of a polygon
into rectangles by chords from its reflex vertices is textbook
computational geometry; no code was read.

### Step 1b, part 15: the revolved stretch of a part with openings

**Task.** A part with an inlet and an outlet whose middle turns about one
axis while its ends do not: a pipe that steps out into a chamber and a
wider collector and back into a pipe, with a bend at one end or at both.
The route of pipes (part 1: a flow potential, regions along it, a sweep
per region) cuts such a chamber into a box region and small remainders
whose ends are curved level sets of the potential, and a sudden step has
no smooth sections to sweep: only the bends and a short pipe were
blocked, a sixth to a quarter of the volume. Round its axis the same
chamber is the stepped part of revolution of part 14. The maintainer
chose on a card (2026-12-15): cut the revolved stretch off, block it
round its axis, and send the pieces beyond through the route of pipes.

**Finding the stretch** (`block::stretch::revolved_stretch`):

1. *The axis* the walls turn about (part 13), under the 50 % rule.
2. *Free facets.* A wall facet is free when it turns about the axis (the
   test of a round facet of part 8: its normal leans by at most 5°, its
   spread at most 15°); every other facet and every opening blocks the
   stretch of the axis it spans. A flat opening square to the axis at the
   part's end (a port on the axis) spans no stretch, so the free stretch
   reaches the part's end there.
3. *A step inside.* Of the free stretches between the blocked ones, the
   longest with a step in it: a wall facet square to the axis. Without a
   step a pipe sweep blocks the stretch as well, and the part keeps the
   route of pipes.
4. *The axis again.* The pieces beyond pull the axis of all the walls
   off: on the twins below by 0.5° to 0.7° and 0.004 to 0.018 in place.
   It is fitted again to the walls between the first and the last step,
   until it stands (at most four rounds); then it is exact. Fitting it to
   the whole free stretch is not enough: a bend's first few degrees turn
   about the axis within 5°, so they count as free and keep pulling.
5. *The ends.* The part's own end where the free stretch reaches it;
   else the level of a ring of facet corners nearest the blocking facets,
   between them and the steps, where the plane square to the axis cuts no
   facet, holds none, and meets the part in one simple loop round the
   axis that every ray from the axis crosses once, so that a fan from the
   axis closes it.

The cut runs along facet edges only; no facet is split. The pieces keep
the part's own facets, and a bend is not cut into: its first facets turn
nearly about the axis, but no ring of corners square to the axis lies in
it, so the clean rings end where it begins. A part whose stretch ends in
facets that straddle every plane square to the axis has no stretch.

**Cutting and blocking** (`stretch::cut`, engine `propose_stretch`).
The stretch, closed by a fan from the axis at each cut end, is blocked as
a whole part of revolution (part 13) about the fitted axis. Its caps are
interface patches, `cut_0_start` and `cut_0_end`: off the wall surface,
so that the grid keeps them flat. A face of the stretch at the part's own
end takes the input patch nearest to it (the port). Each piece beyond,
closed by the same fan the other way round, gets for its cap the role the
piece lacks (inlet when it holds the outlet, outlet when it holds the
inlet), so that the flow potential runs through it; a piece that holds
both or neither is refused. It goes through the route of pipes with the
scaffold size of the whole part, since its own smaller volume would take
finer tetrahedra to its details. Its regions are numbered after the
stretch, its cap patch is renamed `cut_{region}_{start|end}`, and its
shares of the volume are shares of the whole part. When the stretch is
not blocked or a piece has no flow potential, the part keeps the route of
pipes, and the report's `revolved_stretch` says why.

Two things the cut needs that the whole part did not:

- *The rim of a cap.* A block corner on the rim where a cap meets the
  wall lies on a flat facet's chord, while the wall the grid sees is
  curved (Phong) beyond it, and block.check found it off the wall by more
  than allowed. Such corners are now taken onto the wall's smooth surface
  and back into the cap's plane (`stretch::rims`). Twins of 20, 28 and 36
  facets round failed without this; 24 and 48 did not, as their block
  corners fall on facet corners.
- *The cells round a cut.* The stretch's sections had 8 cell edges where
  the pipe beyond has 16 round, and the two sides of the interface
  differed by 8 % in area. The cells round every rim of the stretch now
  number at least the pipes' cells round (`CarryOptions.min_cells_along`);
  the two sides differ by 1.4 %, and the stretch's quality went from
  0.778 to 0.796.

**Numbers** (the twin: pipe of radius 0.5 from x 0 to 1.5, chamber 1.2 to
4.5, collector 1.8 to 5.5, pipe 0.5 to 7, then a bend of radius 1.5 and a
leg to the outlet; one bend: the inlet on the axis at x 0; two bends: the
inlet on a leg and a bend at the low end too; made-up sizes; default
level; time of the proposal with its trial grid, both routes run while
another build used the machine):

| twin | main: blocked | now |
| --- | --- | --- |
| two bends, 20 to 64 facets round (7 counts) | 2 of 5 regions, 25 % of the volume (the bends), 9 to 14 s | complete: the stretch 72 blocks, 0.795 to 0.796; each bend 20 or 25 blocks, 0.806 to 0.807; 4 to 7 s |
| one bend, 20 to 64 facets round (7 counts) | 2 of 5 regions, 17 % (the bend and a short pipe), 9 to 13 s | complete: the stretch 72 blocks, 0.796; the bend 20 or 25 blocks, 0.806 to 0.807; 2.4 to 4.5 s |
| two bends, 16 facets round | 2 of 5, 25 % | the same as main: the scaffold of the upper bend piece is not recovered |
| one bend, 16 facets round | 2 of 5, 17 % | complete: 72 blocks, 0.795; the bend 25 blocks, 0.804 |
| 12 facets round | not blocked: the scaffold fails | the same: a facet spanning 30° is not round, no stretch |

The stretch is cut at x 0 and 7 (the ends of the two straight pipes)
with a bend at both ends, and at x 7 with the port at x 0 (`ends`: a
`part_end` and a `cut`). Gridded (48 facets round), the twin with two
bends has 2,496 hexahedra in 1.1 s and the one with one bend 1,488;
FoehnCraft reads both back with no inverted face, a largest
non-orthogonality of 13.4° and a largest skewness of 0.16. The two sides
of each interface have 60 and 48 faces and areas of 0.776 and 0.765
(π/4 = 0.785, the faceted circle less).

**Benchmark** (ALG-16), on the 14 twins of 20 to 64 facets round:

- *Against the route of pipes on main* (the table): main blocks a sixth
  or a quarter of the volume, the bends; the chamber, the collector and
  the steps stay a box region and remainders. The cut stretch blocks all
  of it, in a fifth to two thirds of the time.
- *The axis* against the classical axis of a solid, the principal axis
  of inertia that stands out from the other two (part 13), and against
  the fit to all the walls without the refit of step 4 (direction off as
  the sine of the angle, place off as the distance of the true axis from
  the line's point):

  | twin | inertia | fit, all walls | fit, refit between the steps |
  | --- | --- | --- | --- |
  | two bends | 0.147 / 0.159 | 0.008 to 0.011 / 0.004 | 0 / below 1e-16 |
  | one bend | 0.169 to 0.170 / 0.124 | 0.011 to 0.012 / 0.017 to 0.018 | 0 / below 1e-16 |

  The inertia's axis is 8.5° to 10° off: the bends and their legs weigh
  in. The fit to all the walls is 0.5° to 0.7° off, enough to make the
  bends' first facets and the steps' rims look not round, and the
  stretch then ends elsewhere or not at all (rule S1 below). Refitted, it
  is exact. Outcome recorded: the fit with its refit is kept.
- *Cutting by hand*, the classical way (split the part in the CAD and
  mesh the pieces): the levels found are the ends of the two straight
  pipes, the planes a user would split at; by hand the pieces are
  separate parts whose interfaces the user pairs.

**Limits.** The ends need clean rings: a stretch whose ends lie in facets
that straddle every plane square to the axis is not cut (splitting
facets is not built). A piece beyond must hold the inlet or the outlet,
not both: a part with both ports on one side of the stretch keeps the
route of pipes. The interfaces are not conformal: the stretch and each
piece are blocked on their own, with the same number of cells round but
not the same points: the two sides are patches of the role interface
that a solver has to couple as a non-conformal interface. A conformal
join is a later step (built in part 16). A piece the
route of pipes does not block stays unblocked with its reason, and the
proposal is incomplete as before.

**Rules taken out** (each alone, 18 tries; the test that fails):

| rule | fails |
| --- | --- |
| the axis not fitted again between the steps | unit, the stepped chamber and the port at the end; engine |
| an opening never free (a port square to the axis at the part's end) | unit, the port at the upper end of the axis; the two chambers |
| no step needed in the free stretch | unit, the pipe that turns square |
| the first free stretch with a step, not the longest | unit, the two chambers |
| a plane that cuts a facet, or holds one, taken as a cut | unit, the annulus (both halves of the rule) |
| a loop that does not turn one way round the axis taken as a cut | unit, the loop with a hook |
| the lower or the upper cut sought past the first or the last step | unit, the pipe whose corners lie off its rings, either way round |
| the caps on the wall surface (no interface patch) | engine |
| the part's own end given the nearest wall patch | engine |
| no rim projection, or a rim tolerance of nil | engine (28 and 36 facets round) |
| no least count of cells round the cuts | engine |
| a piece scaffolded at its own size | engine |
| the cap patch of a piece not renamed | engine |
| the shares of a piece of its own volume | engine |

One rule was thought dead and is not: with every opening counted as
blocking, a flat port at the part's lower end blocks no stretch of the
axis (it spans none) and nothing failed, but at the upper end it closes
the free stretch there, and the stretch was cut one ring short of the
port. The test now turns the part round.

**Tests.** `stretch.rs`: `the_stretch_of_a_stepped_chamber_ends_where_its_bends_begin`
(the twin with two bends, 48 facets round: cut at x 0 and 7, three
closed pieces whose volumes add up to the part's, caps of 48 triangles),
`a_stretch_reaches_an_opening_square_to_the_axis_at_the_end_of_the_part`
(the twin with one bend, its port at the lower end and, turned round, at
the upper), `a_cut_is_one_simple_loop`, `a_plane_that_cuts_or_holds_a_facet_is_no_cut`
(an annulus whose inner tube crosses the plane or ends in it),
`a_loop_that_a_ray_from_the_axis_crosses_more_than_once_is_no_cut`,
`the_stretch_holds_its_steps` (a pipe whose corners lie 0.03 off its
rings before the first step), `the_longest_free_stretch_with_a_step_is_taken`
(two chambers apart by a square piece) and `a_bent_pipe_has_no_revolved_stretch`
(and a pipe that turns square at its end). The engine test
`a_stepped_chamber_between_bends_is_cut_off_and_blocked_round_its_axis`
proposes both twins at 28 and 36 facets round: complete, the stretch
blocked round its axis as region 0 (quality above 0.7), the bends swept,
the caps interface patches off the wall surface, an inlet patch kept,
the shares adding up to 1, the pieces scaffolded at the whole part's
size, and the two sides of each cut within 2 % of each other in area.
Fixture `ducts::stepped_chamber`.

**Literature.** The axis is the line geometry of parts 8 and 13
(Pottmann and Randrup 1998). Gelfand and Guibas (SGP 2004, part 8)
segment a shape into pieces of one kind of slippage, among them surfaces
of revolution, bottom up: patches round every point merged with their
most alike neighbours. Here the part is taken top down: one axis for the
part, each facet tested against it, and the stretch of the axis that the
facets turning about it fill; that needs no neighbourhood size and keeps
the axis of the whole stretch, which a merge of local patches would
average. Y. Lu, R. Gadh and T. J. Tautges, *Feature based hex meshing
methodology: feature recognition and volume decomposition*,
Computer-Aided Design 33, 2001, cut a solid for hexahedral meshing along
surfaces laid over loops of its edges, so that the pieces can be swept
or mapped; the cut here is the same idea on a facet mesh, a plane laid
over a loop of facet edges. Read: the abstract and the summary of that
page. No source code was opened.

### Step 1b, part 16: the conformal join at the cuts

**Task.** Part 15 cut the revolved stretch off a part with openings and
blocked the stretch and each piece beyond on its own. Each cut was two
interface patches with as many cells round but not the same points (60
faces against 48 on the twins), which a solver must couple as a
non-conformal interface; FoehnCraft couples such patches only inside a
sliding interface today. The maintainer chose on a card (2026-12-15):
join the cuts conformally, the pipe beyond taking the stretch's layout
and points on the cut, so that the grid is one piece with nothing to
couple.

**Method.**

1. *The cut face as the pipe's layout* (`propose::joined`). The
   stretch's block faces on a cut (four kites about the axis and a ring
   of eight blocks on the twins) become the section layout of the pipe
   region that ends on that cut: the face's vertices on its outer loop
   are wall vertices at their loop parameters at the region's end
   station (the nearest point of the station's loop, as a parameter
   between its anchors), the others inner vertices by their mean value
   coordinates in that station's loop, as the vertices of a cross-field
   layout are (part 3 of step 1a). Carried, the layout puts every vertex
   at its point of the face at that station; further along, the
   vertices move with the sections. The layout is refused when the face
   is no disc with one outer loop, when its rim is further from the
   station's loop than a tenth of its shortest edge, when it lies off the
   station's plane or a vertex lies outside the loop, and when its
   quadrilaterals fold; a face that runs clockwise about the sweep is
   turned round.
2. *The joined layout first.* The pipe region tries this layout before
   its own ones. When it passes the gate it is kept whatever the others
   would reach; when it does not, or the engineer chose another layout
   for the region, the region takes its own and the report says why
   (`no_join`, and `join_reason` at the stretch's end).
3. *The weld* (engine `weld`). Every block corner of the pipe's cut face
   goes onto the nearest corner of the stretch's, which must lie within a
   tenth of the shortest edge and be the nearest of no other, and every
   face onto a face; the pipe's corners on the cut and its edges there
   go (the stretch's edges are kept), and so do both cut patches: the
   faces are inside the grid.
4. *One count per sheet.* A sheet of block edges that runs through a cut
   (round the axis, and from the wall to the core) now belongs to both
   sides. It takes the larger of the two sides' counts
   (`counts::most`), so that no cell is larger than either side asked.
5. *One gate.* The joined topology is measured on one trial grid. When
   it passes, it is the proposal; else the cuts stay interfaces, with
   the reason.

The direction of the join is fixed: the stretch's cut face is a meridional
edge turned about the axis, with kites at the axis; the route of
revolution cannot take a pipe's O-grid as its face, while the route of
pipes can take any face as its layout.

**Numbers** (the twins of part 15, default level):

| twin | part 15 | now |
| --- | --- | --- |
| two bends, 20 to 64 facets round (7 counts) | two interface patches at each cut; 2,496 hexahedra at 48 | both cuts joined; one trial grid of the whole, 0.791 to 0.793 (each pipe 0.781 to 0.782 with the joined layout); 4,152 to 4,236 cells; 5 to 7.7 s |
| one bend, 16 to 64 facets round (8 counts) | two patches at the cut; 1,488 at 48 | the cut joined; the whole 0.792 to 0.794; 2,136 to 2,472 cells; 3 to 4.5 s |
| two bends, 16 facets round | not blocked as a stretch (part 15) | the same |

Gridded at 48 facets round, FoehnCraft reads both twins back as valid,
with three boundaries (walls, inlet, outlet) and no interface: 4,152 and
2,388 hexahedra, a largest non-orthogonality of 8.8° and a largest
skewness of 0.21 (part 15: 13.4° and 0.16 with four and two interface
patches). The pipes take the stretch's 24 cells round where they had 16:
the sheet round the axis takes the finer side's count. The stretch's
cells from the wall to the ring take the pipe's two in place of one.

**Benchmark** (ALG-16):

- *Against the non-conformal cut of part 15*: the same parts blocked,
  now as one grid; two interface patches per cut, 60 and 48 faces and
  1.4 % apart in area, become inner faces. The quality of the whole is
  that of its parts (0.79 against the stretch's 0.796 and the pipes'
  0.806 alone; the pipe with the stretch's layout reaches 0.781 against
  the O-grid's 0.806).
- *The count of a sheet through a cut*: the larger of the two sides'
  against the count solve's rounded mean (`counts::fit`, BS-21), on the
  twin with two bends at 48 facets round: 4,152 cells and 0.793 against
  2,384 cells and 0.783; with the mean the stretch has 16 cells round
  its axis in place of its own 24, cells 1.5 times as long as it asked
  for. On the twin with one bend the two agree. Outcome recorded: the
  larger count is kept.
- *The classical way*: interval assignment (S. A. Mitchell, *High
  fidelity interval assignment*, International Journal of Computational
  Geometry & Applications 10(4), 2000, 399 to 415) chooses the number of
  intervals of every curve of a CAD model so that the faces that share a
  curve agree, as an integer program over all of them; Mitchell's
  incremental interval assignment (Sandia report SAND2019-11163R, 2019)
  starts from integer counts and raises sets of them until every
  constraint holds. The sheets here are those constraints, and with
  each block's own counts as the start, raising each sheet to its
  largest is that increment taken once. Read: the summary of the 2019
  report and the bibliographic record of the 2000 paper. No source code
  was opened.

**Limits.** The join needs the region beyond to be a pipe that ends on
the cut and takes the face as its layout; a cut whose piece beyond the
route of pipes does not block stays an interface, with the reason. Only
the cut is welded: two regions of a piece beyond still meet at an
interface of the route of pipes (part 1). The stretch's cells along the
axis are those of its meridional section, which is coarser than the
pipe's: at a cut the cells beside it are 1.5 long on the stretch's side
and 0.13 to 0.17 on the pipe's, and the trial grid's largest growth,
up to 13.9, is there. FoehnCraft's largest volume ratio, 15, is not:
it lies in the chamber, where the thin cells of the ring at the pipe's
radius meet the chamber's outer ring, one cell across (an earlier
version of this note put it at the cut, and part 17 at the kites at the
axis; part 18 measured where it is). Grading the stretch's cells along
the axis towards each cut is part 17, across it part 18.

**Rules taken out** (each alone, 30 tries; the test that fails):

| rule | fails |
| --- | --- |
| a face off the station's plane, or its rim off the loop, taken | unit, the face moved off and the face shrunk |
| folded quadrilaterals taken, or a clockwise face not turned round | unit, the fold; the clockwise face at the last station |
| the outer loop taken in the order of its walk | unit, the face numbered the other way round (added after the first run) |
| a vertex outside the loop taken | unit, the core corner pushed out |
| a corner with other than two outer edges taken; a walk that misses outer edges | unit, three quadrilaterals on one edge (added after the first run); the ring alone |
| a quadrilateral that names a vertex twice taken | unit |
| the loop parameter not snapped to its anchor, or the anchors not raised past the loop's start | unit, the loop parameter |
| a sheet through a T-junction counted; a sheet given one block's count; blocks not joined into sheets | unit, the counts |
| no joined layout offered, or not tried first; no reason when the engineer chose another | engine, both tests |
| a weld with a gap, corners or faces that do not pair, or one face against two | unit, the weld (the last after its message was asked in full: the gap's message also says "on one side") |
| the second side's edges or corners on the cut kept, or the cut patches kept | unit, the weld |
| no largest count per sheet | unit, the join of two cubes; engine |
| a joined grid that fails the gate kept | unit, the join of two cubes, one folded (added after the first run) |
| a cut not joined marked, the joined layout not counted as a join, no tolerance, the patch key kept | engine |

Three rules failed no test on the first run: the order of the walk (the
twins' faces were all numbered round the loop's way), the count of faces
of a weld (the assertion matched the gap's message too) and the fall
back when the joined grid fails the gate (no twin fails it). Each has a
test now, and fails it when taken out; the join of the cuts was moved
into one function (`join_cuts`) so that its gate can be tested on two
cubes.

**Tests.** `propose.rs`: `a_sweep_takes_the_face_it_joins_as_its_layout`
(the stretch's cut face on a straight round pipe whose loop starts
between two anchors, at the first station, turned clockwise at the
last, and numbered the other way round: every vertex at its point, the
grid valid; refused off the plane, off the loop, folded, a vertex
outside, two loops, a bow tie, three quadrilaterals on one edge, a
missing vertex) and
`the_loop_parameter_of_an_arc_length_inverts_its_arc_length`.
`counts.rs`: `joined_sheets_take_their_largest_count`. Engine:
`a_cut_is_welded_only_where_its_two_sides_meet` (two cubes: welded, and
refused with a gap, with corners or faces that do not pair, with one
face against two, nothing changed then),
`the_cuts_are_joined_only_when_the_whole_passes` (two cubes joined with
the larger count of each sheet; one of them folded: the weld made, the
gate failed, nothing joined, the reason),
`a_stepped_chamber_between_bends_is_cut_off_and_blocked_round_its_axis`
(now: every cut joined, no patch on a cut, each of the twelve block
faces in a cut plane the face of two blocks, the whole through the gate)
and `a_cut_stays_an_interface_where_the_pipe_beyond_takes_another_layout`
(the engineer's choice of the O-grid for the bend: two interface patches
within 2 % in area, and the reason).

### Step 1b, part 17: the stretch's cells along the axis graded to the pipes'

**Task.** After part 16 the stretch's cells along the axis are those of
its meridional section: next to a cut they are 1.5 long where the pipe's
first cells are 0.13 to 0.17, a step of more than ten from one cell to
the next, and the largest growth of the joined trial grid (up to 13.9
on the twins). The maintainer chose on a card (2026-12-15) to grade the
stretch's cells at the cuts: they now grow from the pipe's at each cut.

**Method.**

1. *A size along the axis* (`grade::along_line`). The stretch's edges
   along the axis take one size,
   `h(x) = min over the sources i of h_i + (g - 1) dist(x, S_i)`, with
   `g` the proposal's largest growth (1.25, or `layers.growth` with a
   wall spacing), over
   two kinds of source: at each joined cut, the mean length along the
   axis of the pipe's first cells there (`grade::cells_beside`: the
   edges of the pipe's blocks that leave the cut's vertices within 60°
   of the axis, each edge once, their first cell as their count and law
   make it); and every stretch edge along the axis, with its own cells
   (its length along the axis over its count) over the stretch of the
   axis it spans, so that no cell is longer than it was. This is
   gradient limiting in closed form (P.-O. Persson, *Mesh size functions
   for implicit geometries and PDE-based gradient limiting*, Engineering
   with Computers 22, 2006, 95 to 109): along a line the lower envelope
   of the cones is the largest size below every source that grows by at
   most `g - 1` per unit of length. The size field of GRD-05 has the
   same form.
2. *Which sheets.* The sheets of block edges whose edges run along the
   axis (within 60° on average over each block's four edges) and whose
   blocks all lie in the stretch. A sheet that runs into a pipe (round
   the axis, and from the wall to the core) keeps the count and laws the
   join gave it.
3. *The count.* Each such sheet takes the cells the size asks on its
   edges, `N = ∫ dx / h` (the largest of its edges), rounded to the
   nearest whole count and never fewer than it had.
4. *The laws.* Each edge's end cells are `h` at its ends, scaled by the
   one factor (`N / n`, and the edge's length over its length along the
   axis) that makes it hold its `n` cells: a two-sided law with exact
   end cells (part 6 of step 1a) on three cells and more, a one-sided
   geometric law from the finer end on two, or when the two end cells
   would fill nine tenths of the edge. An edge that keeps one cell keeps
   its law. A law the edge already has (a wall spacing) keeps its end
   cells where they are the shorter. A graded law that an edge cannot
   hold refuses the grading: the engine then keeps the joined grid of
   part 16 and says why.
5. *The gate* measures the graded whole, as part 16's did. The report
   gives `revolved_stretch.along_axis`: the growth, the cells beside
   each cut (`at`, `cell_length`), the sheets graded and how many of
   them took more cells, or the reason.

**Numbers** (the twins of part 15, default level):

| twin | part 16 | now |
| --- | --- | --- |
| two bends, 20 to 64 facets round (7 counts) | 4,152 to 4,236 cells; the whole 0.791 to 0.793; largest growth 11.5 to 13.9, at the cuts | 4,980 to 5,064 cells; the whole 0.791 to 0.794; largest growth 8.0 to 8.1, across the axis in the chamber; 4.6 to 7 s |
| one bend, 16 to 64 facets round (8 counts) | 2,136 to 2,472 cells; 0.792 to 0.794; 8.2 to 13.9 | 2,304 to 2,940 cells; 0.792 to 0.794; 8.0 to 8.2; 2.7 to 3.9 s |

(Corrected in part 18: an earlier version of this table gave the
non-orthogonality of the trial grid, 8.1° to 8.3°, as its largest
growth.)
| two bends, 16 facets round | not blocked as a stretch | the same |

All 15 stretches graded all four of their sheets along the axis and gave
more cells to one to four of them. Gridded at 48 facets round, FoehnCraft
reads both twins back as valid: 5,064 and 2,856 hexahedra (part 16: 4,152
and 2,388), a largest non-orthogonality of 8.8° and skewness of 0.21, as
before. Measured as the ratio of two cells' thicknesses across the face
they share, the largest step along the axis fell from 11.5 (at the cut:
0.13 against 1.48) to 1.62 and 1.45; the first cells of the stretch at a
cut are 0.94 to 1.01 times the pipe's (engine test).

The largest volume ratio stays 15, and the largest step across the axis
stays 5.7: both lie in the chamber, where the ring at the pipe's radius,
two cells across (0.125 thick at its sides, 0.073 on its diagonals),
meets the chamber's outer ring, one cell 0.69 thick. Part 16 put that
volume ratio at the cut; it never was there. It comes from the counts
across the axis, not along it (an earlier version of this paragraph put
it where the kites at the axis meet the ring and called it the layout's;
part 18 grades the cells across the axis).

**Benchmark** (ALG-16):

- *Against no grading* (part 16): above; 20 to 22 % more cells on the
  twins with two bends, 8 to 20 % on those with one.
- *Rounding the count up against to the nearest*: rounded up, an edge
  that asks for a little more than one cell takes two of about half the
  size asked (the factor of step 4 near 1/2), so its cells step down by
  up to two against its neighbours'; rounded to the nearest, the factor
  stays within about 2/3 and 3/2 from two cells up. On the twins the
  largest step along the axis is the same (1.62 and 1.43 rounded up, 1.62
  and 1.45 to the nearest at 48 facets round), and to the nearest gives
  0 to 3 % fewer cells on the twins with two bends and 6 to 15 % on those
  with one (5,064 to 5,232 and 2,712 to 3,216 cells rounded up). Outcome
  recorded: to the nearest.
- *Grading every sheet of the whole grid* (a prototype with the same
  size in three dimensions, sources at every block edge): at a growth of
  1.25, 22,912 and 17,152 cells on the twins at 48 facets round (4.5 and
  6.0 times the grading along the axis) for a volume ratio of 2.0 and a
  non-orthogonality of 18°; at 1.5, 16,832 cells and 3.2 (two bends); at
  2, 12,992 cells and the volume ratio still 15. Rejected: the cells
  grow many times over, and the volume ratio is the layout's, not the
  counts'.
- *The literature*: gradient limiting (Persson 2006, above) and mesh
  gradation control (H. Borouchaki, F. Hecht and P. J. Frey, *Mesh
  gradation control*, International Journal for Numerical Methods in
  Engineering 43(6), 1998, 1143 to 1165) bound the growth of a size
  field; on a line the bound has the closed form of step 1. The counts
  are those of interval assignment (part 16): the sheet is the set of
  curves that must agree, and the size the target of each. Read: the
  bibliographic records of the two papers; the closed form on a line
  follows from the bound itself. No source code was opened.

**Limits.** The radial step in the chamber (above) remains; part 18
grades the cells across the axis. Two neighbouring sheets that round different ways can differ in
their cells at their common station by up to about 1.6 (the twin with
two bends, at the step of the chamber). Only the sheets wholly in the
stretch are graded: the pipes keep their cells. When the graded whole
fails the gate, the cuts fall back to interfaces as in part 16, not to
the ungraded join; no twin does.

**Rules taken out** (each alone, 24 tries; the test that fails):

| rule | fails |
| --- | --- |
| no count raised, or counts rounded up | unit, the row (the first edge, which asks for 1.3 cells, keeps one) and the range |
| the end cells not scaled to the count | unit, the row |
| the edges' own cells left out of the size, or the size grown by `g` in place of `g - 1` | unit, the row; the range |
| a sheet that runs into the blocks beyond graded, or a sheet across the line | unit, the range; the row |
| a two-sided law on two cells, or between end cells that fill most of the edge | unit, the laws (added after the first run) |
| a wall spacing replaced by a longer end cell, or the law of a one-cell edge written over | unit, the range |
| a law written where nothing changes | unit, the even row |
| a law an edge cannot hold written | unit, the refusal (added after the first run) |
| a growth of 1 or less taken | unit, the refusals |
| the cell beside a cut taken at the wrong end, edges across the line counted, an edge of two blocks counted twice | unit, the cells beside |
| the graded grid not kept, the cells beside read on the stretch's side, the cut's points not found | engine, the stepped chamber |
| the counts or the new edges not written | engine, the stepped chamber and the two cubes |
| the pipes graded too, or the law not written onto an edge the file lists | engine, the two cubes (added after the first run) |

Five rules failed no test on the first run: the one-sided law on two
cells and the margin of nine tenths (the twins' laws do not tell them
apart), the refusal of a law an edge cannot hold (no twin reaches one),
the range the engine hands to the grading (the twins' pipes have the
finer cells, so grading them changes nothing) and the law written onto
an edge the file lists (the twins list none of their edges along the
axis). Each has a test now and fails it when taken out.

**Tests.** `grade.rs`:
`the_cells_along_a_line_grow_from_the_cells_beside_it` (a row of four
blocks with finer cells beside its end: counts raised, the first edge,
which asks for 1.3 cells, keeps one, the end cell no longer than the
cells beside, steps below 1.25 × 4/3; the own cells alone blend; a row
of one size with nothing beside left as it was),
`only_the_sheets_along_the_line_inside_the_range_are_graded` (a block
beyond the range shares the last block's sheet: kept; a wall spacing
kept on a graded edge, and the law of a one-cell edge left alone),
`the_cells_beside_a_cut_are_the_first_cells_of_the_edges_that_leave_it`
(at either end of a graded edge, each edge of two blocks once, none
across the line),
`two_cells_or_long_end_cells_take_a_one_sided_law_from_the_finer_end`,
`a_law_an_edge_cannot_hold_refuses_the_grading` (a wall spacing of
1e-300: refused, the edge named) and
`a_grading_without_a_line_or_a_growth_is_refused`. Engine:
`only_the_stretch_takes_the_cells_graded_along_its_axis` (two cubes, the
stretch and the pipe: the coarse stretch raised and graded towards the
cut, the law on an edge the file lists written onto it, the others
added once; a fine stretch beside a coarse pipe left as it was) and
`a_stepped_chamber_between_bends_is_cut_off_and_blocked_round_its_axis`
(now also: the cells beside each cut reported, sheets raised, the
gate's largest growth below 9, the stretch's first cells at each cut
within 1.6 of the pipe's).

### Step 1b, part 18: the stretch's cells across the axis graded from the inner ones

**Task.** After part 17 the largest jump from one cell to the next in
the joined twins lies in the chamber, across the axis: the gate's
largest growth 8.0 to 8.2, FoehnCraft's largest volume ratio 15. The
stretch's section is blocked with a ring at the pipe's radius, two cells
across (0.125 thick at its sides and 0.073 on its diagonals, on the twins
at 48 facets round), and outside it the chamber's outer ring, from 0.5 to
1.2 from the axis, one cell 0.69 thick; the collector's ring outside that
(1.2 to 1.8) is one cell across too. The maintainer chose on a card
(2026-12-15) to grade the cells across the chamber: the outer rings now
take cells that grow from the inner ones by their distance from the
axis.

**Method.**

1. *The distance from the axis in place of the place along it*
   (`grade::from_line`). The same size as part 17,
   `h(r) = min over the sources i of h_i + (g - 1) dist(r, S_i)`, with
   `r` a point's distance from the stretch's axis and the same growth
   `g`, and the same count and laws (part 17, steps 3 and 4). The sheets
   graded are those whose edges run away from the axis (within 60° of
   its radius on average over each block's four edges) and whose blocks
   all lie in the stretch.
2. *The sources* are the own cells of every edge of the stretch's blocks
   that runs away from the axis, edge by edge within 60° (its span in
   `r`, and its length in `r` over its count), the edges of the graded
   sheets and of sheets that run out of the stretch alike. The ring at the pipe's radius goes on through each joined
   cut into the pipe, so its sheet is not graded, but its cells size the
   outer ring beside it. Part 17 took the own cells of the graded sheets
   only: with that rule nothing is raised here (benchmark). The grading
   along the axis takes the wider sources too; its counts on the twins
   are the same.
3. *A refusal.* A sheet whose size asks for more than 100,000 cells on
   one edge refuses the grading. The sum of the cells samples the size
   at 128 places per edge; a source far finer than those steps (an edge
   whose distance changes by a rounding, were it a source) would ask for
   a count no grid holds.
4. *Order and report.* The grading across runs after the one along the
   axis and before the gate of the joined whole; one that fails leaves
   the cells as they were and the report says why. The report gives
   `revolved_stretch.across_axis`: the growth, the sheets graded and how
   many of them took more cells, or the reason.

**Numbers** (the twins of part 15, default level):

| twin | part 17 | now |
| --- | --- | --- |
| two bends, 20 to 64 facets round (7 counts) | 4,980 to 5,064 cells; the whole 0.791 to 0.794; largest growth 8.0 to 8.1 | 5,604 to 5,688 cells; 0.791 to 0.794; 1.69; 4.6 to 6.7 s |
| one bend, 16 to 64 facets round (8 counts) | 2,304 to 2,940 cells; 0.792 to 0.794; 8.0 to 8.2 | 2,712 to 3,468 cells; 0.792 to 0.794; 1.67 to 1.69; 2.7 to 3.7 s |
| two bends, 16 facets round | not blocked as a stretch | the same |

All 15 stretches graded two sheets across the axis and gave both more
cells: the chamber's outer ring five in place of one (its first cell
0.072, the ring's thinnest beside it, its last 0.24) and the collector's
ring two (its first 0.23). The trial grid's non-orthogonality is 8.1° to
8.3° as before. Gridded at 48 facets round, FoehnCraft reads both twins
back as valid: 5,688 and 3,384 hexahedra (part 17: 5,064 and 2,856), a
largest volume ratio of 1.9 (15.0), and a largest non-orthogonality of
8.8° and skewness of 0.21, as before.

**Benchmark** (ALG-16):

- *Against no grading across* (part 17): above; 12 % more cells on the
  twins with two bends, 18 % on those with one.
- *Sources from the graded sheets only* (part 17's rule): no sheet is
  raised on the twins. The thin cells beside the outer ring belong to
  the ring at the pipe's radius, whose sheet runs on into the pipes and
  is not graded, so the outer ring's own cell (0.69) sizes it.
- *Cells as thin as the ones beside, all the way across* (counted, not
  built): 0.7 / 0.072, ten cells across the chamber's outer ring against
  five graded, and three across the collector's against two.
- *Another layout of the section* (more blocks across the chamber, from
  the cross field of part 3): not built. The grading keeps the layout,
  its blocks and the faces on the cuts; it changes counts and laws only.
- *Grading every sheet in three dimensions* (part 17's prototype):
  rejected there, 4.5 to 6 times the cells.
- *The literature*: the same bound as part 17 (Persson 2006; Borouchaki,
  Hecht and Frey 1998), on the distance from the axis: along any ray
  from the axis the size is the lower envelope of the cones of its
  sources. No source code was opened.

**Limits.** The largest step left, 1.69, is round the axis at the pipe's
radius: the ring there has cells 0.125 thick at its sides and 0.073 on
its diagonals, and the outer ring takes one law all round, the finer.
The size is one function of the distance from the axis: where the
section's layout changes between two stations of the sweep (a station at
a step that keeps a ring at the pipe's radius, the next one with that
ring further in), the cells beside the ring change their thickness along
the axis, and graded thinner cells beside them turn the line between two
cell centroids further from the normal of the face they share. The gate
measured non-orthogonality between the cells' corner averages, a
finite-volume solver such as FoehnCraft between their volume centroids:
on long cells that taper along the axis the gate's figure was the lower
(part 19 measures it as the solver does). The grading runs with the join: a stretch whose cuts all stay interfaces
keeps its rings one cell across. The pipes keep their cells.

**Rules taken out** (each alone, 12 tries; the test that fails):

| rule | fails |
| --- | --- |
| the place along the line in place of the distance from it | unit, the ring and the sheet that leaves |
| the sources taken from the graded sheets alone (part 17's rule) | unit, the sheet that leaves; engine, the stepped chamber (nothing raised across the axis) |
| every edge taken as a source, not only those within 60° of the line | engine, the stepped chamber (edges round the axis whose distance changes by a rounding ask for trillions of cells: the test aborts on memory) |
| a line without a direction taken | unit, the refusals across |
| the grading across not kept, not reported or not written, or the pipes graded too | engine, the stepped chamber |
| a size that asks for more cells than a grid holds taken | unit, the refusal of the count (added with the rule: without it the test does not end) |

Two rules of the first version failed no test: the graded sheets' edges
taken as sources apart from the others, with their sheet's count, and
kept out of the pass over all edges. An edge has one count in all its
blocks, so both did what the one pass over every edge does; they were
folded into it, and the twins' numbers are the same.

**Tests.** `grade.rs`:
`the_cells_across_a_line_grow_from_the_finer_cells_nearer_it` (two
blocks of four cells 0.125 thick, then a ring 2 thick with one cell, all
about a line they lie beside: the ring takes 6 cells, its first about
0.125, steps below 1.25 × 4/3; no law on an edge along the line or
round it),
`a_sheet_that_leaves_the_blocks_still_sizes_the_ring_beside_it` (the
inner block's sheet runs into a block beyond the range: it keeps its
cells, and the ring beside it is raised from one cell to six) and
`a_grading_across_a_line_without_a_direction_or_a_growth_is_refused` and
`a_size_that_asks_for_more_cells_than_a_grid_holds_is_refused` (cells
beside of 1e-300: refused with the reason).
Engine: `a_stepped_chamber_between_bends_is_cut_off_and_blocked_round_its_axis`
(now also: sheets graded across the axis and raised, the gate's largest
growth below 2.5).

### Step 1b, part 19: the gate's non-orthogonality between volume centroids

**Task.** The gate measured the non-orthogonality of an inner face
between the corner averages of its two cells; FoehnCraft's reader, like a
finite-volume solver, measures it between the centroids of the cells'
volumes. For a long cell that tapers along its length the corner average
lies off the centroid, so two neighbours that taper opposite ways have
their centroids shifted apart along the face they share, which their
corner averages do not show (part 18, limits). The maintainer chose on a
card (2026-12-16) to measure the gate's angles from volume centroids.

**Method.** The angle between the face's area vector and the line
through the centroids of the two cells' volumes: the centroids the
skewness has used since v1.20 (pyramids from the cell's corner average
to its faces, each face fanned from its own average, as the FoehnCraft
hand-off splits them). The growth stays between corner averages and
face averages. Everything that reads `quality3d::measure` takes the new
angle: the gate of every proposal (`max_non_orthogonality_deg`), the 3D
trigger of a split and the check of an inserted piece (both compare two
grids measured the same way). No verdict reads the angle (BS-31), so no
proposal changes; all fast tests pass unchanged.

**Benchmark** (ALG-16): the gate's largest angle before and after,
against FoehnCraft's read-back of the same grid (default level): its
largest over all faces, and the largest over the inner faces measured on
its read-back by the definition below (a short script, not FoehnCraft's
code):

| part | cells | before | now | read-back, inner faces | FoehnCraft, all faces |
| --- | --- | --- | --- | --- | --- |
| stepped chamber, two bends, 48 facets round | 5,688 | 8.09° | 8.77° | 8.77° | 8.77° |
| stepped chamber, one bend, 48 facets round | 3,384 | 8.09° | 8.77° | 8.77° | 8.77° |
| half tank | 72 | 8.52° | 10.00° | 10.0° | 22.5° |
| half model, rounding 0.5 | 310 | 18.41° | 18.90° | 18.9° | 19.5° |
| half dome | 384 | 13.59° | 14.30° | 14.3° | 14.3° |
| bowl sector, sharp | 44 | 16.91° | 17.09° | 17.1° | 33.2° |
| bowl sector, rounding 0.5 | 44 | 17.31° | 17.37° | 17.4° | 33.5° |
| bowl sector with a thin rim | 39 | 16.94° | 18.00° | 18.0° | 33.6° |
| re-entrant bowl sector | 64 | 15.32° | 16.00° | 16.0° | 42.2° |

The gate now gives FoehnCraft's figure over the inner faces on every
part (to six digits where FoehnCraft's largest is an inner face: the two
chambers and the dome); before, it was up to 1.5° low here. The cells
of part 18's limit, which taper opposite ways beside a ring, are where
the two measures part most: the unit test has two such cells at 72°
that corner averages put at 0°.

*The literature*: the non-orthogonality of a face is the angle between
its normal and the vector that joins the centres of its two cells, the
cell centres being the centroids of their volumes (H. Jasak, *Error
analysis and estimation for the finite volume method with applications
to fluid flows*, PhD thesis, Imperial College London, 1996; J. H.
Ferziger, M. Perić and R. L. Street, *Computational methods for fluid
dynamics*, 4th edition, Springer, 2020). Read: the definitions; no
source code opened.

**Limits.** FoehnCraft's largest figure also takes the boundary faces,
between a cell's centroid and the face's: on the coarse sectors and half
models above (39 to 72 cells) they are the largest, 22° to 42° against
10° to 18° inside. The gate measured inner faces only (part 20 adds the
boundary faces). Its growth is still the ratio of the distances from the
face's average to the two cells' corner averages.

**Rules taken out** (1 try): the angle taken between corner averages
again fails the new unit test.

**Tests.** `tests.rs`:
`non_orthogonality_is_measured_between_the_centroids_of_volumes` (a
channel of two cells, 4 long, on either side of a flat face, the walls
tilted so that one cell is 0.3 thick at one end and 0.1 at the other and
the other the other way round: 72.0° and both cells over 70°, where the
straight channel had none).

### Step 1b, part 20: the gate's angle at boundary faces

**Task.** Since part 19 the gate measures the non-orthogonality of an
inner face as FoehnCraft's reader does, but FoehnCraft's largest figure
also takes the boundary faces: the angle between a boundary face's
normal and the line from its cell's centroid to the face's centroid. On
coarse sectors and half models these are the largest (22° to 42°
against 10° to 18° inside, part 19), so a gate that reads 17° handed the
solver a grid it reads at 33°. The maintainer chose on a card
(2026-12-16) to measure the boundary faces in the gate too.

**Method.** Every face of the trial grid that has no cell on its other
side is a boundary face (a wall, an opening, a symmetry plane, a cut
that stays an interface). Its angle is taken between its area vector,
out of its cell, and the line from the centroid of its cell's volume to
the centroid of its area: the definition FoehnCraft's reader uses
where a face has no neighbour. The face's centroid comes from the fan of
four triangles from its average, as before, but each triangle now
weighs with its area along the face's area vector (its area vector dotted
with the face's) instead of its plain area: on a flat face the two are
the same; on a warped one the plain areas give the triangles that lean
away from the face's normal more weight than their share of its area
vector, and FoehnCraft's figure differed from the gate's in the fourth
digit (19.549° against 19.541° on the rounded
half model, whose largest angle is at a warped wall face). The skewness
uses the same face centroid. `quality3d::measure` gives the boundary
faces' largest angle as its own figure (`max_boundary_deg`); the inner
faces' largest stays as it was, because the 3D trigger of a split
compares two grids by it (whether it should weigh the boundary too is
left open, see the limits). The gate reports the largest over all faces as `max_non_orthogonality_deg`,
FoehnCraft's figure, and the boundary's largest as
`max_boundary_non_orthogonality_deg`. No verdict reads either (BS-31),
so no proposal changes.

**Benchmark** (ALG-16): the gate's largest angle before (inner faces,
part 19) and now (all faces), the boundary faces' largest, and
FoehnCraft's read-back of the same grid (default level; the grid the
proposal confirms):

| part | cells | gate before | gate now | boundary faces | FoehnCraft |
| --- | --- | --- | --- | --- | --- |
| stepped chamber, two bends, 48 facets round | 5,688 | 8.77° | 8.7692° | 1.74° | 8.7692° |
| stepped chamber, one bend, 48 facets round | 3,384 | 8.77° | 8.7703° | 1.74° | 8.7703° |
| half tank | 72 | 10.00° | 22.5156° | 22.52° | 22.5156° |
| half model, rounding 0.5 | 310 | 18.90° | 19.5409° | 19.54° | 19.5409° |
| half dome | 384 | 14.30° | 14.2978° | 6.79° | 14.2978° |
| bowl sector, sharp | 44 | 17.09° | 33.1600° | 33.16° | 33.1600° |
| bowl sector, rounding 0.5 | 44 | 17.37° | 33.4724° | 33.47° | 33.4724° |
| bowl sector with a thin rim | 39 | 18.00° | 33.6135° | 33.61° | 33.6135° |
| re-entrant bowl sector | 64 | 16.00° | 42.1874° | 42.19° | 42.1874° |

The gate now gives FoehnCraft's figure on every part, to the four digits
FoehnCraft's report shows; the largest skewness agrees to six digits
(two parts moved in the sixth digit with the new face weights). Where
the largest is: at a cut plane on the half tank and the three bowl
sectors (a cell that spans a wedge round the axis has its centroid off
the normal through its face's centre on the plane, by about half its
turn and more beside the axis, where the kites are), at a wall on the
rounded half model and the re-entrant bowl, and inside on the chambers
and the dome. A finer level, with more cells round the axis, is the way
down at a cut plane.

*The literature*: for a boundary face the vector from the cell's centre
to the face's centre takes the place of the one between two cell
centres (H. Jasak, PhD thesis, Imperial College London, 1996; J. H.
Ferziger, M. Perić and R. L. Street, *Computational methods for fluid
dynamics*, 4th edition, Springer, 2020); the centroid of a polygon from
a fan of triangles with signed areas is the textbook formula, which a
warped face generalises by taking each triangle's area along the face's
normal. The face geometry was compared with the companion solver's
documented definition (FoehnCraft decision D23: face area vectors and
centroids from a triangle fan about the node average) and checked
against its reader on the grids above. Read: the definitions; no
source code of a third party opened.

**Limits.** The 3D trigger of a split and the check of an inserted
piece still compare the inner faces only (`max_deg`): a split that
turned the cells at a boundary face would not be seen there. The fan
weights differ from FoehnCraft's only on a face twisted so far that one
of its triangles turns against its normal and its centroid leaves the
box of its corners, where FoehnCraft takes plain areas; such a face is
nearly folded. The growth is still taken between corner averages.

**Rules taken out** (6 tries, all caught): boundary faces left out,
the cell's corner average in place of its volume centroid, the face's
corner average in place of its area centroid and the fan's plain areas
each fail the new unit test; the gate reporting the inner faces' largest
alone, or leaving out the boundary's figure, fails the new engine test.

**Tests.** `tests.rs`:
`boundary_faces_are_measured_from_the_volume_centroid_to_the_face_centroid`
(one cell, 1 by 0.1 by 1, its top cut back to half its length: the
leaning face 17.82° off, worked out by hand, with no inner face at all;
then a unit cube with one top corner raised by 0.5: 18.1349° at its
warped top, 18.0676° with plain areas). `tests/block_propose.rs`:
`the_gate_measures_the_angle_at_boundary_faces_too` (the sharp bowl
sector at the default level: its worst angle is at a boundary face,
above 25°, where the inner faces stay below 20°).

### Step 1b, part 21: the ring between two steps of different radius

**Task.** A stepped chamber whose outlet pipe is a fifth narrower than
its inlet pipe (0.4 against 0.5, the twin of part 15 with one bend) was
read at 39.7° of non-orthogonality and a skewness of 0.65, where the
twin with alike pipes reads 8.8° and 0.21. The angle sits in the first
cells of the chamber after the inlet step. The maintainer chose on a
card (2026-12-16) to keep the ring's radius across a step.

**Finding.** In the meridional section the line of the cross field
along the inlet pipe's wall leaves the inlet step's corner at the
inlet's radius and crosses the chamber; the line along the outlet
pipe's wall leaves the outlet step's corner at the outlet's radius and
crosses it the other way. Each ends on the wall beside the other's
corner and is merged into that corner (part 14), so the two join the
same two nodes 0.1 apart, within a mesh size, and rule 2 of part 14
made them one by keeping the first. The line kept was the one from the
outlet's corner: it runs at the outlet's radius over the whole chamber
and rises to the inlet step's corner only at its end. Carried round the
axis it is the outer side of the ring at the pipes' radius, so in the
first cells after the inlet step the ring cell widens by 0.1 along its
0.4 of length while the cell of the outer ring beside it narrows by as
much: the two taper opposite ways and the line between their centroids
leans off the face between them. The stations round the axis carry the
layout as it is; the jump is in the section's layout, not between
stations.

**Method** (`block::cross_field`, `blend`). Where the two lines that
rule 2 merges left from opposite nodes (each runs from its own corner to
the other's), the line of the layout is a blend of the two: each point
of the first, at the share t of its length, moves towards the point of
the second (taken backwards) at the same share of its length, weighed by
t. The line leaves each corner along that corner's own line, and the
difference of the two corners' radii spreads over the whole chamber: on
the twin the line stays within 0.02 of the straight line from corner to
corner, and the ring narrows evenly from the one pipe's radius to the
other's. Two lines that leave the same node are merged as before, the
first kept. With alike pipes the two lines lie on one another and the
blend changes the grid in the fourth digit of the angle.

**Benchmark** (ALG-16): the first line kept (main) against the blend,
on the twins of part 15 at 48 facets round with the outlet pipe, its
bend and its leg narrower (fixture `ducts::stepped_chamber_to`), default
level, the joined grid's gate (the angle and the skewness equal to
FoehnCraft's read-back of the confirmed grid to the four digits its
report shows; the growth is the gate's, the larger ratio of the
distances from a face's centre to its two cells' centres):

| twin, outlet radius | cells | main: angle, skewness, growth | blend: angle, skewness, growth |
| --- | --- | --- | --- |
| two bends, 0.5 | 5,688 | 8.7692°, 0.209, 1.69 | 8.7690°, 0.209, 1.69 |
| two bends, 0.45 | 5,832 | 10.7903°, 0.215, 1.77 | 8.7739°, 0.209, 1.98 |
| two bends, 0.435 | 6,000 | 15.1574°, 0.237, 1.70 | 8.7740°, 0.209, 1.98 |
| two bends, 0.4 | 6,252 | 25.8902°, 0.441, 1.69 | 8.7614°, 0.209, 1.97 |
| one bend, 0.5 | 3,384 | 8.7703°, 0.209, 1.69 | 8.7695°, 0.209, 1.69 |
| one bend, 0.45 | 3,144 | 19.9422°, 0.260, 1.80 | 8.7263°, 0.209, 1.97 |
| one bend, 0.435 | 3,672 | 26.3210°, 0.365, 1.74 | 8.7396°, 0.209, 1.96 |
| one bend, 0.4 | 4,092 | 39.6655°, 0.650, 1.61 | 8.6911°, 0.209, 1.94 |

The cells are the same; the smallest scaled Jacobian is 0.793 on every
twin (0.786 on main with two bends and the outlet at 0.4), and
FoehnCraft's largest volume ratio 1.91 (1.97 on main with one bend and
the outlet at 0.4). The other parts of part 20 (the half tank, the
rounded half model, the half dome, the three bowl sectors and the
re-entrant bowl sector) give the same figures to the four digits: their
sections have no two lines that join the same nodes from opposite ends.
A straight line between the two corners was not tried as a third: on
these sections the blend lies within 0.02 of it, and near a corner on a
curved wall a chord would leave the field's direction.

**Limits.** The gate's largest growth on the twins with a narrower
outlet rose from 1.61 to 1.80 on main to 1.94 to 1.98: it is across the
ring's outer line beside the inlet step, between a ring cell and the
first cell of the outer ring. The ring is now thicker there than towards
the outlet, and the grading across the axis (part 18) gives one size for
each distance from the axis, so the outer ring's first cell there is
sized from the ring's thinner cells further along. A grading across that
follows the ring's line, in place of the distance from the axis, would
take this out. Only two lines that join the same two nodes are blended:
two lines between different corners that run side by side over a
chamber stay a thin strip of patches, which no chord collapse takes out
yet (part 14).

**Rules taken out** (4 tries): the blend left out, the second line taken
in its own order, and the weights the wrong way round each fail the new
unit test; the blend left out also fails the new engine test (40°).
Blending whatever nodes the two lines leave from fails nothing and is
kept as a guard: no section of the tests has two lines that leave the
same node and stay within a mesh size of each other, and blending such a
pair would turn the line back to its own start at its end.

**Tests.** `cross_field.rs`:
`a_line_merged_from_two_corners_runs_from_the_one_to_the_other` (the
meridional section of a pipe of radius 1 into a chamber of 3 and out
into a pipe of 0.9: four patches, and the merged line within 0.02 of
the straight line between the corners). `tests/block_propose.rs`:
`a_ring_runs_from_step_to_step_where_the_outlet_pipe_is_narrower` (the
twin with one bend and the outlet pipe at 0.4, 36 facets round:
complete, joined at its cut, the gate good, the largest angle below 12°
and the skewness below 0.3).

**Literature.** Part 14 read the merge of two lines as the narrowest
case of the chord collapse of Viertel, Osting and Staten (2019). The
blend is the linear interpolation between two curves by the share of
their lengths, the one-dimensional case of transfinite interpolation
(W. J. Gordon and C. A. Hall, *Construction of curvilinear co-ordinate
systems and applications to mesh generation*, International Journal for
Numerical Methods in Engineering 7, 1973). Read: the publications; no
code.

### Step 1c, part 1: periodic pairs in the patch map

**Task.** BS-26 asks for one sector of a repeating part whose two cut
faces are a periodic pair that matches node for node under the turn
between them (FC-13), and BC-04 for a patch role `periodic` that names
its partner and that motion. The maintainer chose the periodic passage
on a card (2026-12-16). Part 1 is the pair in the patch map: set, checked
on every read, carried through the patch tools and written to the case
skeleton. No mesher makes a pair yet; part 2 makes the block grid of a
sector match across its cut faces.

**What FoehnCraft reads.** FoehnCraft (its module `periodic`, main of
2026-12-16) pairs two boundaries named in the case with
`type = "periodic"`, `partner` and an optional `translation`, and matches
their faces node for node within 1e-6 of the square root of a face's
area; a turned pair is named in its decisions (D29) but not built. Its
mesh reader takes the boundary names, not the roles. So a turn can be
written to the case only as a note until FoehnCraft pairs turned faces,
which the open card of 2026-12-16 asks the maintainer to schedule.

**Method** (`patches::PatchSurface::plane_motion`, `set_periodic`,
`check_pairs`; `handoff::Motion`). A pair is two patches with the role
periodic, each naming the other in `periodic.partner` with the motion
that carries it onto the other: a translation t, or a turn by the angle
θ about the axis through the point p along k, x ↦ p + R(x − p) with R
from Rodrigues' formula. The partner carries the motion back (−t, or the
turn by −θ). The two faces of a pair face each other through the domain,
so the motion carries the outward normal of the one onto the inward
normal of the other.

*The motion from two planes.* For two plane patches with outward unit
normals na, nb and area centroids ca, cb: when na = −nb the planes are
parallel and face apart, and the motion is the translation cb − ca.
Otherwise they meet in a line along d = na × nb / |na × nb|; the turn
about d by θ = atan2((na × (−nb)) · d, na · (−nb)) takes na onto −nb,
and a negative θ is written as −θ about −d, so that the angle named is
positive about the axis named. The point is the point of the line
nearest the middle of the two centroids, the solution of na · x =
na · ca, nb · x = nb · cb and d · x = d · (ca + cb)/2. Two planes that
face the same way (na = nb) have no such motion, and a patch whose facet
normals do not all lie within about 0.003° of their mean has no plane:
for both the motion must be given.

*The checks.* Every read of a map checks each pair: the motion carries
the patch's area centroid onto the partner's; the partner's motion
brings it back; the two areas are the same; and the patch's area vector
(the sum of area times outward normal over its facets) turned by the
motion is the partner's turned round. Each must hold within 1e-5, the
centroids of the part's largest extent, the areas and the area vector of
the larger area. Before that, each patch on its own: the role periodic
goes with a partner and a partner with the role periodic, a motion has
finite numbers and a turn an axis, and the partner exists, is another
patch and names this one back. A map with a pair is version 1.1; a map
without one stays 1.0, so earlier builds keep reading every map they
could read before.

*The tools.* `patch.set_role` with the role periodic and a `partner`
makes the pair (the motion found from two planes, or `motion` given);
`patch.set_role` refuses the role periodic without a partner, and so do
the selections and the merge. Another role on a paired patch, a selection
or merge that changes one of its sides, a split of one, or pairing it
anew ends the old pair: the other side's role becomes unspecified and
the result lists it in `change.unpaired`, so that no map is written with
a side that names a partner it lost. A rename keeps the pair. The case
skeleton writes `type = "periodic"` and the partner on both patches, and
the motion on the first of the two in the map only, since FoehnCraft
refuses a pair whose motion is given on both sides: a translation as
FoehnCraft reads it, and a turn as a TODO line with the keys agreed with
FoehnCraft's thread on 2026-12-16 commented out (`rotation_origin`,
`rotation_axis`, `rotation_angle` in degrees, the motion that carries
the boundary onto its partner, as `translation`). `kofl mesh` (and with it `--plan` and the motion bundle) and block
grids refuse periodic patches with the fix (the role symmetry on the cut
faces meshes the sector with mirror planes): until a mesher matches the
two faces node for node, a mesh that only names a pair would be a
partial result presented as a whole one (AG-08). For the distance and
flow fields of the proposals a periodic face carries no flux and is no
wall, as a symmetry face.

**Benchmark** (ALG-16). The classical way to find a rigid motion between
two faces is the best rotation between two point sets: the closed form
of Kabsch (1976) or Horn (1987, by unit quaternions), and iterated
closest points (Besl and McKay 1992) when no points are paired. The two
cut faces of an STL are not triangulated alike (their facets are what
the export made of each plane), so the closed forms have no pairs to
work on, and closest points start from a guess and find a local fit. The
motion from the two planes uses only what any triangulation of the two
faces gives exactly, the planes' normals and the area centroids, and
needs no pairing. On the public fixtures:

| fixture (45° sector unless named) | facets per side | motion found | angle off 45° | centroid, back, area, area vector | the same written to 6 digits |
| --- | --- | --- | --- | --- | --- |
| bowl, sharp section | 39 | 45° about +z through the axis | 0 | ≤ 1.4e-16 | ≤ 7.6e-9 |
| bowl, rounding 0.2 | 45 | the same | 0 | ≤ 1.4e-16 | |
| bowl, rounding 0.5 | 45 | the same | 7e-15 | ≤ 2.8e-16 | |
| bowl with bumps on its wall | 39 | the same | 1.4e-14 | ≤ 2.1e-16 | |
| re-entrant bowl | 86 | the same | 0 | ≤ 1.4e-16 | ≤ 3.2e-8 |
| ring (rim) | 39 | the same | 0 | ≤ 2.6e-16 | ≤ 1.6e-7 |
| section with a knife edge | 23 | the same | 0 | ≤ 1.7e-16 | |
| unit box, floor and ceiling | 2 | translation (0, 0, 1) | | 0 | |

The four figures are relative (to the part's size, or to the area), as
the check takes them, recomputed from the STL apart from the tool. The
fixtures write their coordinates to the last digit, so the pairs repeat
to round-off. Written as a CAD export writes an STL, to 6 significant
digits, three of them reach 4.8e-9 to 1.6e-7, at least 60 times below
the tolerance, and the turn found stays 45° to the digits shown. A turn
off by more than 0.0012° to 0.0017° is refused (the cut faces' centroids
lie 1.0 to 1.7 from the axis on parts of size 3 to 4).

The nodes of the step 1b grids of the same sectors do not match across
the two cut faces: the nodes of the one face turned by the sector's
angle lie 1.5e-5 to 7.2e-5 from the nearest node of the other (a part of
size 4, so 4e-6 to 1.8e-5 of it): close, but not the same. Part 2 gives
the second face the turned nodes of the first and checks the match with
FoehnCraft's tolerance.

**Limits.** The checks compare centroids, areas and area vectors, not
the two faces' shapes facet by facet: two different faces with the same
three would pass; the node match of part 2 is the full check, on the
mesh. The motion is found only between two planes: the periodic faces of
a vaned passage are curved and need the motion given, until the symmetry
detection of BS-26. A surface file (MurmelCraft) carries roles but no
partner, so a periodic role read from one is refused with the fix.
FoehnCraft pairs translated faces only (FC-13). No mesher writes a pair.

**Rules taken out** (50 tries over 41 rules, each
rule taken out alone and the tests of the patch maps, the regions, the
block grids, the motion and the command line run): in the first round
33 were caught (and later the one-sided motion of the skeleton,
added after reading FoehnCraft's pairing). The six not
caught were the area check (on flat sides the area vector check holds
the areas equal too), the merge of a periodic patch alone, the
selection's refusal of the role periodic and its version, and the two
halves of the split's rule; the box with ridges (a roof over a flat
floor 12 % larger, and a floor of two planes that splits) and four lines
in the first test catch all six now. The pairing read back from a
proposal's map (`block_propose::patch_map`) is kept with its reason: no
route hands a pair to a proposal yet, since `kofl mesh` refuses periodic
patches first; part 2 makes it reachable and tests it.

**Tests.** `handoff.rs`: `a_periodic_motion_turns_about_its_axis_and_back`
(a quarter turn about a line off the origin, its inverse, a translation).
`tests/patches.rs`:
`two_cut_planes_become_a_periodic_pair_with_the_motion_between_them`
(the 45° bowl sector's cut planes: 45° about +z through the axis, the
partner the turn back, through JSON, a rename, a selection, a merge, a
role change and the skeleton; the unit box's floor and ceiling: the
translation (0, 0, 1); the floor and a side: a quarter turn, and the
ceiling leaves its pair), `a_periodic_pair_that_does_not_repeat_is_refused`
(a turn by 40°, a curved partner, a patch its own partner, the partner's
motion the same way, a half turn that lands the centroid but faces the
floor the wrong way, a partner that names another patch, a pairing under
another role, a motion without an axis, periodic without a partner, a
pair under version 1.0, the role periodic set without a partner),
`a_flat_face_and_a_roof_over_it_are_no_periodic_pair` (a translation
that lands the floor's centroid and area vector on a roof 12 % larger)
and `a_split_ends_the_pair_of_the_patch_it_splits` (a floor of two
planes paired with a ceiling of the same shape, then split at its
ridge).
`regions.rs`: `periodic_faces_carry_no_flux_and_are_no_wall`. `block.rs`:
`a_block_grid_with_a_periodic_patch_is_refused`. `kofl.rs`:
`a_periodic_pair_is_set_written_to_the_case_and_refused_by_the_mesher`
(the registry from `patch.propose` to `bc.skeleton` on the unit box,
`kofl mesh` refusing the map, and a partner with the role wall refused).

**Literature.** W. Kabsch, *A solution for the best rotation to relate
two sets of vectors*, Acta Crystallographica A 32, 1976. B. K. P. Horn,
*Closed-form solution of absolute orientation using unit quaternions*,
Journal of the Optical Society of America A 4, 1987. P. J. Besl and
N. D. McKay, *A method for registration of 3-D shapes*, IEEE PAMI 14,
1992. O. Rodrigues, *Des lois géométriques qui régissent les déplacements
d'un système solide dans l'espace*, Journal de Mathématiques Pures et
Appliquées 5, 1840 (the rotation formula). No code read.

### Step 1c, part 2: periodic pairs in block grids

**Task.** Part 1 set the pair in the patch map; part 2 makes the block
grid of a topology whose two cut faces are a pair match across them node
for node (BS-26, FC-13), checks that in the written mesh as FoehnCraft
pairs it, and measures the pair's faces as the inner faces they are.
Proposals still give a sector's cut faces the role symmetry; writing the
pair from a patch map's pair is the next part.

**Where the gap came from.** Two causes, both small. The variational
smoother slides every flat piece of the boundary in its plane, each on
its own: the two cut planes of a sector are two pieces, and their nodes
drift apart by 1.5e-5 to 7.2e-5 (part 1). And the cut faces of a rounded
section lie on other facets than their images: the proposal takes the
section at each cut plane from the facets there, so the block corners of
the two cut faces of the rounded bowl differ by up to 7.2e-5 (1.8e-5 of
the part) in the topology already.

**Method** (`block_periodic`: `pairs`, `nodes`, `close`, `check`,
`quality`; `quality3d::measure_paired`).

*The topology.* A pair is two patches with the role periodic, each with
`periodic`: the partner and the motion that carries the patch onto it,
the object of the patch map (part 1). A topology with a pair has the
version 1.1; 1.0 stays readable. The check, on every read: the role and
the partner go together, the motion has finite numbers and a turn an
axis, the partner exists, is another patch and names this one back, its
motion brings the first side's corners back (within 1e-5 of the part),
the two sides have as many block faces, and every block face of the
first side, its corners carried by the motion, has the corners of a block
face of the second within a quarter of the first side's shortest block
edge: the corners of a faceted part's two cut faces differ by a little,
the corners of two block faces by a block edge.

*The grid.* After TFI every node of the second side is matched to the
image of a node of the first: the images go into a hash grid whose cell
is a quarter of the first side's shortest grid edge, each node of the
second side takes the nearest image in the 27 cells around it, within
that quarter, one for one; a node without one, or two on one, are
refused with the node. Then the grid algorithm runs as before. At its
end every node of the second side is set to the image of its node of the
first, x_b = m(x_a); a node on both sides (on the axis of a half model,
whose two cut halves are one plane) is first set onto the axis, the
nearest point of the line the turn leaves in place, since the smoother
lets it drift in the plane. The report gives each pair's nodes and the
largest move (`smoothing.periodic`).

*The written mesh.* The check takes the pair as FoehnCraft does: every
face of the first side, its nodes carried by the motion, must be a face
of the second whose nodes lie within 1e-6 of the square root of the
face's area (a hash grid on the faces' node averages finds it), and the
first face's area vector turned by the motion must be the second's
turned round within 1e-6 of the area: the two faces face each other
through the domain. Anything else is refused, whatever made the grid;
the report gives each pair's faces and largest node and area gaps
(`periodic`), and `checks` says that it ran.

*The measure.* `measure_paired` takes a face of the second side whose
nodes are all matched as its partner face of the first, with the cell
behind it carried back by the motion's inverse: the angle, the growth
and the skewness of the face are those between the first side's cell
and the carried cell, as for any inner face. The gate of the proposals
keeps the plain measure until proposals write pairs.

*Edits.* `block.set_patch` keeps a pair through a rename (the partner
names the new name) and ends it when it gives one side another role: the
partner's role becomes unspecified and `change.unpaired` names it. It
does not set the role periodic: a pair is given with both sides in the
topology. Other edits that break the repeat are refused by the check.

**Benchmark** (ALG-16). The usual practice of structured grid generators
is to copy the grid of a periodic face onto its partner under the
transform and then to hold the copy, or to smooth both with the cells
across the pair as neighbours (a periodic stencil). Compared here on the
seven public parts of revolution: TFI alone (the faces match by
construction, but nothing is smoothed), the chosen variational grid with
each side sliding and then closed, and the mirror-plane grid of step 1b
for reference. The angles and skewness are the measure with the pair's
faces as inner faces (inner, the largest at an inner or pair face;
boundary, the largest at the other boundary faces; pair, the largest at
a pair face, from the written mesh by a script apart from the engine).

| part (turn) | cells | closed by | written gap | TFI: inner / boundary / skew | chosen: inner / boundary / skew | pair faces | mirror planes: inner / boundary / skew |
| --- | --- | --- | --- | --- | --- | --- | --- |
| bowl, sharp (45°) | 44 | 3.5e-5 | 0 | 31.18 / 21.32 / 0.411 | 17.08 / 15.50 / 0.327 | 0.0015° | 17.09 / 33.16 / 0.149 |
| bowl, rounding 0.5 (45°) | 44 | 7.2e-5 | 0 | 31.84 / 20.38 / 0.423 | 17.38 / 15.38 / 0.331 | 0.0025° | 17.37 / 33.47 / 0.148 |
| ring (rim, 45°) | 39 | 1.5e-5 | 0 | 34.56 / 7.73 / 0.428 | 18.01 / 5.76 / 0.332 | 0.0001° | 18.00 / 33.61 / 0.162 |
| re-entrant bowl (45°) | 64 | 1.7e-5 | ≤ 3.7e-16 | 28.00 / 43.08 / 0.390 | 16.00 / 42.19 / 0.321 | 0.0004° | 16.00 / 42.19 / 0.231 |
| half tank (180°) | 72 | 2.3e-8 | 0 | 11.10 / 10.83 / 0.292 | 10.00 / 8.43 / 0.248 | 0.0000° | 10.00 / 22.52 / 0.248 |
| half bowl, rounding 0.5 (180°) | 310 | 1.5e-4 | 0 | 26.28 / 24.25 / 0.245 | 18.90 / 19.54 / 0.159 | 0.029° | 18.90 / 19.54 / 0.159 |
| dome (180°) | 384 | 1.8e-5 | 0 | 23.22 / 5.19 / 0.261 | 14.30 / 6.79 / 0.195 | 0.0012° | 14.30 / 6.79 / 0.195 |

The parts are of size 2 to 4; the gaps are relative to the face size,
the moves in the part's units (at most 3.8e-5 of it). The chosen grid is
the mirror-plane grid to four digits away from the pair, and across the
pair the angle is gone: the 33° to 34° FoehnCraft reads at the mirror
planes of the 45° sectors were the cut faces measured as boundaries. TFI
matches as well but leaves 28° to 35° inside. What the pair shows
instead is skewness: across the cut faces of a 45° sector the cells are
wedges, thin in angle, whose centroids lie further out than their
faces', so the line between the two cells crosses the face beside its
centre (0.32 to 0.33, now the largest skewness of these sectors; the
script measures the same to six digits). The re-entrant bowl keeps its
42° at a wall. FoehnCraft reads all seven meshes with the same cells and
takes the turned pairs as two boundaries (its angles are the mirror
planes' figures) until it pairs turns. A translated pair it pairs: the
O-grid pipe (radius 0.5, length 2, 1,056 cells) with its two ends paired
by the translation (2, 0, 0) is read with 132 face pairs, and the
periodic flow at a mass flow for a mean velocity of 0.1 (Re = 1)
converges in 66 iterations to a driving gradient of 0.3252 Pa/m against
0.32 of Hagen and Poiseuille (1.6 %, the polygon of the wall included),
the wall force 0.505 N against 0.503.

A smoother that held the second side as the copy of the first would
make the same grid here, since the variational smoother slides every
flat piece and the moves that close the pair are at most 3.8e-5 of the
part. The periodic stencil, which would let the cells across a pair pull
on each other, is not built: on these parts nothing is left for it at
the pair (0.03° at most), but on a vaned passage with curved periodic
faces it may be.

**Limits.** The two sides slide on their own and are closed after the
smoother (no periodic stencil). A node on both sides is set onto the
axis after the smoother, which let it drift by up to 1.5e-4. Proposals
do not write the pair yet, and `kofl mesh` on a surface refuses periodic
patches; the pair is given in the topology. A pair beside a
non-conformal interface is checked in the written mesh but not tested.
FoehnCraft pairs translated faces only (FC-13).

**Rules taken out** (32 tries over 32 rules, each taken out alone and
the tests of the block topologies and grids run): in the first round 9
were caught; the refusal test then got the cases each other guard needs
(a motion back that is not the inverse, a motion without an axis, a
partner that does not exist, the patch itself, a third patch, a pairing
under another role, a block face more, the topology's check without a
grid), and the written mesh two tests (a node moved by 1e-4, and half a
turn across the pipe that carries the inlet onto the outlet node for
node, its cells on the same side). Now 24 are caught. Kept with their
reasons: the equal node counts (the counts of both sides come from
shared chains in every topology tested; a side with other counts is
refused by the node match as well, with a less precise message), one
node of the first side to one of the second (two nodes on one leave a
node of the first alone, which the written mesh's check refuses), the
equal face counts of the written mesh (the topology's check and the node
match give both sides the same faces in every block grid; the count
guards meshes joined non-conformally), and a proposal piece's pair kept
when pieces are joined (no piece has a pair until proposals write them).
Taken out of the code: the one-for-one bookkeeping of block faces and of
written faces (the topology's check refuses a face listed twice, and two
faces have two images), the refusal of a node on both sides of a
translation (no translation leaves a node where it is), and the periodic
patches as sliding planes of the smoother: the variational smoother
slides every flat piece anyway, and in the set-up of TFI and the
elliptic grid the two planes through the axis of a sector left a node
without a stencil (TFI refused the 45° sectors until it was taken out).

**Tests.** `tests/block_periodic.rs`:
`a_sector_whose_cut_faces_are_a_pair_repeats_node_for_node` (the sharp
and the rounded bowl sector: closed, written gap below 1e-12, the same
cells as with mirror planes, the cut-plane angle gone),
`a_translated_pair_is_written_matching_with_every_volume_algorithm`
(the pipe with TFI and the variational grid),
`a_pair_that_does_not_repeat_is_refused` (the cases above and two sides
graded differently), `an_edit_of_one_side_keeps_or_ends_the_pair`,
`a_half_model_paired_by_half_a_turn_keeps_its_axis_nodes_on_the_axis`,
`a_pair_whose_faces_do_not_face_each_other_is_refused`. `block.rs`:
`a_block_grid_with_a_periodic_patch_without_partner_is_refused` (was
`a_block_grid_with_a_periodic_patch_is_refused`),
`a_periodic_pair_that_does_not_match_in_the_written_mesh_is_refused`.

**Literature.** J. F. Thompson, B. K. Soni and N. P. Weatherill (eds.),
*Handbook of Grid Generation*, CRC Press 1999 (periodic boundaries of
structured grids, as general background; not reread for this part).
Rodrigues 1840 for the turn (part 1). No code read.

### Step 1c, part 3: the pair from the patch map

Task (maintainer's card of 2026-12-16: sector with matching cut faces): a
sector whose cut faces are paired in the patch map comes out of
`kofl mesh --mesher block --plan` and `--confirm` with the pair, without
editing `blocks.json` by hand.

Where the gap came from: the proposal wrote each patch of the map into the
blocks with its role but without its pairing (`periodic: None` where the
block faces are put on patches), and `kofl mesh` refused a map with
periodic patches before any mesher was chosen.

Method: where the proposal puts block faces on patches, a patch with the
role periodic takes the partner and the motion of the map's patch of that
name, unchanged (the blocks lie in the coordinates of the part), and the
topology then has the version 1.1; joining regions keeps that version. The
gate measures the trial grid with the pair's faces as inner faces
(`block_periodic::quality`, part 2), so its angle is the one the solver
sees. `kofl mesh` refuses periodic patches only when the map goes to a
mesher other than the block proposal.

Check on the four public 45° sectors (`patch.propose`, the flat ends
walls, `patch.set_role` with role periodic and partner, then the two
`kofl mesh` steps):

| part | gate angle, mirror planes | gate angle, pair (inner / boundary) | written node gap | FoehnCraft cells |
| --- | --- | --- | --- | --- |
| bowl, sharp | 33.16 | 17.08 / 15.50 | 0 | 44 |
| bowl, rounding 0.5 | 33.47 | 17.38 / 15.38 | 0 | 44 |
| ring (rim) | 33.61 | 18.00 / 5.76 | 0 | 39 |
| re-entrant bowl | 42.19 (wall) | 16.00 / 42.19 (wall) | 0 | 64 |

The nodes are those of part 2's grids with the pair given by hand, to
round-off (6e-16), in another order. No other method was weighed: the
pair is data the engineer gave, carried as it is.

Limits: `patch.propose` still gives the cut faces the role symmetry, so the
pair is one `patch.set_role` call; a half model has one cut patch and
cannot be paired in the map; a pair split across several proposed regions
is not tested (each region's trial grid would hold one side only and go to
the next route); the other meshers of a surface refuse periodic patches.

Rules taken out: carrying the pairing, the version 1.1 and the gate's
paired measure are each caught by
`a_sector_proposed_from_a_paired_map_keeps_the_pair`; letting `kofl mesh`
refuse the block route too is caught by
`a_bare_sector_with_paired_cut_faces_is_blocked_and_meshed_matching`.

### Step 1c, part 4: the whole part from turned copies

Task (maintainer's card of 2026-12-16: full part by rotated copies): BS-26
asks for both outputs of a blocked sector, the periodic sector and the
whole part as rotated copies. The whole part is also the only sector mesh
FoehnCraft can solve before it pairs turned faces.

Method: the written sector (part 2: its second cut face the image of the
first, node for node) is copied `n = 360°/θ` times, copy `k` turned by
`kθ` about the pair's axis. The pair's node map (`twin`: each node `b` of
the second side and the node `a` of the first it is the image of) welds
node `b` of copy `k` to node `a` of copy `k + 1`, the last copy to the
first: since `b = m(a)`, `m^k(b) = m^(k+1)(a)`, so the welded nodes lie on
each other to round-off and no search or tolerance is needed. A node on
both sides (on the axis) is welded through every copy into one. The
cells are the sector's cells, renumbered; the two periodic patches drop
out, as their faces are now shared by two cells; the other patches are
copied. `HandoffMesh::from_cells` builds the faces, and refuses a face
shared three ways or a boundary face no cell has, so a wrong weld cannot
pass. Settings key `output.full_part` (block topology only).

Alternative weighed: grid the whole part as one topology (the sector's
blocks copied and the grid built over all of them, as the whole-part route
of part 13 does for a part of revolution). It smooths across the cut
faces, but the copies then differ by round-off and smoothing order, so the
whole part no longer repeats exactly, and it costs n times the smoothing.
Copying the mesh keeps every copy identical and costs no smoothing.

Check (four public 45° sectors, the paired blocks of part 3, FoehnCraft
`foehn mesh` read-back):

| part | copies | cells | volume / 8 sectors - 1 | FoehnCraft largest angle | skewness |
| --- | --- | --- | --- | --- | --- |
| bowl, sharp | 8 | 352 | < 1e-9 | 17.08 | 0.327 |
| bowl, rounding 0.5 | 8 | 352 | < 1e-9 | 17.38 | 0.331 |
| ring (rim) | 8 | 312 | < 1e-9 | 18.00 | 0.332 |
| re-entrant bowl | 8 | 512 | < 1e-9 | 42.19 (wall) | 0.321 |

FoehnCraft's largest angle is the paired measure's inner angle of part 2:
the 33° at the cut planes is gone, the boundary is the walls and the flat
end only. The same bowl blocked as a whole part round its axis (part 13
route, from the whole bowl's surface): 448 cells, smallest scaled
Jacobian 0.78 (copies 0.61), FoehnCraft 16.59° and skewness 0.17 (copies
0.33), volume equal to 5e-5. For a part that is itself a body of
revolution the whole-part route gives the better cells near the axis (no
kite split); the copies are for parts that repeat but are not revolved
(a vaned passage) and for a whole part that matches the periodic sector.

Limits: one turned pair only (several pairs, or a translation, are
refused); mirrored copies are not built; `mesh.msh` is refused with the
whole part (its writer takes the block grid, which holds one sector); the
report's `cells`, `blocks` and `edges` stay the sector's.

Rules taken out: welding to the same copy instead of the next, the turn
that divides the full turn, the Gmsh refusal, the surface's refusal of the
key and the key in the written settings are each caught by a test (see
the feature list). Kept with the reason: one pair only (no route makes a
sector with two pairs; with two, the second pair's patches would stay as
boundaries), the check for faces turned inside out (the sector's own check
already holds for every copy, which is the same cells turned), the
refusal of non-conformal interfaces (no sector with an interface is
proposed), the check that the pair's nodes are nodes of the written
sector (they come from the same grid), and `volume.vtu` from the whole
part (the viewer file; no test reads it).

### Step 1c, part 5: the turn in the case skeleton, checked in FoehnCraft

FoehnCraft pairs turned faces since its PR 425, with the keys agreed in
part 1 (`rotation_origin`, `rotation_axis`, `rotation_angle`, on one side
of the pair). `bc.skeleton` now writes them in place of the TODO note, on
the first side of the pair in map order, every number to its last digit
(`{:?}` of the double): FoehnCraft matches a turned face within 1e-6 of
the face's size, and seven significant digits of a point four units from
the axis would use most of that. The test reads the TOML back and finds
the map's motion to the bit.

Check with FoehnCraft's main: laminar flow between a turning inner
cylinder (radius 0.05, 10 rad/s, about z) and a fixed outer one (0.10),
ν = 5e-4, a 45° sector one cell layer thick with mirror planes at top and
bottom, KoflCraft block mesh of 192 cells (8 across the gap, 12 across
the angle), the cut faces a turned pair; and the whole ring as 8 turned
copies (part 4, 1,536 cells, no pair). Both converge (820 and 773
iterations); the sector's velocity equals the ring's in its first copy to
2.4e-11 and every copy is the sector's velocity turned to 2.6e-11, the
solver's tolerance. The azimuthal velocity is within 2.2 % of the wall
speed of the exact u = A r + B / r on this coarse grid.

Finding: FoehnCraft refuses the bowl sectors and the rim sector of parts
2 to 4 (`BC030`, a cell touches both sides): a sector that reaches its
axis has a cell at the axis corner of the wedge with a face on each cut
plane, and the turn carries the one onto the other, so the cell would be
its own neighbour across the pair. No hexahedral blocking of such a sector
avoids that cell; told to FoehnCraft. Until it accepts such a cell, those
sectors are solved as the whole part by turned copies (part 4).

### Step 1c, part 6: the vaned wheel test part, where blocking stops

Maintainer's card of 2026-12-16: vaned wheel test part. The fixture of
BS-32 for a flow passage, scripted with round numbers
(`test-fixtures/ducts.rs`, `vaned_sector`): one passage of a made-up
wheel of eight vanes, an axial passage between a hub of radius 1 and a
shroud of radius 2 about the z axis, from the inlet at z = -2 to the
outlet at z = 2, cut out between the planes at 0° and 45°. The vane runs
from hub to shroud along the radius, half way between the cut planes; its
section at every radius is an ellipse in angle and height (chord 1.2 along
z, half thickness 0.06 rad), so it is 0.12 thick at the hub and 0.24 at
the shroud. 4,960 facets; the surface is closed, every edge is met once
each way, and its volume is within 0.06 % of the exact 4.5427 (the facets
are chords of the hub and the shroud). No stagger and no camber: the cut
faces are planes, the simplest passage that is still a blade passage.

What the tools do with it, as an engineer brings it from the bare surface
(test `a_vaned_wheel_passage_is_read_as_a_blade_passage_and_said_what_is_left`,
since part 8 `a_vaned_wheel_passage_is_blocked_whole_as_a_stack_from_hub_to_shroud`,
which expects the passage blocked):

1. `patch.propose` finds no sector: it pairs two cut faces only where they
   meet on the axis, and here the hub lies between them. One cut face
   becomes a box side to give a role, the other joins the walls. The way
   out by hand works: the 45° plane picked out of the walls by
   `patch.select_plane`, inlet and outlet given their roles, and
   `patch.set_role` with the role periodic finds the turn of 45° about the
   z axis from the two planes.
2. `block.propose` reads no sector, because the vane is no surface of
   revolution. The region proposal splits the passage along the flow as
   section 3 of this note expected: the run before the vane and the run
   after it (31 % of the volume each), the split at the leading edge and
   the merge at the trailing edge (4 % each), the two channels beside the
   vane (14 % each, kind obstacle), and two thin pieces between the runs
   and the split or merge (1 % each). The same comes out with the cut
   faces as mirror planes.
3. Nothing is blocked. Each piece says what it waits for:
   - the runs, 62 % of the volume: no sweep stations. A station is a level
     set of the flow potential that crosses the region's wall in one
     closed loop; here it crosses the hub and the shroud in two arcs that
     the cut faces part, so no level counts. A duct with cut faces at its
     sides is not swept yet.
   - the channels, 28 %: the O-grid round a body with H blocks beside it
     (BS-27, BS-28) is not built.
   - the split and the merge, 8 %: no junction templates yet.
   - the thin pieces, 2 %: no product structure; the polyhedral mesher.

So the cheapest next step is in the runs: the loop of a station closed
across the cut faces (wall and cut face together), which blocks most of
the volume. The channels need the O-grid round the vane, and the split
and the merge need it too, since they are the ends of that O-grid's H
blocks. `patch.propose` pairing cut faces that do not meet is small and
independent.

### Step 1c, part 7: the vaned passage as a stack, the algorithm

Maintainer's cards of 2026-12-16: overview and plan first, then the route
for the vaned passage, stack from hub to shroud. The plan (one document,
three larger steps with visible results) asks first for the test passage
of part 6 blocked whole by `--plan`. This part is its algorithm, fed the
vane, the hub and the shroud by hand; the proposal finds them in the next
part. Module `mesh_algorithms::block::passage`, function `stack`.

**Method**, as turbomachinery meshers block a passage:

1. *Stations.* The meridional curves of hub and shroud (position `a` along
   the axis, radius `r`), each read by its share `u` of its length, give
   the station of span share `t` as `(1 - t)·hub(u) + t·shroud(u)` turned
   about the axis: a blade-to-blade surface of revolution, the S1 surface
   of [Wu 1952](https://ntrs.nasa.gov/citations/19930083325) (NACA TN 2604).
   Nine stations from hub to shroud.
2. *Plane.* On a station `m' = ∫ dm / r` and the angle `θ` are conformal
   coordinates (`ds² = r² (dm'² + dθ²)`): an angle in the plane is the
   angle on the surface, and the cut faces are the lines `θ = 0` and
   `θ = pitch`.
3. *Vane section.* Every vane vertex gets its station `(u, t)` by Newton's
   method; the section at `t` is the level line of `t` on the vane's
   triangles, one closed loop. A level through a vertex gives one point,
   not one per edge, and so does a level just beside a row of vertices
   (the hub's and the shroud's are read 1e-6 inside the vane): points
   closer than 1/1000 of the loop's mean spacing are one.
4. *Layout.* Sixteen blocks: a ring one block thick round the section, cut
   at the leading edge, at the two nose corners where the wall has turned
   by 45° and at the same three at the trailing edge, and ten H blocks out
   to the inlet, the outlet and the two cut lines. This is the classic
   blocking of a blade passage, C and H grids stacked from hub to tip
   ([Chen and Schwab 1988](https://ntrs.nasa.gov/api/citations/19880020694/downloads/19880020694.pdf),
   NASA TM 101330), with the ring of this crate's multi-element template
   (5 % of the chord thick, at most 30 % of a gap). The lines from the
   ring to the cut lines meet both cut lines at the same `m'`. The two cut
   sides then carry the same corners, one the other turned by the pitch.
5. *Stack.* One block layer from the hub station to the shroud station,
   its edges along the span splines through the stations between.
6. *Cells.* Even cells of one size (the vane's perimeter at the middle
   station over 16), but along the vane's sides, the ring's outer sides
   and the cut lines beside them: those start at both ends from the cell
   across the ring grown once (two-sided law), so the cells round the ring
   do not jump where the short nose and tail meet the long sides.

**Check** (unit tests in the module): a round section gets its corners
every 45°; the test passage of part 6 (its vane rebuilt from the same
ellipse, 64 points spread by the turn of their normal) stacks into 16
blocks without a folded cell, and every node of the first cut face,
turned by 45°, is a node of the second within 1e-9; its cells lean less
than 35° at inner and wall faces, grow less than 3 times and keep the
scaled Jacobian above 0.7. The vane of the part 6 fixture itself (48
points even in the ellipse's parameter, its wall turning 66° at the nose
point) keeps its six corners apart at hub and shroud; before the near
points were merged, the nose corner fell on a point 1e-7 from the leading
edge there, a hub face with two corners on one point (found when the
proposal ran on the fixture). The hub and the shroud faces lie on their
cylinders here; in the proposal the STL holds them.

**Benchmark** (ALG-16): six variants of the ring and the cell rules on the
test passage, measured as the gate measures (`quality3d`, 9 stations, 6
cells across the span).

| Variant | Inner face, max | Wall face, max | Growth | Skewness | Scaled Jacobian, min | Cells |
|---|---|---|---|---|---|---|
| **As built** | 31.0° | 31.3° | 2.75 | 0.22 | 0.83 | 2,112 |
| Sides with even cells | 24.6° | 26.1° | 3.69 | 0.22 | 0.85 | 2,112 |
| As built, lines from the ring graded too | 31.9° | 32.3° | 2.44 | 0.23 | 0.80 | 2,112 |
| As built, ring as thin as its thinnest station | 31.5° | 31.8° | 5.15 | 0.22 | 0.82 | 2,472 |
| As built, ring no thicker than the nose is long | 36.8° | 67.9° | 23.8 | 0.69 | 0.74 | 3,480 |
| The same, lines from the ring graded | 39.1° | 67.9° | 2.35 | 1.02 | 0.74 | 3,480 |

The other rows were measured before the near points of the hub's and the
shroud's sections were merged, which moved the as-built row by 1° and
0.03 (from 31.9°, 32.3° and 0.80); the comparison stands.

The hub's section is sharp: in the plane it is an ellipse ten times as
long as it is thick, so the turn of 45° comes 0.007 behind its leading
edge. Even cells along the sides then jump by 3.7 where they meet the
nose; the two-sided law keeps that below 3. A ring thinner than the
nose looked like the cure for the wedge-shaped nose block, but its cells
are then much thinner than they are high across the span, and as the
ring thickens from hub to shroud the centroid of a cell's volume moves
off its wall (68° at wall faces). Grading the lines from the ring outwards
lowers the growth a little more (2.44) and was left out to keep the rules
few; every rule kept is caught by a test when taken out (the even sides,
the merged section points, near ones too, the 45° corners within
rounding).

Limits: the cut faces are planes through the axis; the vane runs from hub
to shroud with one section at every station; one block layer across the
span; no wall layers yet.

### Step 1c, part 8: the proposal reads the passage

The second half of plan step 1: `kofl mesh --mesher block --plan` blocks
the test passage of part 6 whole, from the bare surface and the patch map
an engineer makes for it (part 6, steps 1 and 2: the second cut face
picked by its plane, the two paired by their turn). Module
`mesh_engine::block_propose::passage`.

**Method.** The route is tried before the region route on a part with an
inlet, an outlet and a pair of cut faces:

1. *The turn.* A periodic pair of the map whose motion is a turn gives the
   axis and the pitch. Both sides carry the turn, one the inverse of the
   other; the side whose angle is positive is the first cut face, at the
   angle 0, so the pitch runs through the passage.
2. *Hub and shroud.* The edges of the first cut face that it shares with
   walls make two chains from the inlet to the outlet, each started at its
   end on an inlet facet: the meridional curves (position along the axis,
   radius). A cut face that meets anything but walls, the inlet and the
   outlet, walls that branch along it, or more or fewer than two chains is
   no passage, with the reason.
3. *The vane.* The walls are split into pieces at their sharp edges (30°,
   as the wall surface of the grid splits them); every piece that touches
   neither cut face is the vane. On the test part the hub, the shroud and
   the vane meet at right angles, and the vane's nose and tail split it
   further (its facets turn 66° at the nose), which changes nothing: all
   its pieces are clear of the cut faces. A part without such a wall is no
   blade passage and keeps the region route without a note.
4. *Stack.* `passage::stack` of part 7 with the proposal's cells around
   and growth.
5. *Onto the wall.* The stations of hub and shroud are surfaces of
   revolution through the meridians, between the facets' corners; the
   vane's sections lie on its flat facets. The grid reads the wall as its
   facets each curved by its normals, and `block.check` wants every block
   vertex of a wall face on it within 1e-4 of the surface's diagonal.
   Every such vertex is moved to its closest point there.
6. *Patches.* The wall, inlet and outlet faces of the stack take the
   nearest patch of the map with their role; the two cut faces take the
   pair's patches, with partner and motion (topology version 1.1). The
   gate measures the trial grid as for every region; a stack that does not
   pass it, or a part that is no passage the stack reads, falls back to
   the region route with the reason in the report (`blade_passage`).

**Check.** The test passage through `--plan` (test
`a_vaned_wheel_passage_is_blocked_whole_as_a_stack_from_hub_to_shroud`):
the passage read with the turn of 45° about z and its 960 vane facets, one
region `blade_passage`, route `stack_blocks`, layout `ring_h`, 16 blocks,
gate good, the cut faces `ymin` and `cut_45` still the pair (since part 9
the test starts from the pair the patch proposal makes, `periodic_1` and
`periodic_2`).

| | Trial grid (gate) | Written mesh, FoehnCraft's reader |
|---|---|---|
| Cells | 2,464 hexahedra | 2,464 |
| Non-orthogonality, max | 22.8° | 22.8° |
| Skewness, max | 0.16 | 0.16 |
| Scaled Jacobian, min | 0.68 | 0.68 (KoflCraft's report) |
| Growth / volume ratio, max | 2.77 | 4.71 |
| Periodic pair | matched | 203 faces each, node gap 0 |

`--plan` takes 1.5 s, `--confirm` 2 s. The volume of the grid is within
0.03 % of the surface's.

Two faults were found on the way and fixed before the numbers above:

- The vane of the fixture is faceted coarsely at its nose (48 points even
  in the ellipse's parameter). At the hub, read 1e-6 inside the vane, the
  level crosses two edges from each vertex 1e-7 apart, and the nose
  corner fell on the point next to the leading edge: a hub face with two
  corners on one point (scaled Jacobian blind to it, aspect ratio 1.5e6
  in the grid's report). Points of a section closer than 1/1000 of its
  mean spacing are now one (in part 7's algorithm, with its own test).
- Left on the stations, a ring corner at the hub lay 4.5e-4 off the wall
  as the grid reads it (the facets are chords, 5.4e-4 deep between their
  corners), over the check's 4.4e-4: step 5.

Rules taken out to see a test fail: the move onto the wall and the split
at sharp edges are caught. Holding the vertices of the cut lines in their
planes while they move, and naming the chain nearer the axis the hub,
changed nothing (the stack reads hub and shroud alike) and were removed.
The first side by the positive angle is kept untested: the test's map
lists that side first, and the other side's negative angle would be
refused by the stack.

Limits: a vane that runs into the hub or the shroud without a sharp edge
(a fillet) is not told from them; one vane; the cut faces planes through
the axis; `patch.propose` did not pair cut faces that do not meet, so
the engineer picked the second by its plane (part 9 does it).

### Step 1c, part 9: the patch proposal pairs the passage, and FoehnCraft solves it

Plan step 2 (maintainer's card of 2026-12-18: one command and FoehnCraft):
from the bare surface of the test passage to the passage and the whole
wheel, with no hand step on the cut faces, and the same flow in FoehnCraft
on both. Module `mesh_engine::proposals`, step 4 of its method.

**Method.** The sector test of the patch proposal (BC-03) asked of two
plane faces, among other signs, that they meet: the faces of a sector
through its axis share an edge there. The cut faces of a passage do not
(the hub lies between them), and two such faces are the two ends of a bent
duct as much as two cut faces: same plane faces at 360°/n, the part behind
both, the same walls ending on both. What a passage has and a bend has not
is a wall inside, the vane, that touches neither face and joins two of the
walls that end on both (hub and shroud). So faces that do not meet now pass
when such a wall is there: the regions clear of both faces and of those
walls are taken together where they meet (the vane is split at its nose
and tail by the feature angle), and one group of them has to touch at
least two of the walls that end on both. The two faces are proposed as
`periodic_1` and `periodic_2` and paired by `set_periodic` (the turn about
the line their planes meet in, part 2 of step 1c), because a passage with
a vane repeats round the wheel and is no mirror image of itself;
`proposal.sector.paired` says so and the note in `next` says how to undo
it. Faces that meet keep the symmetry planes they had.

**Benchmark.** Three rules for faces that do not meet, on twelve parts:
the test passage, the sectors that meet (bowl, quarter round), two ring
sectors without a vane (square and round section, 45°), the square bend of
the proposal tests, three pipes (bent, hook, tee), the elbow, the cooling
jacket and the unit box. The general symmetry search (Mitra, Guibas and
Pauly 2006) is left out for the reason in the module (the cut faces are
faces of the part, so the candidates are few and exact).

| Rule for faces that do not meet | Passage | Sectors that meet | Square ring sector | Round ring sector | Square bend | Other 7 |
|---|---|---|---|---|---|---|
| Never a sector (before) | not found | found | none | none | none | none |
| Always, when the other signs hold | pair | found | **pair** (wrong) | none | **pair** (wrong) | none |
| When a vane joins two walls between them (kept) | pair | found | none | none | none | none |

The round ring sector is taken by none of the three: another of the signs
fails for it (not looked into further). Without a vane a ring is still not told from a bend, as
before; the engineer names its faces (meshing guide). The proposal runs in
0.01 s on the passage.

**Check.** From the bare STL of the passage (test
`the_cut_faces_of_a_vaned_wheel_passage_are_proposed_as_a_periodic_pair`):
`zmin`, `zmax` without a role, `periodic_1` and `periodic_2` the pair (45°
about z through the origin), `walls`; only the inlet and the outlet are
left for the engineer. The block test of part 8 starts from that map, and
the whole-part test of part 4 now also writes the wheel of eight from the
proposed passage (cells eight times, no face turned inside out, closed).
Through the command line, in the cloud:

```sh
kofl call patch.propose --input p.json          # surface vaned.stl
kofl call patch.set_role --input r1.json        # zmin inlet
kofl call patch.set_role --input r2.json        # zmax outlet
kofl mesh part.stl plan --mesher block --plan
kofl mesh plan/blocks.json sector --confirm
kofl mesh plan/blocks.json wheel --confirm --settings full.json   # output.full_part
kofl call bc.skeleton --input sk.json
```

The passage: 2,464 cells, the pair of 203 faces; the wheel: 19,712 cells,
eight copies, volume eight times the passage's to 1e-14. The skeleton
writes the pair's keys (`rotation_origin`, `rotation_axis`,
`rotation_angle` on `periodic_1`).

**FoehnCraft.** FoehnCraft main 0a17078 (with the turned pairs of its PR
425), steady laminar, density 1, viscosity 0.01, an inflow that turns
about the axis, velocity (−0.4 y, 0.4 x, 1) at `zmin` (the vane meets it
at 22° to 39° from hub to shroud), pressure 0 at `zmax`, the Reynolds
number 120 on the chord. The same case on the passage with its pair and on
the wheel without one:

| | Passage, pair | Wheel of 8 | Passage, cut faces as symmetry planes |
|---|---|---|---|
| Iterations to 1e-8 | 80 | 84 | 87 |
| Mean pressure at the inlet | 1.241111 | 1.241111 | 1.308985 (+5.5 %) |
| Axial force on the walls, per passage | 1.205746 | 1.205746 | 1.233666 |
| Mass flow across the pair | 0.945 | (inner faces) | 0 |
| Velocity, largest difference to the wheel, every copy turned | 5.1e-8 | | 1.36 (60 % of the largest speed) |
| Pressure, largest difference to the wheel | 2.1e-8 | | 1.39 |

The passage and the wheel give the same flow to the solver's tolerance;
the symmetry planes of the old proposal stop the turning flow at the cut faces.
On the passage with its pair FoehnCraft warns (BAL003) that its schemes
add energy, 2.3 % of the largest term of the kinetic energy balance, on
this coarse grid; the wheel and the passage with symmetry planes pass that
check.

Rules taken out to see a test fail: the vane asked for (the square bend
gets a pair), the pairing and the names are caught. Giving the cut faces
of a passage no role before pairing changed nothing (`set_periodic` sets
it) and was removed. Asking the vane to touch two walls rather than one is
kept untested: no part has a fin on one wall only between such faces, and
a fin on the floor of a bend is no passage.

Limits: a bent duct whose turning vane joins its floor and ceiling between
ends at a whole fraction of a turn would be read as a passage (the note
says so); an open wheel whose vanes stop short of the shroud (a tip gap)
is not; one vane; the flow check runs by hand (FoehnCraft is not in the
fast CI).

### Step 1c, part 10: a cambered, staggered vane

Plan step 3 (maintainer's card of 2026-12-19: curved, staggered vane): a
made-up axial wheel passage whose vane is cambered and staggered, blocked
by `--plan` with gate good, and the same flow check on the passage and the
wheel of eight. Modules `mesh_algorithms::block::passage` (the layout) and
`mesh_algorithms::block::variational` (the two cut faces moved as one).

**Test part.** `ducts::cambered_vaned_sector`: the passage of part 6 (hub
radius 1, shroud 2, z from −2 to 2, 45°) round the ellipse of its vane
(chord 1.2 along z, half thickness 0.06 rad) bent along a camber line in
angle and height, the same at every radius. The line's slope falls evenly
from the leading edge to zero at the trailing edge: at radius 1.5 the vane
meets the axis at 40° at its nose and runs along it at its tail (camber
40°, stagger 23°), at the hub 29°, at the shroud 48°, so that an inflow
that turns about the axis like a solid body meets it head on at every
radius (a guide vane behind a rotor). Its section has 96 points (below
why); 6,000 facets. Made here; no outside source.

**What stopped it.** The layout of part 7 on this vane at 48 points round
the section: the corners of the nose were found by turning 45° from the
wall's normal at the one point taken as the leading edge. On a staggered
section, faceted, that normal leans to one side of the nose, so one nose
block of the ring came out eleven times as long as the other (growth
10.95, scaled Jacobian −0.10 in the plane). With that fixed the passage
still failed the gate in the engine (scaled Jacobian 0.116, a face at
81°), in the H blocks beside the second cut face: the variational
smoother slid each cut face in its own plane, the second side apart from
the first, and the closing step of part 2 then set the second side back
onto the image of the first, which bent the cells beside it.

**Method.** Three changes, the first two in the plane of a station, the
third in the smoother.

1. *The nose's direction.* The wall's mean normal over twice the ring's
   thickness either side of the leading edge: square to the chord between
   the two ends of that stretch of the section. It is the normal at the
   one point where the nose is round and even, and steadier where it is
   faceted. The ring leaves the leading edge along it, and the two corners
   beside it are where the wall has turned 45° from it. The tail's the
   same.
2. *Bent lines from the ring.* The lines from the ring to the inlet, the
   outlet and the cut lines leave the ring as they would round a vane in
   line with the passage turned with its nose (or tail): along the nose's
   direction from the leading edge and its two corners, square to it from
   the corners to the cut lines. They bend, as cubic curves with handles
   a third of their chord, to run along the passage into the inlet and
   across it into the cut lines. A line whose two ends' directions both
   lie along its chord stays straight, so a vane in line with the passage
   keeps its layout. The three lines to the inlet end at the leading
   edge's angle, the outer two as far from the middle one as their corners
   lie across the nose's direction (and at the outlet the same).
3. *The cut faces move as one.* The variational smoother is given the node
   pairs of each periodic pair (the second side's node at the image of the
   first side's). The twin shares its lead's free coordinates, its
   directions those of the lead carried by the motion's linear part (a
   shift leaves them, a turn turns them), so each move is weighed with the
   cells on both sides and the sides stay copies of one another. A pair
   whose nodes have different freedoms (a node on a wall line on one side,
   free on the other) or a node already tied is left to move apart and
   counted; the closing step of part 2 stays, and now takes up only what
   the TFI left apart (faceted cut faces) and the moves of the other
   smoothers. The smoother's report says how many node pairs moved as one
   and how many were left apart.

**Benchmark.** On the test part, the plane of a station by the TFI (no
smoother) or the whole `--plan` in the engine, scaled Jacobian (SJ) the
smallest of the grid; 48 points round the section where not said.

| What was compared | Variants | Result |
|---|---|---|
| Nose corners | from the normal at the leading edge point / from the nose's direction (kept) | one nose block 11 times the other, SJ −0.10 / SJ 0.49 (TFI) |
| Which normals are means | every ring line along a mean normal (two reaches) / only at the nose and the tail (kept) | camber 0: 0.60, 0.59 / 0.77; camber 40°: 0.23, 0.27 / 0.40 (TFI) |
| Inlet ends | moved with the nose by half, a quarter of the room / at the leading edge's angle (kept) | SJ 0.421, 0.423 / 0.420; growth across the pair at the inlet 8.35, 6.96 / 5.77 (engine) |
| Bend bound | dip at most half the room / handles at most 3 ring thicknesses / none (kept) | camber 40°: 0.420, 0.398 (flagged) / 0.420; 50°: 0.34 flagged both / not blocked; 60°: smoother past 300 s, gate failed / layout refused (engine) |
| Points round the section | 48 / 64 / 96 (kept) / 128 | 0.40 / 0.50 / 0.57 / 0.50 (TFI); engine 0.42 at 48, 0.62 at 96 |
| Cut faces in the smoother | each in its plane, closed after / moved as one (kept) | SJ 0.116, 81° / 0.42 at 48 points, 0.62 at 96 (engine) |

The bend bounds hold a line off the cut face where the nose comes near it:
they lift camber 50° from not blocked to flagged, but not to good, and
cost a rule each; left out. The inlet ends moved with the nose spread the
inlet's three lines more evenly but leave the gap to one cut line thin at
the inlet, its cells much smaller than those across the pair (growth);
left out. At 48 points the leading edge falls on a different facet point
from one station to the next (at the shroud the point 7.5° round the
ellipse), so the nose block twists along the span; at 96 points it moves
less. At 128 points the smallest SJ drops again (not looked into
further).

The cut faces moved as one also help the straight vane of part 8: from
22.8° and SJ 0.68 to 16.3° and SJ 0.761, the same 2,464 cells.

**Camber sweep** (the test part with its camber changed, 96 points, the
whole `--plan` from the bare STL):

| Camber at radius 1.5 | 0° | 20° | 30° | 40° | 50° | 60° |
|---|---|---|---|---|---|---|
| Verdict | good | good | good | good | good (by its measure) | not blocked |
| Scaled Jacobian, smallest | 0.830 | 0.751 | 0.662 | 0.622 | 0.427 | |
| Worst face angle (all at the wall but at 0° and 50°) | 14.3° | 34.5° | 44.9° | 45.1° | 44.7° | |
| Growth | 2.77 | 4.13 | 4.38 | 5.45 | 20.8 | |
| Skewness | 0.15 | 0.17 | 0.24 | 0.39 | 2.23 | |
| Cells | 2,112 | 2,364 | 2,544 | 2,724 | 2,495 | |
| `--plan`, seconds | 1.9 | 1.3 | 1.4 | 8.1 | 125 | 10 |

At 50° the gate, which judges by the scaled Jacobian and folds alone,
says good, but the cells grow by 21 from one to the next and the
skewness is 2.2: the passage is blocked, but poorly (where, not looked
into). At 60° the layout's lower block to the inlet turns the wrong way
round at the hub, the stack is refused and the passage falls back to the
regions, none blocked. At 48 points round the section the same sweep gave
0.761, 0.688, 0.643, 0.420, not blocked (folds) and refused.

**Check.** The test part at camber 40° from the bare STL, as in part 9
(`patch.propose` pairs the cut faces, the inlet and the outlet named):
16 blocks, 2,724 cells, gate good, SJ 0.62, the worst face at 45.1° (a
face on the wall), growth 5.45 (across the pair at the inlet, where the
gap to one cut line is thin), skewness 0.39; the smoother ran 906
iterations and moved 213 of the pair's 217 node pairs as one (the other
4 held), none left apart; closing then moved the second side by at most
4.6e-15. `--confirm` writes the passage
(2,724 cells, the pair's faces matched, area difference 1.8e-14) and the
wheel of eight (21,792 cells). Tests:
`the_two_sides_of_a_pair_move_as_one` (a shift) and
`a_twin_moves_as_its_lead_turned` (a quarter turn) for the smoother,
`a_cambered_staggered_vane_is_stacked_as_one_in_line_turned_with_its_nose`
for the layout,
`a_passage_with_a_cambered_staggered_vane_is_blocked_whole_its_cut_faces_moved_as_one`
from the bare STL.

**FoehnCraft.** As in part 9 (main 0a17078, steady laminar, density 1,
viscosity 0.01, pressure 0 at the outlet), the inflow (−0.5594 y,
0.5594 x, 1) at the inlet, which meets the vane head on at every radius:

| | Passage, pair | Wheel of 8 |
|---|---|---|
| Iterations to 1e-8 | 123 | 122 |
| Mean pressure at the inlet | 1.286811 | 1.286811 |
| Axial force on the walls, per passage | 1.302698 | 1.302698 |
| Velocity, largest difference to the wheel, every copy turned | 1.1e-7 (6e-8 of the largest speed, 1.84) | |
| Pressure, largest difference to the wheel | 2.5e-8 | |

The vane takes the flow's mean angle from 39° ahead of it to 17.5° behind
it (the tail runs along the axis; the flow leaves it at an angle on this
coarse grid at this low Reynolds number). On the passage FoehnCraft warns
(BAL003) that its schemes add energy, 6 % of the largest term of the
kinetic energy balance; the wheel passes that check.

Rules taken out to see a test fail: the nose's direction (corners from
the leading edge point, the direction from one point), the bent lines,
the inlet ends at the corners' angle, the twins (not tied, their
directions not turned, the twin not following its lead when the
smoother's frames are renewed, a pair with a held node left untied): all
caught, the twin following its lead by the end-to-end test only.

Limits: a vane staggered so far that its nose comes near a cut line
(camber 50° and more on the test part) leaves the lines to the inlet too
little room to bend in; one vane; the cut faces are planes; the flow
check runs by hand.

### Step 1c, part 11: a radial wheel passage with a curved hub and shroud

Maintainer's card of 2026-12-24 (radial wheel passage, curved hub): a
made-up passage of a radial wheel, its hub and shroud curved from along
the axis to outward and its outlet on the rim, blocked whole by `--plan`
with gate good, and the same flow check on the passage and the wheel of
eight. The first of the steps toward the passage of a real impeller.
Modules `mesh_engine::proposals` (the rim), `mesh_algorithms::block::passage`
(the stack) and `mesh_engine::block_propose::passage` (the walls).

**Test part.** `ducts::radial_vaned_sector`: a 45° sector about z. The
hub's meridian starts at radius 1, runs 1 along the axis, turns outward
through a quarter circle of radius 2 and runs 1.5 outward to radius 4.5;
the shroud's starts at radius 2, runs 1 along the axis, turns through a
quarter circle of radius 1.5 and runs 1 outward to the same radius. The
inlet is the ring at z = 0, the outlet the rim at radius 4.5 between
z = 2.5 and z = 3, a piece of a cylinder. The two cut faces are the planes
at 0° and 45°. The vane stands on the plane at 22.5° from 0.28 to 0.82 of
the way along the meridians, straight from hub to shroud, its section an
ellipse 0.16 thick with 96 points. The surfaces between hub and shroud are
ruled; 10,428 facets, closed. Made here; no outside source. It joins the
[test kit](../docs/rough-blocking-test.md) as its sixth part.

**What stopped it.** Three things in a row, and a fourth that made the
grid poor.

1. `patch.propose` paired the cut faces and offered the inlet, but left
   the rim among the walls: it is no plane and no side of the bounding
   box. No outlet could be named, and the passage has no stack without
   one.
2. With the rim named by hand the stack was refused: "the vane's section
   at span share 0.000 is no closed loop". The stack measures the span
   share between the hub's and the shroud's meridian, which it holds as
   lines through the surface's points. In a bend a facet of the hub lies
   off that line by its chord error (up to a thousandth of the span on the
   test part), so the vane's foot there reads as span share 0.001 and the
   level 0 passes under it. On the straight hub of an axial wheel the foot
   reads 0 to rounding.
3. With that fixed `block.check` refused the topology: a block at the
   vane's nose was "not a right-handed hexahedron" at a corner on the
   shroud. The proposal moves every block vertex that lies on a wall onto
   the wall's smooth surface (part 8), by 4e-4 here. The points of the
   span edges and of the ring's lines between those vertices stayed where
   the stack put them. An edge at the nose is 6e-3 long, so its first
   point 4e-4 off turns the edge's direction at its end far enough to
   turn the corner inside out.
4. With that fixed the passage was blocked (scaled Jacobian 0.55), but
   the span edges at the nose and the tail of the vane ran in a zigzag.
   The ring's corners were put where the wall has turned 45° from the
   nose's direction, and the ring left the corner along the wall's normal
   at the section's point picked there. On a thin section (here about
   1 in 17) the wall turns through 45° between two of its points at the
   nose, so the picked point's normal stood well past the 45°, and by a
   different angle from one station to the next (73° on the thin ellipse
   of the unit test).

**Method.** One rule each.

1. *The rim is an opening.* Of the faces that run from one cut face to
   the other (the rim of part 9), a face that no inside region touches is
   one the vane does not stand on: the fluid passes through it. Such a
   face that would be a wall is proposed as an opening (`opening_1`),
   whatever its shape; the inlet, a plane on the bounding box, is offered
   as before. Hub and shroud are touched by the vane and stay walls.
2. *Sections just inside the vane's rims.* The vane is open where it
   stands on the hub and on the shroud. The span shares of its two rims'
   points give where it ends: the sections at the hub and at the shroud
   are read just inside the highest point of the lower rim and the lowest
   of the upper. A rim more than 2 % of the span off 0 or 1, or a vane
   that is closed at an end, is refused with the shares it ends at.
3. *The edges' points go with the vertices.* The points of every curved
   edge of the hub's, the shroud's and the vane's block faces are moved
   onto the wall's smooth surface as the vertices are.
4. *Corners at 45°, exactly.* The corner beside the nose is the section's
   point whose normal is nearest to 45° from the nose's direction, and the
   ring leaves it at 45° from that direction, not along the point's own
   normal. The tail's the same.

**Benchmark** of the corner rule, the whole `--plan` from the bare STL on
the three wheel passages of the test kit, smallest scaled Jacobian (SJ)
and largest face angle:

| Corner point, ring's direction there | Straight vane (part 8) | Cambered 40° (part 10) | Radial (this part) |
|---|---|---|---|
| first point turned 45° or more, the point's normal (before) | 0.770, 16.3° | 0.622, 45.3° | 0.552, 20.8° |
| first point turned 45° or more, 45° exactly | 0.751, 19.0° | 0.639, 45.2° | 0.615, 20.3° |
| point nearest to 45°, 45° exactly (kept) | 0.829, 14.6° | 0.638, 43.3° | 0.622, 20.3° |

The exact direction alone helps the two thin or bent sections and costs
the straight vane a little: its first point past 45° is past it by up to
a facet's turn, and the ring then leaves it askew. The nearest point
halves that offset. Growth and skewness move little (straight 2.76 to
2.78 and 0.15 both; cambered 5.45 to 5.50 and 0.39 to 0.36; radial 4.02
to 4.83 and 0.15 to 0.14). The straight vane's trial grid has one cell
fewer along the span (2,112 cells, were 2,464).

**Check.** The test part from the bare STL: `patch.propose` pairs the cut
faces and offers `zmin` and `opening_1`; with the two named, `--plan`
blocks the passage whole in 2.3 s: 16 blocks, 768 cells (34 round the
vane, 1 across the ring, 3 from hub to shroud), gate good, SJ 0.62, the
worst face at 20.3°, growth 4.83, skewness 0.14, no folded corner; the
grid's volume is 0.13 % below the surface's. `--confirm` writes the
passage (768 cells, the pair's faces matched) and the wheel of eight
(6,144 cells). With `--level fine`: 5,496 cells, 6 from hub to shroud, 2
across the ring, gate good, SJ 0.50, 29.3°, in 5.4 s. Tests:
`the_rim_of_a_radial_wheel_passage_is_proposed_as_an_opening`,
`a_vane_on_a_curved_faceted_hub_is_stacked_from_its_rims`,
`the_ring_corners_of_a_thin_section_stand_45_degrees_from_its_nose` and,
from the bare STL,
`a_radial_wheel_passage_with_a_curved_hub_and_shroud_is_blocked_whole`.
The test kit runs the part as its sixth (34 steps).

**FoehnCraft** (main 92f49f0, v2.2.0). It reads the passage (768 cells, no
negative volume, no inverted face, largest face angle 20.29°, skewness
0.144, the pair's two areas equal to 1e-15) and the wheel (6,144 cells,
its volume eight times the passage's). Steady laminar flow, density 1,
viscosity 0.01, speed 1 into the inlet along the axis, pressure 0 at the
rim:

| | Passage, pair | Wheel of 8 |
|---|---|---|
| Iterations to convergence | 57 | 57 |
| Mean pressure at the inlet | 1.1667766 | 1.1667766 |
| Axial force on the walls, per passage | 2.5844963 | 2.5844963 |
| Velocity, largest difference to the wheel, every copy turned | 1.3e-8 (9e-9 of the largest speed, 1.47) | |
| Pressure, largest difference to the wheel | 4.0e-9 | |

On the passage FoehnCraft warns (BAL003) that its schemes add energy,
2.5 % of the largest term of the kinetic energy balance, on this coarse
grid; the wheel passes that check.

Rules taken out to see a test fail: the rim left a wall, the sections
read just inside the vane's lowest and highest point, the edges' points
left where the stack put them, the ring's corners along the picked
point's normal: each caught by its test.

Limits: the cut faces are planes through the axis, so a wheel whose vanes
are swept back, with a passage cut along curved faces between them, is
not read (most radial impellers; part 12 reads it); one vane per passage;
the cell size comes from the vane's perimeter, so a short vane in a wide
passage gets few cells from hub to shroud at the default level; the flow
check runs by hand.

### Step 1c, part 12: a swept-back vane between curved cut faces

Maintainer's card of 2026-12-24 (swept-back vane, curved cut faces): a
made-up radial passage with a swept-back vane, cut along curved faces
that follow the vane, blocked whole and added to the test kit. The second
of the steps toward the passage of a real impeller. Modules
`mesh_engine::proposals` (the pair), `mesh_algorithms::block::passage`
(the stack) and `mesh_engine::block_propose::passage` (the cut face).

**Test part.** `ducts::swept_vaned_sector(45.0)`: the passage of part 11
with every point turned about the axis by tan 45° · ln(r(u) / r(0)), where
r(u) is the radius of the meridian half way between hub and shroud at the
point's share u of the way along the passage (1.5 at the inlet, 4.5 at
the rim). Where the passage runs outward the vane is a logarithmic spiral
of 45° on that middle surface: swept back by 45° from the radius. From
nose to tail it wraps 48° about the axis, more than the pitch of 45°, so
no plane through the axis passes between two vanes: the passage is cut
along the same sweep of the planes at 0° and 45°, two curved faces that
follow the vane. The rim is turned 63° from the inlet. 10,428 facets,
closed. Made here; no outside source. `swept_vaned_sector(0.0)` is the
part of part 11. It joins the [test kit](../docs/rough-blocking-test.md)
as its seventh part.

**What stopped it.** Five things in a row.

1. `patch.propose` found no passage: it pairs planes. Both cut faces went
   into `walls`, and only the inlet was offered.
2. The stack lays every station out between the lines θ = 0 and θ = pitch
   of its (m′, θ) plane. The swept vane crosses them.
3. With the cut lines read from the cut face (method 2) the stack was
   refused: "the ring round the vane's section folds where its wall is
   concave". A station's section is the level line of the span share on
   the vane's facets. Beside a row of the vane's points the level crosses
   two edges from each point, so the section has pairs of points a
   hundredth of a spacing apart. The ring was set off along a normal read
   at each point from its two neighbours, which for the two points of a
   pair is one whole spacing ahead for one and behind for the other: on a
   bent wall the two normals differ and the ring's outer side between
   them runs backward. A straight vane does not show it.
4. With that fixed the passage was blocked once and not the next time: a
   change of 5e-5 in the layout moved the run from 2 s to 2 min and the
   result from good to a scaled Jacobian of 5e-5; the unswept part of
   part 11 did the same. The first grid, before the smoother, had a
   folded cell at the vane's nose half way up the span, by a hair or not.
   The ring's corner beside the nose was the section's point nearest to
   where the wall has turned 45° (part 11). With points in pairs or not
   from station to station, that point lay 0.005 from the nose at the
   hub and 0.0026 at the shroud, anywhere between along the span: the
   two span edges at the nose crossed. A folded first grid sends the
   smoother through its untangling steps (20,000 of them).
5. At a sweep of 50° and more `block.check` refused a ring block as "not
   a right-handed hexahedron". The stack wound each block by the turn of
   its four corners against the span. The ring's block along the vane's
   side is thin and bent round the axis with the vane (55° at a sweep of
   50°): its four corners turn the other way than its sides do.

**Method.**

1. *A pair of curved cut faces.* Where no pair of planes is found: two
   faces that are no planes and no openings, on which the same other
   faces end, which do not meet and have a vane between them (part 9),
   are a pair if one is the other turned about an axis by a whole
   fraction of a turn. The axis is first the one the faces that end on
   both turn about (hub, shroud, rim: the line fit of part 8 of step 1b,
   Pottmann and Randrup 1998). The angle between the two centroids about
   it gives n, the nearest whole number of passages in a turn (three at
   least), and each face must look away from the other round the axis.
   That axis is off by the facets' chord errors (5e-4 on the test part),
   too far to close a grid's two cut faces onto each other, so the turn
   is then fitted to the faces themselves: the first face's points,
   turned, are moved onto the second by least squares of their distances
   along the second's facet normals (the point-to-plane measure of Chen
   and Medioni 1992, linear in a small turn and shift), in at most eight
   rounds; the axis is the fixed line of the fitted motion, the angle
   stays 360° / n. The pair is taken if every sampled point of the first,
   turned, lies within 0.5 % of the face's diagonal of the second, and
   the second turned back of the first, and if it is the only such pair.
   The map gets the pair with its turn written out (planes give theirs).
2. *Cut lines read per station.* The first cut line of a station is the
   level line of the station's span share on the first cut face's
   facets, as the vane's section is read: θ as a function of m′, held at
   its ends' angle beyond them. The second is the first plus the pitch.
   The layout of parts 7 and 10 stays in the true (m′, θ) plane, where
   angles are true, so the ring round the vane is as before. The corners
   at the inlet and the outlet, the feet of the four lines to the cut
   lines and the edges between them lie on the two curves; the feet of a
   pair are at the same m′, so the two sides still match when turned. The
   three lines to the inlet (outlet) end as far from the first cut line
   as the nose (tail) lies from it. The ring's room is the least distance
   to a cut line, which is less than the gap round the axis where the
   lines run askew. The lines into the cut lines arrive round the axis as
   before, so the cells there lean by the sweep: a layout with those
   lines square to the cut lines needs feet at different m′ on the two
   sides and more blocks, and is left for a later step.
3. *One normal for points close together.* The wall's normal at a point
   of the section is square to the circle through the point and its two
   neighbours (the wall's direction at the point however unevenly the
   three lie). Points closer together than a fifth of the longer piece
   beside them count as one point at their middle.
4. *Corners between points.* The corner beside the nose lies on the
   section's polyline where the wall's turn from the nose's direction
   reaches 45°, by the turn at the two points either side; it becomes a
   point of the section. Between the nose and its corners the ring's
   normals fan evenly from the nose's direction to 45°; along the two
   sides they turn with the corners at their ends, by as much of each
   corner's turn as a point lies near it.
5. *Blocks wound together.* In its station's plane every block turns one
   way round its sides and the ring's blocks the other (the layout checks
   that along the curved sides). Whether the span runs with or against
   that is one answer for the passage, taken from all the blocks.

**Benchmark.** The three rules for the section, `--plan` from the bare
STL, smoother steps, run time and smallest scaled Jacobian (SJ):

| Section's points and corners | Unswept (part 11) | Swept 45° |
|---|---|---|
| crossings beside one vertex merged, corner at the nearest point (dropped) | 15,427 steps, 120 s, SJ 0.62 | 685 steps, 2.9 s, SJ 0.43 |
| close points one normal, corner at the nearest point (dropped) | 14,256 steps, 134 s, SJ 0.62 | 20,000 steps, 95 s, SJ 5e-5 |
| close points one normal, corner between points (kept) | 494 steps, 1.9 s, SJ 0.67 | 689 steps, 2.4 s, SJ 0.43 |

With the corner at the nearest point the swept part's first grid had its
smallest corner determinants, -0.001 and 0.01, at the vane's nose half
way up the span; with the corner between points the smallest is 0.59
(unswept) and 0.13 (swept, beside the first cut face near the tail). The
earlier wheel passages with the kept rules, before and after: straight
vane SJ 0.83, 14.6° and 0.81, 15.2°; cambered 40° SJ 0.64, 43.3° and
0.66, 32.8° (skewness 0.36 to 0.20); radial SJ 0.62, 20.3° and 0.67,
21.1°. Cells unchanged.

The sweep, all from the bare STL at the default level:

| Sweep | Gate | SJ | Worst face | Growth | Skewness | Cells | Smoother steps | Time |
|---|---|---|---|---|---|---|---|---|
| 0° | good | 0.67 | 21.1° | 4.86 | 0.15 | 768 | 494 | 2 s |
| 15° | good | 0.63 | 30.0° | 4.89 | 0.16 | 840 | 735 | 3 s |
| 30° | good | 0.56 | 40.3° | 4.86 | 0.18 | 702 | 1,400 | 5 s |
| 40° | good | 0.48 | 49.1° | 4.91 | 0.20 | 732 | 1,600 | 6 s |
| 45° (test part) | good | 0.43 | 53.7° | 4.42 | 0.22 | 488 | 689 | 2 s |
| 50° | good | 0.42 | 56.9° | 5.81 | 0.26 | 376 | 4,966 | 64 s |
| 55° | flagged | 0.35 | 62.7° | 6.15 | 0.28 | 392 | 5,504 | 86 s |
| 60° | no pair | | | | | | | |

The cells lean about as the sweep, as expected of lines that meet the
cut faces round the axis. At 60° a cut face meets the rim at 30°, the
feature angle that splits the surface into faces, so the two are one
face and no pair is found.

**Check.** The test part from the bare STL: `patch.propose` (0.1 s)
proposes `periodic_1` and `periodic_2` as a pair turned by 45° about the
z axis (the axis found to 1e-15, the turned copy 2e-15 off) and offers
`zmin` and `opening_1`. With the two named, `--plan` blocks the passage
whole in 2.4 s: 16 blocks, 488 cells (38 round the vane, 1 across the
ring, 2 from hub to shroud), gate good, SJ 0.43, the worst face at 53.7°,
growth 4.42, skewness 0.22, no folded corner; the grid's volume is 0.28 %
below the surface's. `--confirm` writes the passage: the pair's 48 faces
match node for node (gap 0, areas equal to 3e-14), 71 node pairs moved as
one by the smoother; and the wheel of eight (3,904 cells). Tests:
`the_curved_cut_faces_of_a_swept_vane_passage_are_proposed_as_a_periodic_pair`,
`a_swept_vane_between_curved_cut_faces_is_stacked_along_them`,
`a_swept_passage_is_stacked_alike_wherever_it_lies_round_the_axis`,
`the_ring_keeps_to_the_room_square_to_a_cut_line_that_runs_askew`,
`a_ring_corner_lies_between_two_points_where_the_wall_has_turned_45_degrees`,
`points_close_together_on_a_bent_wall_do_not_fold_the_ring` and, from the
bare STL,
`a_passage_with_a_swept_back_vane_is_blocked_whole_between_its_curved_cut_faces`
and
`the_blocks_of_a_passage_swept_back_by_50_degrees_are_right_handed`.
The test kit runs the part as its seventh (40 steps).

**Literature.** Y. Chen and G. Medioni, *Object modelling by registration
of multiple range images*, Image and Vision Computing 10 (1992): the
distance of a point to the tangent plane of the other surface as the
measure to minimise. Pottmann and Randrup (1998) as in part 8 of step 1b.
The stream surfaces and the (m′, θ) plane as in part 7. Not opened: the
full text of Chen and Medioni; the measure is used as it is commonly
stated, with the turn linearised, and the code is written here.

Not done in this step: the flow check in FoehnCraft of parts 9 to 11. The
written pair has the same form as theirs (a turn about the axis, faces
matched node for node), which FoehnCraft reads. The flow checks of those
three parts were made on their grids before the ring's corners moved and
were not run again either.

Rules taken out to see a test fail: 17, each alone. Ten were caught as
the tests stood. Three got a test of their own: the blocks wound all
together (the test part swept back by 50°, proposed without the gate, must
pass `block.check`), the section moved by whole turns to lie between its
cut lines (the swept test passage turned about the axis to eight places:
without the rule there is no layout at three of them) and the ring's room
measured square to a cut line that runs askew (a lens beside a cut line
at 45°). The check that one face turned is the other was not caught at
first, because three other tests stood before it: that the angle between
the centroids is a whole fraction of a turn within the fit tolerance,
that the two meridians are alike, and that the fitted motion turns by
the pitch. All three say less than the check itself and were taken out
of the code; the check is now caught by a look-alike, the test part with
its second cut face waved round the axis by up to 0.02 rad, which must
get no pair. One rule is kept without a test: each face looks away from
the other round the axis. It keeps a wheel with one passage cut out,
whose two cut faces are turned copies too, from being read as that
passage; no such part is among the fixtures.

Limits: the cells lean by about the sweep where the lines across the
passage meet the cut faces, so a vane swept by 55° is flagged and one
swept more needs another layout there (feet of the two sides at
different places along the passage); at 60° on this part the cut face and
the rim are one face (a smaller feature angle is untried); the cut faces
must run from the inlet to the outlet without turning back along the
passage, and the inlet must lie off the axis; the grid's cut faces lie
between the cut lines of nine stations and not on the cut face's facets
(they match each other, and the volume is right to 0.3 %); one vane per
passage; few cells from hub to shroud at the default level; a section
whose points lie in tight groups of three or more beside a sharp nose is
untried.

### Step 1c, part 13: cells from hub to shroud and wall layers in a passage

Maintainer's card of 2026-12-25 (more span cells and wall layers): the
wheel passages of the test kit get more cells from hub to shroud, and
wall layers on the vane, the hub and the shroud. Modules
`mesh_algorithms::block::passage` (the counts and the laws of the stack's
edges) and `mesh_engine::block_propose::passage` (the first height handed
on, the report).

**Where it stood.** The stack had one cell size, the vane's perimeter at
the middle station over `cells_around` (16), and counted the span with
it: 6 cells from hub to shroud on the two axial test passages, 3 on the
radial one and 2 on the swept one, whose vane is long and whose passage
is low. A wall spacing (`layers.first_height`) was reported by the gate
and not used by the stack: the ring round the vane was one cell thick
(0.06 to 0.14 on the test parts) and the cells on hub and shroud a share
of the span.

**The span's count.** The span takes at least as many cells as the
passage has from cut face to cut face past the vane at the even size:
the two gaps and twice the ring. A passage between two walls needs its
cells across the distance between them whatever that distance is beside
the vane's length, and the count across the pitch is the one the layout
already has for the other pair of sides. 12, 15, 12 and 10 cells on the
four test passages.

**Wall layers.** With a first height h and the growth g (1.25, or
`layers.growth`):

1. *Across the ring.* The ring's edges take the growth law of BS-06
   from h at the vane, with as many cells as the longest of them needs
   (the fewest that reach its length from h with a growth of at most g).
   A first height no smaller than the ring's even cell leaves the ring
   as it was.
2. *Beyond the ring.* Each of the ten lines that leave the ring's outer
   side (three toward the inlet, three toward the outlet, two to each
   cut line) starts from the ring's last cell at its corner grown once
   more and grows to the even size, so the cells do not jump where the
   ring ends. Its class takes the count that needs. The edges on the
   inlet, the outlet and the cut lines stay even: in the four corner
   blocks the lines fan from the graded side to the even one.
3. *Along the span.* Every edge from hub to shroud takes the growth law
   from h at both ends, up to the even size between; the count is the
   larger of the one that needs and the span's count above.

One rule holds for all three: an edge takes the growth law only where
it has room for its first cell once per cell, and keeps even cells
otherwise (the law would shrink the cells away from the wall there, and
it refuses an edge shorter than its first cell).

The grid's own rule (step 1a part 5) then gives every line that ends on
a wall the end cell of its block edges.

**Compared** (ALG-16), on the four test passages with h = 0.04, gate
numbers of the smoothed trial grid: the lines beyond the ring graded as
built (the corner blocks fan), against the grading carried on along the
whole class, to the inlet, the outlet and the cut lines, as an H grid
carries its clustering (six more edges with a law, the two cut lines'
start cells made equal).

| | cells | as built: scaled Jacobian, worst face, growth | carried on |
|---|---|---|---|
| Straight vane | 9,744 | 0.81, 16.7°, 3.3 | 0.81, 13.6°, 3.2 |
| Cambered 40° | 13,620 | 0.55, 33.7°, 5.1 | 0.61, 32.1°, 6.7 |
| Radial | 24,640 | 0.59, 35.8°, 7.6 | 0.57, 32.9°, 7.5 |
| Swept back 45° | 30,492 | 0.32, 57.4°, 14.1 | 0.33, 57.5°, 13.6 |

No difference beyond what the smoother evens out; the variant with
fewer rules is built.

**Results** (default level, `--plan` from the bare surface).

| | before | now, no wall spacing | with wall layers |
|---|---|---|---|
| Straight vane | 2,112 cells, 6 span, 0.81 | 4,224, 12 span, 0.81, 15.4° | h 0.03: 11,136 cells, 16 span, 2 across the ring, good 0.81, wall cells 0.030 (tallest 0.034) |
| Cambered 40° | 2,724, 6, 0.66 | 6,810, 15, 0.67, 32.7° | h 0.03: 17,424, 16, 3, good 0.51, 0.030 (0.032) |
| Radial | 768, 3, 0.67 | 3,072, 12, 0.66, 23.4° | h 0.04: 24,640, 20, 5, good 0.59, 0.032 (0.046) |
| Swept back 45° | 488, 2, 0.43 | 2,440, 10, 0.43, 54.0° | h 0.08: 16,672, 16, 3, **flagged 0.34**, 0.048 (0.082) |

The wall cells are those of the gate's `wall_spacing`: the median and
the tallest height of the trial grid's cells on the walls, normal to the
wall. Where the ring is thinner than its cells at h (round the nose of
the radial parts) the cells are lower than asked. The wheels of eight
without a wall spacing: 33,792, 54,480, 24,576 and 19,520 cells.

**The swept vane with layers is flagged.** With any first height tried
(0.08 to 0.01: scaled Jacobian 0.34, 0.33, 0.32, 0.32, 0.27) the worst
cell is the first one on the vane at a corner of its sharp tail, on the
hub; at h = 0.03 four cells of 37,680 are below 0.4. Before the
smoother the ring's blocks are fair there (0.39 to 0.69) and the H
blocks are not (0.19, their cells lean by the sweep); the smoother
squares the H blocks (0.5 to 0.9) by moving the nodes on the ring and on
the vane along the vane, toward the tail on one side, and the one-cell
fan round the tail turns with them. With the wall's nodes held (wall
sliding off) the ring stays fair and the H blocks stay at 0.15. So the
cause is the layout's lean at the cut lines (part 12's limit), which
thin cells at the tail show more than the one thick cell did. Tried and
dropped: the cells along the vane starting at the tail and the nose from
the cell round them, or from the first height (1.3 to 1.6 times the
cells, the radial gate 195 s instead of 18 s, the swept part still
0.31).

**Time.** The gate's smoother takes 200 to 600 steps on the layered
grids of the three passages cut along planes (2 to 11 s) and 2,000 to
2,800 on the swept one, also without layers (16 s for its 2,440 cells,
3 s before for 488; 37 s with h = 0.08). The test kit now has 48 steps
and takes about 4 minutes on four cores (40 steps in 41 s before).

**Tests.** `mesh_algorithms::block::passage`:
`the_span_has_as_many_cells_as_the_passage_from_cut_face_to_cut_face`,
`a_first_height_gives_wall_layers_on_the_vane_the_hub_and_the_shroud`
(the wall cells of the grid, the first and last cells of the ring's
edges, of the lines that leave it and of the span's edges, the cut faces
still matched when turned),
`a_first_height_as_thick_as_the_ring_leaves_the_ring_even`;
`mesh-engine/tests/block_propose.rs`:
`a_blade_passage_gets_the_wall_spacing_asked_on_its_vane_hub_and_shroud`.
The test kit proposes and writes each of the four passages a second
time with wall layers.

**Literature.** Nothing new opened. The ring with its clustering and
the H blocks as in part 7 (Chen and Schwab 1988); the growth law is
this crate's own (BS-06).

Not done in this step: no flow was computed on the new grids in
FoehnCraft (part 16 does it), and none of them was read back there.

**Rules taken out one by one to see a test fail:** 15. Eleven were
caught at once (the span's floor and the ring in its count, the ring's
count and law, the first height the ring cannot hold, the lines that
leave the ring with their counts and their start one growth above the
ring's last cell, the span's law, the first height refused where it is
not positive, the engine handing the height on). Three were guards of
the same kind, one each across the ring, beyond it and along the span:
even cells where the edge has no room for its first cell. No test part
has such an edge across or beyond the ring, so none failed; they are now
one rule (`grown`) with a test of its own, and the stack is asked for a
first height taller than the passage. One was removed: the start cell of
a line that leaves the ring was held at the even size, which the growth
law does by itself.

Limits: the vane's layers must fit in the ring (5 % of the chord), so a
first height above the ring's even cell gives layers on hub and shroud
only; round the nose and the tail the vane has one cell per 45° at the
default level, with layers too; the cells along the vane do not start
smaller beside the layers, so the first cells on the vane are long
(aspect up to 50 on the radial part with h = 0.01); a swept vane with
layers is flagged until the layout stops leaning at the cut lines; the
lines across the ring lean toward its 45° corners, so the wall cell is a
little lower than h there.

### Step 1c, part 14: a layout for a swept tail

Maintainer's card of 2026-12-25 (build the three-block tail layout): the
triangle left behind a swept tail gets three blocks round a centre
point, a sharp tail four blocks at its edge; aim: good up to about 60°
on the kit's swept part. Modules `mesh_algorithms::block::passage` (the
layout, its choice) and `mesh_engine::block_propose::passage` (the
choice by name, the fall-back, the report).

**Where it stood.** The ring and ten H blocks (parts 7 to 13) lay their
lines from the ring to the two cut lines round the axis, so between cut
lines that lean with a swept vane the cells lean by about the sweep. On
the made-up vane swept back by 45° the gate was good with 0.43 and
flagged with wall layers (0.34); at 50° and 55° it was flagged without
layers too (0.39 and 0.33), and the smoother, squaring the leaning
cells, took a minute and a half. A first trial the same day (staggered
feet, three blocks at the tip; not merged) showed where the worst cells
sit: not in the leaning H blocks but at the tail's tip, where two ring
blocks stand on a tip much smaller than the ring is thick.

**The geometry.** Two lines that meet the two cut lines at the same m′
(the periodic match, BS-26) cannot both stand square on cut lines that
lean: the line square from the trailing edge to the cut line the tail
leans away from has its foot ahead of the tail, and its twin on the
other cut line lies opposite the vane's far side. Carried on from the
edge to the other cut line's end at the outlet, the tail's line cuts a
triangle off the passage behind the tail: the wake's direction, the
outlet and that line. One block cannot fill a triangle; three round a
point of valence 3 can (the tri-center split of this crate, BS-03).
Where a cut line meets the outlet at a constant radius the corner is
90° less the sweep for any layout, so no cell there has a scaled
Jacobian over the sweep's cosine (0.57 at 55°, 0.50 at 60°).

**The layout** (`ring_h_swept_tail`, 21 blocks; in the plane (m′, θ) of
a station, the cut lines rising along the passage):

- The ring ends at the trailing edge: four blocks meet there, the
  ring's last block on each side and the two blocks either side of the
  wake line. Each of the ring's two lines across at the edge stands half
  way between its side and the wake line, and the ring's normals turn
  to that over two ring thicknesses.
- The wake line runs from the edge straight down the passage and meets
  the outlet square.
- The tail's line runs from the edge to its foot square on the second
  cut line. From the twin of that foot on the first cut line a line
  crosses to the vane's first side, to the point of it nearest to the
  twin, and through the ring.
- The centre point lies below the wake line's middle, half way down to
  the triangle's third side, and no lower than half way down to the
  ring's corner on the first side. Its line runs from the outlet level
  through the centre point to the wake line and on to the second cut
  line, half way from the tail's foot to the outlet; its twin crosses to
  the first side as well.
- Three blocks round the centre point fill the triangle; four blocks,
  two by two, lie between the wake line and the second cut line; the
  nose and the inlet keep the blocks they had.

Cut lines that fall along the passage get the same layout turned over
(the station's plane read from the second cut line to the first, the
two cut patches keeping their names).

**Where it is taken.** At every station: a sharp tail (the two sides,
read over the ring's thickness, stand at less than 60°), cut lines that
lean with the vane (the tail's foot lies ahead of the tail), at least
half a ring thickness of the first side between the lines that cross to
it, and every block turning the same way round. A passage that fits at
every station takes the layout; any other keeps the ring and ten H
blocks. Both are named in the proposal (`alternatives`), and
`mesher.layouts` chooses either by name; a choice that does not fit is
refused with the reason. A threshold on the sweep (the layout from 40°
only) was built first and taken out: side by side the layout is no
worse wherever it fits (table), and with wall layers at 40° the ring
and ten H blocks are already flagged.

**Compared** (ALG-16), made-up radial passage `swept_vaned_sector`,
default level, `--plan` from the bare surface, gate (scaled Jacobian,
worst face angle, time); ring and ten H blocks against the layout the
passage now gets by itself:

| Sweep | ring and ten H blocks | now | with wall layers 0.08: ring and ten H | now |
|---|---|---|---|---|
| 0°, 10° | 0.66, 0.65 | the same (no room) | | |
| 15° | 0.63, 31.1° | 0.66, 36.3° | 0.57, 35.4° | 0.57, 40.5° |
| 20° | 0.61, 34.6° | 0.70, 33.9° | 0.54, 36.6° | 0.56, 39.9° |
| 30° | 0.55, 40.7° | 0.55, 29.4° | 0.46, 42.9°, 34 s | 0.51, 41.8°, 8 s |
| 40° | 0.48, 49.5° | 0.49, 34.4° | flagged 0.37, 50.8°, 50 s | 0.50, 44.6°, 18 s |
| 45° | 0.43, 54.0°, 15 s | 0.47, 37.1°, 7 s | flagged 0.34, 38 s | 0.51, 46.2°, 20 s |
| 50° | flagged 0.39, 59.2°, 95 s | 0.48, 42.8°, 8 s | flagged 0.31, 58.7°, 41 s | 0.51, 45.7°, 21 s |
| 55° | flagged 0.33, 64.6°, 106 s | 0.50, 47.2°, 11 s | flagged 0.31, 65.2°, 117 s | 0.50, 58.9°, 13 s |

At 45° the passage has 21 blocks and 3,047 cells (16 and 2,440 before),
with layers 24,384 (16,672). The worst cells are no longer behind the
tail: at 30° and above they sit at the nose's tip (0.47 at 45° on both
sides of the tip, the cells behind the tail 0.52 and more), which the
layout does not touch. At 60° the patch proposal finds no pair on this
part (part 12), unchanged.

**Tried and dropped.**

- A wake line level with the cut lines and ring lines square to the
  vane at the edge: 45° with layers only just good (0.405), one cell at
  the tail's tip on the shroud. The smoother slides the outlet's nodes
  until the wake line meets the outlet square, which squeezes the block
  between the first side and the wake line to 37° at the tip. Hence the
  wake line straight down the passage and the ring lines half way.
- The centre point at the centre of the circle that touches the
  triangle's three sides: the centre point's line then crosses to the
  first side less than a ring thickness from the tail on the 45° part.
- The centre point half way down the triangle whatever the ring's
  thickness: where the triangle is wide (a test vane's shroud station)
  it lies below the ring's corner and the block from that corner to the
  first cut line's end turns in.
- From the first trial (not merged): staggered feet alone (0.33 at
  45°), three blocks at the tip (0.32), four at the tip without the
  triangle (0.37).

**Tests.** `mesh_algorithms::block::passage`: both layouts conform
(edges across a block share a count, every edge between two blocks or on
the boundary once); a sharp lens swept by 45°: the feet, the wake line,
the ring lines half way; refused at a round tail and between cut lines
that do not lean; a sharp swept vane stacked (21 blocks, no folded
cell, cut faces match when turned, the other layout by name, the ring
and ten H blocks with the outlet far behind the tail); the same swept
the other way (the mirror image, vertex for vertex).
`mesh_engine/tests/block_propose.rs`: the 45° passage takes the layout
by itself and is good (over 0.45, under 45°); both layouts of the 50°
passage pass `block.check`; the layout chosen for the 10° passage is
refused by name. Test kit: the swept part's step with wall layers
passes on good only, and the kit's limit for the tallest wall cell went
from 25 % to 30 % over the height asked, for every passage (the
maintainer's choice, 2026-12-25).

**The tallest wall cell.** With 0.08 asked at 45° the wall cells are
0.044 at the median and 0.102 at the tallest (0.082 with the ring and
ten H blocks; 0.076 on the grid before the smoother; 0.084, 0.092,
0.099, 0.103 at 20°, 30°, 40°, 50°). The tallest is the cell at the tip
of the tail on its first side at the hub, at the end of a row of 0.090
to 0.093 along the vane's last piece. That piece, from the tail's second
foot to the edge, shares its cell count with the two gap lines through
the periodic match of the cut pieces: 12 cells that are shorter along
the wall than the layer is high, and the smoother opens the last of
them. With the centre point nearer to the tail (0.35 of the wake line
for 0.5) the cell stays at 0.0995, but the scaled Jacobian falls to 0.45
and the worst face rises to 54°: not taken.

**Rules taken out one by one to see a test fail:** 12. Seven were
caught (the sharp tail, the ring lines half way, the cut patches' names
and the choice of the side when turned over, the centre point above the
ring's corner, the cut lines that lean, the points of the wall's own
turn into a sharp edge left out of the two sides: without that the 45°
passage is not blocked). Three said nothing the later checks do not say
and were removed: the threshold of 40°, the order of the points behind
the tail, the triangle's sides in order. One was relaxed: room of a
whole ring thickness on the first side kept the layout from 15° to 20°,
where it measures better than the ring and ten H blocks. One is caught
by the test kit only: with the ring's normals turned to the half-way
lines at once and not over two ring thicknesses, the ring of the 45°
part no longer holds the first height (one cell across the ring).

One more rule has no test part: a passage that takes the layout by
itself and does not pass the gate is proposed again with the ring and
ten H blocks. With the rule above taken out by hand the 45° passage
falls back that way (good 0.43, as before); no part as it is does.

**Literature.** Nothing new opened. The H blocks and the ring as in
part 7; the three blocks round a point of valence 3 are the tri-center
split (research/block-triangle-split.md).

Not done in this step: no flow was computed on the new grids in
FoehnCraft (part 16 does it), and none was read back there; the whole wheel of the 45°
part was written by the test kit only.

Limits: the layout is for a sharp tail; a strongly swept vane with a
round or a cut-off tail keeps the ring and ten H blocks and their
leaning cells. With the outlet far behind the tail (the first cut line
has passed the tail's θ before the outlet) no triangle is left and the
passage keeps the ring and ten H blocks. The nose is untouched and now
holds the worst cells; its tip takes one of two shapes in the smoother
(0.74 at 28°, 0.55 at 30° on the test part). The hard limit at the
outlet's corners, the sweep's cosine, stays. Passages swept back by 60°
and more were not measured: no pair is found on the test part. The cell
at the tail's tip stands up to 28 % over the first height asked. The
layout is not measured against the ring and ten H blocks on each part
(the gate would run twice); it is taken where it fits.

### Step 1c, part 15: a layout for a swept nose

Maintainer's card of 2026-12-25 (block layout for a strongly swept
nose): the nose gets its own block lines, as the tail got, tested on a
made-up blade; aim: gate good with a round nose swept back by 60° to
70°, without and with wall layers, and no worse on the kit's parts.
Modules `mesh_algorithms::block::passage` (the layout, its choice) and
`mesh_engine::block_propose::passage` (the choice by name, the
fall-back, the report); fixture `ducts::swept_nose_sector`.

**Where it stood.** With the layout of a swept tail (part 14) the worst
cells sit at the nose, which kept the lines of the ring and ten H
blocks: from the ring's corners at the nose to feet at the same m′ on
both cut lines. Beside a nose swept back by 60° those lines run nearly
along the vane. On the new test part (below) the gate was good up to
40° at the nose, flagged at 50° and 55° (0.31 and 0.37), and from 60°
the first grid had folded corners beside the nose that the smoother had
not undone after 60 to 100 s: no proposal.

**The test part.** `swept_nose_sector(nose, tail)`: a radial wheel of
eight vanes, the passage 1 high all the way (hub: radius 1 for an axial
length of 1, a quarter circle of radius 2, outward to radius 6; shroud:
radius 2, a quarter circle of radius 1), the lines from hub to shroud
square on both. The vane is 0.12 thick with a round nose at mid radius
3 and a tail that thins to a point over 0.5 at radius 5.5; its lean
against the radius rises from 0 at mid radius 2 to the nose's sweep at
3, is held to 3.5 and runs on to the tail's sweep. The cut faces follow
the vane's line and are planes at the inlet. All numbers are round and
its own. A first version had hub-to-shroud lines inclined by 45°: the
vane then leaned 45° against the hub, and no layout got past 0.36
there.

**The geometry.** As behind the tail, two lines that meet the two cut
lines at the same m′ cannot both stand square on cut lines that lean.
The nose's line, square on both, has its foot on the second cut line
further up the passage than its foot on the first. A line across the
passage that joins twins stands at one m′, and the corner it leaves
with a cut line is 90° less the cut line's lean there. So a cross line
at the nose's foot, where the lean is greatest, gives corners of 25° at
65°; it has to stand where the cut lines lean less, up the passage, and
the blocks between it and the nose's line are set off by one along the
cut lines. The offset leaves a triangle: the cross line, the first cut
line down to the twin of the nose's foot, and the line from there to
the cross line's end on the second cut line.

**The layout** (`ring_h_swept_nose_tail`, 40 blocks: 8 round the vane,
4 from the inlet, 7 in the triangle, 8 between the triangle and the
nose's line, 2 beside the vane's second side, and the 11 of the swept
tail's layout behind the nose's feet; in the plane (m′, θ) of a
station, the cut lines rising along the passage):

- The nose's line runs from the ring's two corners at the nose to feet
  square on both cut lines (the nearest points of the cut lines to the
  ring's corners).
- The cross line joins twins up the passage; the four blocks from the
  inlet end on it, and their lines to the inlet follow the cut line.
- The triangle between the cross line and the twin, on the first cut
  line, of the nose's foot on the second is filled by blocks round a
  centre point of valence 3 (the centroid of the three lines' feet).
- The three lines from the ring's corners and the leading edge run up
  the passage to the triangle's third side and on through the triangle
  to the cross line and the inlet, at shares 0.3, 0.45 and 0.6 of each
  line they cross. They split the triangle's blocks into seven.
- The centre point's line ends on the first cut line; the line from its
  twin crosses the three lines to a foot on the first cut line half way
  between the triangle's corner and the nose's foot there, and from
  that foot's twin and from the twin of the nose's foot a line crosses
  to the ring on the vane's second side (the nearest points of that
  side).

Two rules place the lines:

- *The cross line* stands at the first place up the passage from the
  nose's foot where the triangle's third side leaves the second cut
  line half way between that line and the cross line: the two blocks
  that meet there get the same angle. Between cut lines that lean
  evenly the triangle then has two sides alike; where the cut lines
  lose their lean ahead of the nose the cross line lands where they
  lean less. It is looked for over the first 80 % of the way to the
  inlet.
- *The centre point's line* ends where the first cut line turns between
  the triangle's corners: the mean of the cut line's points weighed by
  the fourth power of their distance from the straight line between the
  corners, each distance raised by 2 % of that line's length, which is
  the middle where the cut line hardly turns. A block corner on a kink
  of the cut line takes the kink; a kink inside a block's edge leaves a
  cell with one side on either part.

**Where it is taken.** By itself where it lays out at every station and
the cut lines lean by 40° or more at the nose (the straight line
between the nose's two feet on the first cut line, the mean of the
stations). It needs a tail that takes the layout of a swept tail, room
on the vane's second side for the two lines that cross to it (half a
ring thickness between them and to the ring's corners), and a place for
the cross line. Otherwise the passage gets the layout of a swept tail
where that fits, else the ring and ten H blocks. The proposal lists the
layouts the passage can have (`alternatives`); one chosen by name that
does not fit is refused with the reason and the layout the passage gets
by itself, and one chosen by name that does not pass the gate is
refused with its name and the gate's number (before, the message spoke
of a junction). A layout taken by itself that does not pass the gate
is tried again with the next plainer one.

**Compared** (ALG-16), `swept_nose_sector`, default level, `--plan`
from the bare surface, gate (scaled Jacobian, worst face angle, time);
the layout of a swept tail, which every one of these parts got before,
against the layout of a swept nose chosen by name, and the layout the
passage now gets by itself:

| Nose, tail | swept tail (before) | swept nose | by itself | swept nose, wall layers 0.08 |
|---|---|---|---|---|
| 20°, 15° | 0.59, 40.9°, 8 s | 0.56, 43.6°, 16 s | swept tail | |
| 30°, 20° | 0.61 | 0.56, 43.2°, 14 s | swept tail | |
| 40°, 30° | 0.53, 48.5°, 8 s | 0.54, 47.7°, 7 s | swept tail | |
| 50°, 40° | flagged 0.31 | 0.46, 55.1°, 10 s | swept nose | |
| 55°, 45° | flagged 0.37 | 0.45, 55.9°, 9 s | swept nose | 0.53, 52.9°, 17 s |
| 60°, 45° | no grid | 0.42, 56.7°, 6 s | swept nose | 0.50, 54.7°, 15 s |
| 65°, 50° | no grid | 0.46, 56.0°, 5 s | swept nose | 0.45, 58.3°, 18 s |
| 70°, 50° | no grid | 0.45, 57.0°, 4 s | swept nose | 0.42, 59.7°, 34 s |
| 65°, 10° | | 0.54, 46.4°, 11 s | swept nose | |
| 65°, 0° | | 0.53, 46.3°, 18 s | swept nose | |

"No grid": corners still folded when the run was stopped after 60 to
100 s. At 65° the passage has 5,610 cells (335 smoother steps), with
layers 36,720, wall cells 0.056 at the median and 0.070 at the tallest
of 0.08 asked. Below 40° the swept tail's layout does as well or better
with 21 blocks, so the nose's layout starts at 40°; the chord's lean
there is the one number that tells the two apart on this part (the
40° part's chord leans by less than 40°, the 50° part's by more). The
kit's first swept part (45°, part 12) is refused the layout by name:
its vane's second side has no room for the two lines, and its inlet
lies too close to the nose for the cross line. Its numbers
and those of the six parts before it are unchanged.

**Tried and dropped.**

- The cross line at the nose's foot on the second cut line (one row of
  blocks less): 0.10 at 65°. Pictures of the station planes showed the
  25° corners of the geometry paragraph and the three lines' feet
  bunched on the cross line.
- The layout of a swept nose ahead of the ring and ten H blocks' tail
  (a third layout, for a round tail): the tail's blocks folded or
  failed the gate on every part tried, whose tails are sharp. Taken out
  again; a round or cut-off tail behind a swept nose needs its own tail
  layout first.
- The centre point's line ending half way along the first cut line by
  arc length, and the cross line's place not yet tied to the triangle's
  angle: 0.39 at 65° and 70°, the worst cells at the cut line's kink on
  the shroud. Hence the two rules above.
- Two cells at least along each quarter of the nose's round: 0.41 for
  0.35 on the first, inclined test part; on the final part 0.40 at 60°
  with the rule and 0.42 without, the other sweeps the same to two
  digits, with 9 % fewer cells at 65°. Removed.

**Tests.** `mesh_algorithms::block::passage`: the layout conforms (40
blocks; edges across a block share a count, every edge between two
blocks or on the boundary once); a lens swept by 45°: the nose's line
square on both cut lines, the twins, the cross line up the passage, the
triangle's two sides alike; between cut lines with a kink ahead of the
nose: the cross line ahead of the kink, the third side at 45°, the
centre point's line at the kink; refused without room on the second
side; a sharp swept vane stacked (the layout by itself from 40°, 40
blocks, 8 vane faces, no folded corner, the cut faces match when
turned; below 40° the tail's layout, the nose's by name; with the inlet
close to the nose refused by name). `mesh_engine/tests/block_propose.rs`:
the 65° passage takes the layout by itself and is good (over 0.43 in
under 2,000 smoother steps); the 20° passage keeps the tail's layout,
gets the nose's by name, and the ring and ten H blocks chosen by name
are refused with the gate's number. Test kit: the 65° passage is its
eighth part (`swept-nose-passage`: plan, mesh, wheel of eight, and the
same with wall layers 0.08; 56 steps).

**Rules taken out one by one to see a test fail:** 7. Three were caught
as they stood: the 40° of lean for the choice, the cross line's place
(half way), the centre point's line at the cut line's turn. One was
not caught and got its test: room on the vane's second side (on a
wide passage the two lines land at the trailing edge). Three said nothing
the later checks do not say, or nothing at all, and were removed: the
nose's feet in order along the cut lines (the cross line's search and
the blocks' order say it), the cross line's points in order (the same),
and the two cells per quarter of the nose's round (above).

One rule has no test part, as in part 14: the fall-back to the next
plainer layout when the one taken by itself does not pass the gate.

**Literature.** Nothing new opened. The triangle's blocks round a point
of valence 3 are the tri-center split (research/block-triangle-split.md);
the pairing of a point of valence 3 with one of valence 5 across a row
of blocks set off by one is the textbook picture of a quad mesh's
dislocation.

Not done in this step: no flow was computed on the new grids in
FoehnCraft (part 16 does it), and none was read back there beyond the test kit's export;
the full CI run was not started.

Limits: the layout carries that of a swept tail, so a strongly swept
nose ahead of a round or a cut-off tail has no layout. It needs room
ahead of the nose (the kit's first swept part has none). A vane that
runs into hub or shroud through a fillet is not told from them (part
8), whatever its sweep. The layout is measured on one made-up family of
vanes, whose cut faces are planes at the inlet; the threshold of 40° is
taken from it. The hard limit where a cut face meets the inlet or the
outlet at a constant radius, the sweep's cosine, stays (0.64 at the
part's 50° tail). The cells are no better than about 0.42 to 0.46 from
55° on.

### Step 1c, part 16: the flow on the swept passages in FoehnCraft

Parts 12 to 15 wrote grids and computed no flow on them. Done on
2026-12-28 with FoehnCraft 2.4 on the grids the test kit
(`tools/checks/rough_blocking.py`, 56 of 56 steps passed) writes for its
two swept parts: the vane swept back between curved cut faces and the
vane with a swept nose. Steady laminar flow, density 1 kg/m³, speed 1 m/s
into the inlet along the axis, pressure 0 at the rim, viscosity such that
the Reynolds number on the rim's radius is 100, residual 1e-9. The passage
has its cut faces as a pair turned by 45°, the wheel none:

| | Swept vane: passage | wheel of 8 | Swept nose: passage | wheel of 8 |
|---|---|---|---|---|
| Cells | 3,047 | 24,376 | 5,610 | 44,880 |
| Iterations to 1e-9 | 153 | 153 | 191 | 189 |
| Mean pressure at the inlet (Pa) | 8.925334 | 8.925334 | 4.733982 | 4.733982 |
| Axial force on the walls, per passage (1e-5 N) | 1.1701 | 1.1701 | 0.67535 | 0.67535 |
| Velocity, largest difference to the wheel, every copy turned (m/s) | 3.4e-10 | | 1.7e-8 | |
| Pressure, largest difference to the wheel (Pa) | 1.7e-10 | | 5.0e-9 | |

The largest speeds are 2.32 and 1.58 m/s; the cell centres of the turned
passage and of the wheel agree to 5e-18 m. The mass that crosses the cut
faces is about half (swept vane) and one and a half times (swept nose) the
passage's own flow, so the pair is loaded.

The grids with cells from hub to shroud and wall layers of part 13 (first
height 0.08 of the part's unit) converge as well: 24,384 cells in 361 and
36,720 cells in 474 iterations, the inlet pressure 9.369 Pa (+5.0 %) and
4.814 Pa (+1.7 %) against the coarser grids without layers. No wheel was
computed for them, and no grid study was made: these numbers show that
the grids carry a flow, not how exact it is.

FoehnCraft's warning BAL003 on the passages (its schemes add energy, 2.3 to
2.5 % in parts 9 and 11, 7 to 26 % here), which the wheels never gave, is
no property of the grids: its energy check read the velocity across the
pair without turning it.

## 8. Sources also checked

- Paper lists: [SIGGRAPH 2025](https://kesen.realtimerendering.com/sig2025.html)
  and [SIGGRAPH 2026](https://kesen.realtimerendering.com/sig2026.html)
  (first 100,000 characters of each page; one related entry, Designing 3D
  Anisotropic Frame Fields with Odeco Tensors, Zhu et al. 2025),
  [Eurographics 2026](https://kesen.realtimerendering.com/eg2026Papers.htm)
  (Volume Quantization with Flexible Singularities for Hexahedral Meshing,
  Brückler and Campen; DiskScissors, Hinderink and Campen; the layout
  embedding paper and a learned cuboid abstraction from Kobbelt's group),
  [SGP 2025](https://diglib.eg.org/handle/10.2312/3607286) (Mint; Robust
  Construction of Polycube Segmentations via Dual Loops; The Affine Heat
  Method, Soliman and Sharp).
- Group pages: [Keenan Crane](https://www.cs.cmu.edu/~kmcrane/),
  [Bruno Lévy](https://brunolevy.github.io/),
  [RWTH Aachen graphics](https://www.graphics.rwth-aachen.de/publications/)
  (2026 list only).
- Site searches for hexahedral, quad layout, polycube, frame field, medial
  axis and skeleton work of 2024 to 2026 on the pages of ETH IGL, Toronto
  DGP, NYU GCL, MIT GDP, TU Wien, discretization.de, MPI Informatics, LIX,
  Stanford Geometry, UW GRAIL and Caltech Multi-Res returned nothing that
  fits blocking. One search per group of sites, not a full reading of their
  publication lists.
- **Not opened:** the full texts behind the abstracts. Numbers quoted are
  those on the abstract pages. Each build step reads the papers it
  implements and records that in its own section of this note.
