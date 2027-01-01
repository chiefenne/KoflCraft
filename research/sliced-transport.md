# Sliced optimal transport for joining layers: assessed and parked

Assessment of 2027-01-01, asked by the maintainer. Nothing of it is built,
and nothing is planned. The note is here so that the question is not tested
again.

**Question.** Could the join between the wall layers and the surrounding
mesh start from a gap: leave a gap above the layer top, map the points of
one side onto the other "in an optimal way" with sliced optimal transport,
and connect from there, possibly conformal? And do these methods help at
another place in KoflCraft or FoehnCraft?

**Answer.** No, for the join. In a 3D trial the sliced matching sent 71 to
78 % of its mass to the wrong side of the body, and moving the background
points with it folded about a quarter of the faces. The closest-point map,
which the cut at the layer top and its layer columns use
([hex-core-cut.md](hex-core-cut.md)), folded none. No other place was found
where sliced transport beats what the programs have.

## What was assessed

- **Paper:** K. Nguyen, *An Introduction to Sliced Optimal Transport:
  Foundations, Advances, Extensions, and Applications*, Foundations and
  Trends in Computer Graphics and Vision 17(3-4), 2025,
  [arXiv:2508.12519](https://arxiv.org/abs/2508.12519) (v3 of 2026-12-22).
  A survey of 236 pages, not a new method.
- **Library:** [python-sliced-transport](https://github.com/sliced-transport/python-sliced-transport)
  (PST) 0.1.0 of 2026-12-26 by the same author: first release, marked
  alpha, MIT, Python only (NumPy, PyTorch or JAX).

Optimal transport asks how to move one set of points onto another with the
least total work. On a line that is sorting: the first point goes to the
first, the second to the second. Sliced transport projects both sets onto
many random lines, solves each line by sorting and averages. It gives a
fast distance between two point clouds, approximate plans (who goes to
whom) and flows that move one cloud towards the other.

The paper says itself (its section 2.6) that the sliced methods do not give
the optimal map and that the flow may not reach the target even with the
same number of points on both sides. Its applications are losses for
machine learning, statistics, colour transfer, texture synthesis, sample
points for rendering, shape retrieval and rigid alignment. Meshing, cells
and faces do not appear in it.

## The trial

A made-up rounded box with a wall layer stands turned in a background of
cubes (17° and 30° in 2D; 17° and 10° about two axes in 3D). The layer top
is 0.05 above the wall. Background cells are removed up to half a cell
beyond the layer top, which leaves a stepped boundary and a gap of 1.1 to
1.2 cells on average. The idea was read in two ways:

1. **Match:** work out which layer top point belongs to which background
   point, then connect the pairs.
2. **Move:** move the background boundary points onto the layer top, so
   that the background faces become the tops of the layer columns.

Compared were the closest point, the exact optimal transport (reference
solver POT, not sliced, as the best that transport can do) and the sliced
methods of the library: the best single direction (Min-SWGG), the average
over 500 directions (expected sliced transport), a sliced gradient flow and
the library's distribution transfer (IDT). For the move, the targets of the
transport methods are evenly spread points on the layer top, as many as
there are background points. That is the best case for transport.

### Match, 3D

3,600 layer top points against 1,200 background points at cell size 0.06;
in brackets 7,440 against 2,480 points at cell size 0.04.

| Method | Mass sent to the wrong side of the body | Mass on links leaning more than 45° from the wall normal | Mean link length in cells | Pairs in the plan |
|---|---|---|---|---|
| Closest point | 0 % (0 %) | 1.2 % (1.2 %) | 1.26 (1.27) | 1,200 (2,480) |
| Exact optimal transport | 0.7 % (1.6 %) | 42.6 % (60.6 %) | 1.56 (1.84) | 3,600 (7,440) |
| Sliced, best single direction | 75.1 % (78.3 %) | 94.2 % (96.1 %) | 6.49 (9.31) | 4,778 (9,905) |
| Sliced, average of 500 directions | 70.9 % (75.0 %) | 95.0 % (96.8 %) | 7.64 (11.0) | 1,583,680 (3,891,308) |

In 2D (151 layer top points against 84 and 90 background points) the two
sliced plans send 38 % and 41 % of the mass to the wrong side at both
turns. Of the links of the single direction, 58 % (17°) and 43 to 50 %
(30°, two seeds) cross another link.

### Move, 3D

A face counts as folded when at least one of its four corners turns inside
out after the move. 1,198 background boundary faces at cell size 0.06,
2,478 at 0.04.

| Method | Faces folded, cell 0.06 | Faces folded, cell 0.04 | Faces turned over completely | Same result every run |
|---|---|---|---|---|
| Closest point | 0 % | 0 % | 0 % | Yes |
| Exact optimal transport to even points | 21.1 % | 21.8 % | 1.7 % | Yes |
| Sliced flow to even points, two seeds | 26.0 % and 24.8 % | 22.8 % and 23.0 % | 3.5 to 4.7 % | No: the points land 0.14 to 0.16 cells apart |
| Distribution transfer of the library | 54.3 % | 44.0 % | 9.9 to 13.9 % | Not tested, one run |

With the closest point, 0.3 % of the faces (0.8 % at cell size 0.04) end up
smaller than a tenth of the mean area: the thin faces that any cut or snap
makes and that the small-cell rule of the cut handles. The sliced flow
leaves points up to 0.6 cells off the layer top, so it needs a
closest-point step at the end in any case; that step changes the folded
share by 0.1 points at most.

In 2D the sliced flow works: no swapped pair in 90 points and even
spacing at 30°, one swapped pair in 84 at 17°. Points on a closed curve
have an order and the flow mostly keeps it. Points on a surface have no
such order.

## Reading

1. **A join is about neighbours, transport is about amounts.** A conformal
   join needs every face on one side to meet its partner on the other,
   with the same neighbours round it. Transport only makes sure that the
   right amount of mass arrives. Even the exact answer folds a fifth of
   the faces.
2. **Sorting along a line mixes front and back.** A point on the near side
   of a closed body and a point on its far side can have the same rank on
   a line, so most of the sliced mass goes through the body. More
   directions do not cure it; the average is a blur over all pairs.
3. **Balanced transport has to move mass sideways**, because the two sides
   do not have the same point density. Cells need the opposite: links
   along the wall normal.
4. **For two surfaces one cell apart the closest point is already the
   least-work map.** It is exact, costs one distance query
   ([surface-queries.md](surface-queries.md)) and is the same every run.
5. **Random directions give another mesh for each seed**, against
   reproducible meshes.

The thought behind the idea holds: do not force two finished patterns
together, let one side define the other. That is what the cut does, where
every cut face is the top of exactly one layer column. Its weak spot
(skewed faces and a few tangled cells where walls stand at an angle to the
cubes) comes from how the cubes are sliced, not from who is matched to
whom, so transport does not reach it. Leaving a gap and filling it with
transition cells is what the earlier hex core did ([hex-core.md](hex-core.md));
the cut replaces it because it measured better.

## Other places

None of the leads below needs the library. The one-dimensional case is a
sort and a difference.

| Place | What transport could do | Verdict |
|---|---|---|
| Seeds of the polyhedral core after a size field | Sliced sampling (Paulin et al. 2020) spreads points after a density | No: made for sample points of rendering integrals; the weighted centroidal seeding meets the size targets ([m2-size-control.md](m2-size-control.md)) |
| Cell volumes that follow the size field exactly | Exact semi-discrete transport with a power diagram (Lévy 2015, 2022), not sliced | Unchanged: deferred, not rejected ([m2-size-control.md](m2-size-control.md)) |
| Node spacing along block edges | In one dimension, spacing after a size law is transport | Already there: the edge laws (BS-06) |
| Node spacing inside block grids | Transport-based moving meshes (Monge-Ampère; Budd, Weller, Browne; McRae et al. 2018), exact, not sliced | Parked lead: shown on simple convex regions; the variational smoother covers it today |
| Periodic pairs, contacts, interfaces | Match the nodes of two faces | No: the transform is known, the nearest point or an imprint is exact |
| A block template fitted to a geometry variant | Sliced partial transport in place of the nearest-point step of a rigid alignment (Bonneel & Coeurjolly 2019) | Parked lead: only if that requirement comes back |
| Moving meshes (`kofl motion`) | Cells that move with the flow (Lévy 2022) | No: the mesh files do not carry cell positions per step ([motion-epoch-planner.md](motion-epoch-planner.md)) |
| FoehnCraft: objectives of the optimiser and the adjoint | "Make this profile look like that target profile" as a one-dimensional transport distance | Small lead, when a case must match a whole distribution |
| FoehnCraft: sprays against measurements | One score for a computed against a measured drop size distribution | Small lead: needs a histogram beside the moment sums |
| FoehnCraft: radiation directions, partitioning, SPH start positions | Evenly spread points, balanced parts | No: scrambled Sobol sequences, METIS and coordinate bisection, lattice and packed fills are in place |

## Licence, patents, clean room

- The library is MIT; it is in the register of section 14a of the
  requirements. Read: README, licence, third-party notices, changelog,
  design notes, docstrings and function names. The released package
  (PyPI) and POT (MIT) were run as separate processes for the numbers
  above (LIC-13). No algorithm source was read or copied.
- The publisher allows the paper's text for research, teaching and private
  study. That covers text and figures, not the mathematics; none of its
  text or figures is used here.
- Google Patents lists 121 documents for "sliced Wasserstein" (2027-01-01).
  The first ten are machine learning uses, most by HRL Laboratories.
  Titles only were read, no claims. Read the claims before any build.
- If the one-dimensional step is ever wanted, it is written from the
  papers (Rabin, Peyré, Delon & Bernot 2011; Pitié, Kokaram & Dahyot 2007).

## Decision

The maintainer chose on a decision card of 2027-01-01 to park it with this
note. The cut at the layer top stays as planned, in both programs.

The trial scripts (`gap2d.py`, `gap3d.py`, `figs.py`), their numbers as
JSON and two pictures are in the project files under
`koflcraft/sliced-transport/` (not in the repository). They need Python
with numpy, scipy, matplotlib, pot and sliced-transport 0.1.0, and each
run takes under 30 seconds.

## Sources

- K. Nguyen (2025), *An Introduction to Sliced Optimal Transport*,
  https://arxiv.org/abs/2508.12519 (read: contents, sections 2.6, 3.5,
  5.3, 6.3 and 7).
- python-sliced-transport 0.1.0,
  https://github.com/sliced-transport/python-sliced-transport (commit
  3f2b69c) and https://pypi.org/project/sliced-transport/.
- POT, Python Optimal Transport, 0.9.7, https://pythonot.github.io/
  (exact reference solver, run only).
- Named from the survey or from this repository's notes and not re-read:
  Rabin, Peyré, Delon & Bernot (2011); Pitié, Kokaram & Dahyot (2007);
  Bonneel & Coeurjolly (2019); Paulin et al. (2020, abstract read);
  Cozzi & Santambrogio (2025); Lévy (2015, 2022); Budd, Weller and
  Browne; McRae et al. (2018).
