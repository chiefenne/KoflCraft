# One gap rule for the layers of KoflCraft and FoehnCraft

Both programs make a stack of wall layers lower where two walls come close,
each with rules of its own. This note measures the two sets against each
other in both programs (2027-01-01) and gives the rule they now share,
`mesh_layers::GapRule`.

## The two sets

| | KoflCraft | FoehnCraft |
|---|---|---|
| Height in a gap | 30 % of the gap | half the gap less one background cell |
| Opposite wall | normal within 45 degrees of facing | within 69.5 degrees |
| Change of the height along the wall | 0.3 per length | 0.5 per length |

The gap is the diameter of the largest ball that touches the wall point and
fits between the walls, in both.

## The shared rule

- Height: the larger of 30 % of the gap and half the gap less one cell. In
  a gap narrower than five cells the first is more, in a wider one the
  second.
- Opposite wall: within 45 degrees.
- Slope: 0.3.

## Shapes

A box of 2 x 0.6 x 1.2 with six layers on the body (first 0.008, growth
1.3, 0.102 in all): two tubes of radius 0.2 at a distance of 0.1 to 0.3,
or a block with a V groove 0.35 deep that opens by 40 to 69 degrees.

## FoehnCraft

Background cells of 0.05. Each row sums 20 runs: grooves of 40, 50, 60 and
65 degrees and tubes 0.1 apart, each turned by 0, 8, 17 and 30 degrees
against the background. Tangled is the test of CORE-09.

| Rules | Wall with layers | Skewness above 0.9 | Tangled cells |
|---|---|---|---|
| FoehnCraft's | 92.3 % | 5,488 | 917 |
| KoflCraft's | 99.6 % | 1,694 | 213 |
| Shared | 99.6 % | 1,692 | 211 |
| Shared, but 69.5 degrees | 98.1 % | 4,060 | 437 |

- FoehnCraft leaves the layers out where less than a fifth of a cell is
  left for them. Half the gap less one cell reaches that in any gap below
  about 2.4 cells, so the wall got bare strips there; the share does not.
- At 69.5 degrees the walls of an open groove count as a gap, and the stack
  runs out to nothing at its bottom. At 45 degrees the columns lean into
  the corner and keep their height.
- Tangled cells also appear where nothing limits the stack (tubes 0.3
  apart: 5 and 40). They have another cause, in the columns.
- On finer background cells (0.033, four turns each) the grooves gain as
  much, and the tubes come out about even:

| Shape | Wall with layers: FoehnCraft's, shared | Skewness above 0.9 | Tangled cells |
|---|---|---|---|
| Groove 40 degrees | 93.0 %, 97.4 % | 1,299, 1,497 | 233, 102 |
| Groove 50 degrees | 93.2 %, 100 % | 1,208, 380 | 243, 0 |
| Groove 60 degrees | 92.9 %, 100 % | 1,317, 108 | 234, 0 |
| Tubes 0.1 apart | 100 %, 100 % | 516, 488 | 298, 425 |
| Tubes 0.15 apart | 100 %, 100 % | 978, 1,039 | 580, 655 |
| Tubes 0.2 apart | 100 %, 100 % | 371, 263 | 232, 150 |

- Layers inside a body kept as a solid keep the slope of 0.5. At 0.3 a
  stack that fails at a corner of a turned box took the layers from half of
  the inside (test `solid_bodies_share_the_wall_faces`).

## KoflCraft

Faces between two layer cells of one row above 70 degrees, and the mean
share of the height kept. Sizes 0.03 to 0.1 for the gap shapes.

| Case | KoflCraft's rules | Shared | FoehnCraft's numbers |
|---|---|---|---|
| Tubes 0.1 apart | 0, 0.849 | 0, 0.850 | no mesh (slope 0.5: inverted scaffold tetrahedron) |
| Tubes 0.2 apart | 0, 0.835 | 0, 0.854 | 0, 0.838 |
| Tubes 0.3 apart | 0, 0.896 | 0, 0.895 | 0, 0.895 |
| Groove 60 degrees | 11, 0.876 | 11, 0.876 | 0, 0.811 |
| Tee, 8 layers | 32, 0.903 | 32, 0.903 | 52, 0.913 |
| Furnace, 6 layers | 24, 0.928 | 22, 0.926 | 38, 0.849 |
| Furnace, 8 layers | 115, 0.764 | 95, 0.752 | 87, 0.757 |

KoflCraft has no cells across the gap when it grows the layers, so it takes
the mean length of the wall edges at the point as the cell width.

The wider angle of 69.5 degrees has one gain here: in 4 of 8 grooves (50 to
69 degrees, two sizes) 9 to 12 faces of 73 to 79 degrees are gone. It costs
FoehnCraft more than that, so both take 45.

## Not covered

- A groove of 40 degrees gives no mesh in KoflCraft with any of the rules:
  the facets of the side walls without layers fold where the layers meet
  them.
- The thin cooling jacket was not run.
- FoehnCraft drops a stack below 10 % of its height; KoflCraft squeezes it
  to 2 % and never drops it. That stays: FoehnCraft can cut the wall plainly
  there, KoflCraft cannot.
