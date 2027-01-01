# The first layer height where a stack is squeezed (BL-05)

2027-01-01. Question: where the wall layers do not fit (a narrow gap, an
inner corner) every layer of a column shrinks by the same share, the height
scaling of Garimella & Shephard (2000), chosen by the maintainer on
2026-11-24. The first cell at the wall then gets thinner with the stack, and
with it the wall distance a solver sees. Can the first cell keep its height,
and what does that cost?

Trigger: a design brief the maintainer brought (body-fitted layers round
immersed bodies), which keeps the inner layers fixed and relaxes the outer
ones first. FoehnCraft's layers of immersed bodies shrink by one share too
(`LayerOptions::fractions`, "at the same fractions everywhere"), so the rule
is new to both programs and is written once, in the shared crate
`mesh-layers`.

## The rule

A stack of the heights h1 .. hN keeps the share s of its height T. With m
kept layers (`layers.keep_first`):

- the layers 1 .. m keep their heights;
- the layers m+1 .. N get (1 - t) hk + t hm, all with the same t between 0
  and 1, chosen so that the stack is s T high: t = 0 is the asked stack,
  t = 1 a stack whose outer layers are all as high as layer m;
- a stack lower than that one shrinks as a whole, from it.

The top of the stack is at s T in every case, so the squeeze itself (how
much room a stack gets) does not change, only where the rows lie inside it.
The distances change continuously with s. Layers that do not grow (ratio 1)
have nothing to relax and keep the even squeeze. Code:
`mesh_layers::Stack`, used by `duct/front.rs` for the rows of the mesh and
for the fronts that the squeeze tests for collisions. The rule is written
from first principles; no paper or code was used for it.

Other ways considered and not built: a lower growth ratio solved for the
height (a root per wall point, the same order of the layers, no closed
form); dropping layers (the maintainer's earlier choice is the same count
everywhere).

## Measured

`kofl mesh` of this branch, release build, Linux x86_64. "First thinner":
wall points whose first cell is thinner than asked. "Above 70": faces
between two layer cells of one row more than 70 degrees non-orthogonal.
The share of the height kept and the squeezed wall points are the same with
and without the setting in every case but the last.

| Case | Squeezed wall points | First thinner: even, 1 kept | Least first share: even, 1 kept | Above 70: even, 1 kept | Worst angle: even, 1 kept |
|---|---|---|---|---|---|
| Tee, 6 layers (0.01, growth 1.3) | 289 of 2,733 | 289, 31 | 0.24, 0.51 | 14, 20 | 82.7, 84.8 |
| Tee, 8 layers | 859 of 2,733 | 859, 130 | 0.12, 0.35 | 32, 67 | 83.7, 86.2 |
| Furnace, 6 layers (0.008, growth 1.3) | 668 of 1,536 | 668, 198 | 0.17, 0.36 | 24, 34 | 81.9, 81.5 |
| Furnace, 8 layers | 1,039 of 1,536 | 1,039, 313 | 0.04, 0.36 | 115, 55 | 83.8, 84.8 |
| Elbow, 6 layers (0.008, growth 1.3) | 35 of 1,046 | 35, 0 | 0.49, 1.00 | 12, 9 | 77.6, 77.5 |
| Heat exchanger assembly, 5 layers, coarse sizes of recipe 254 | 75 of 34,452 | 75, 0 | 0.49, 1.00 | 36, 36 | 80.1, 80.1 |

Two kept layers on the tee: 49 (six layers) and 210 (eight) first cells
thinner, 20 and 80 faces above 70 degrees.

## What it gives and what it costs

- The first cell keeps its height at 70 to 100 % of the squeezed wall
  points. Where the stack is lower than one of equal layers it still gets
  thinner, but less (least share 0.35 to 0.5 instead of 0.04 to 0.24).
- Neighbouring columns now divide their height differently, so the faces
  between layer cells of one row tilt more where the share changes along
  the wall: more faces above 70 degrees on the tee and the six-layer
  furnace. On the furnace with eight layers and on the elbow there are
  fewer, because the flattest cells of the even squeeze are gone.
- No default changes: without the setting every mesh is the same as before.

## Not covered

- Opening layers, the 2D mesher and the block meshers keep their own
  rules.
- FoehnCraft does not call the crate yet.
- The gap rule, the rule for the opposite wall and the limit along the wall
  still differ between the two programs (30 % of the gap against a core of
  two cells; a 45 degree cone against facing normals; 0.3 against 0.5 per
  length). They are to be measured against each other and then move into
  the same crate.
