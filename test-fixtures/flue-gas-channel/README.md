# Flue gas channel

The test part of the 2D mesher (section 4h of [the requirements](../../docs/requirements.md)). The maintainer drew it by hand for this purpose on 2026-12-27 and gave it free for the repository, the tests and the gallery. Both files are stored byte for byte.

| File | What |
|---|---|
| [Flue_Gas_Channel.step](Flue_Gas_Channel.step) | One solid with exact lines and arcs (AP242), 31 faces |
| [Flue_Gas_Channel.stl](Flue_Gas_Channel.stl) | The same solid as a binary STL, 3,130 triangles |

The part is a duct of one constant section, 50 mm thick, between the planes `z = 0` and `z = 50`. Lengths are in millimetres.

| Piece | Where |
|---|---|
| Inlet | The edge `x = 0`, `y = 0 … 100`: 100 mm wide, followed by a straight run of 300 mm |
| Bend | A quarter turn to the right: inner arc of radius 100 about `(300, −100)`, outer arc of radius 725 about `(300, −625)` and a rounding of radius 50 into the outlet run |
| Outlet | The edge `y = −900`, `x = 400 … 800`: 400 mm wide, after a straight run of about 800 mm |
| Vanes | Five equal teardrop vanes in the bend, 50 mm apart in `x`: nose of radius 10 about `(460 + 50 i, −55)`, tail of radius 3 about `(476.16 + 50 i, −97.00)`, `i = 0 … 4`, two straight flanks between |

The section has six closed outlines: the outer wall with the two open ends, and one per vane. The bounding box is `x = 0 … 800`, `y = −900 … 100`, `z = 0 … 50`.
