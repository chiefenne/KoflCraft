# Slot with two rounded ends

A part without a corner for the 2D mesher (PL-19 in section 4h of [the requirements](../../docs/requirements.md)): the blocks along its centre line stop at both ends, the cross field gives an O-grid. Scripted with round numbers; free for the repository, the tests and the recipes.

| File | What |
|---|---|
| [slot.stl](slot.stl) | A slot 250 long and 100 wide (`x = 0 … 250`, `y = 0 … 100`) whose ends are half circles of radius 50 about (50, 50) and (200, 50), drawn as 96 flat triangles in the plane `z = 0`: a fan from the point (200, 0), each half circle as 48 chords of 3.75°. Text STL, lengths in millimetres. Area of the shape 22,854 mm² (15,000 + π 50²), of the triangles 22,848 mm². Written by a few lines of Python (the points of the outline to six decimals); no part of anyone's design. |

Recipe [342](../../docs/recipes/2d.md#blocks-in-round-sections).
