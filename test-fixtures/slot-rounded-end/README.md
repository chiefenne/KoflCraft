# Slot with a rounded end

A part for the 2D mesher with a place its blocks cannot mesh (PL-17 in section 4h of [the requirements](../../docs/requirements.md)): a dead-end slot whose end is a half circle. The centre line of the slot stops in the middle of the rounded end, which has no block pattern, so a mesh of quads only keeps its blocks in the straight part and gets free quads in the end. Scripted with round numbers; free for the repository, the tests and the recipes.

| File | What |
|---|---|
| [slot.stl](slot.stl) | A slot 300 long and 100 wide (`x = 0 … 300`, `y = 0 … 100`) that ends in a half circle of radius 50 about (300, 50), drawn as 49 flat triangles in the plane `z = 0`: a fan from the corner (0, 0), the half circle as 48 chords of 3.75°. Text STL, lengths in millimetres. Area of the shape 33,927 mm² (30,000 + π 50² / 2), of the triangles 33,924 mm². Written by a few lines of Python (the points of the outline to six decimals); no part of anyone's design. |

`kofl mesh slot.stl OUT --cells quads` meshes it in 2D: the short straight edge is the open end (`inlet` at `x = 0`), the rest `walls`. Recipe [324](../../docs/recipes/2d.md#free-quads-in-places).
