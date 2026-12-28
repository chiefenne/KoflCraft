# Flat face

A part without thickness for the 2D mesher (PL-02 in section 4h of [the requirements](../../docs/requirements.md)): a drawing of a section, as a sketch exported from CAD gives it. Scripted with round numbers; free for the repository, the tests and the recipes.

| File | What |
|---|---|
| [plate.stl](plate.stl) | A plate of 200 x 100 with a square hole of 40 x 40 in its middle (`x = 80 … 120`, `y = 30 … 70`), as eight flat triangles in the plane `z = 0`. Text STL, lengths in millimetres. Area 18,400 mm². |

`kofl mesh plate.stl OUT` meshes it in 2D: the two short edges are open ends (`inlet` at `x = 0`, `outlet` at `x = 200`), the long edges `walls`, the hole `body`. Recipe [320](../../docs/recipes/2d.md#flat-face).
