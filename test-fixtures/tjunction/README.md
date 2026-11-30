# T-junction half model

A generic T-junction cut in half by its symmetry plane (no customer geometry), for the surface-file input and the half-model duct: a main pipe of radius 0.5 along x from -3 to 3, a branch of radius 0.25 along +y from the main axis to y = 2, and the symmetry plane z = 0. Patches: `main_inlet` (x = -3), `outlet` (x = 3), `branch_inlet` (y = 2), each a half disc whose straight edge lies on `symmetry` (z = 0), and `walls`.

Provenance (LIC-10):

- `tjunction.stl` (280 facets, ASCII, one solid per patch): `python3 make_tjunction.py tjunction.stl --segments 64`, with manifold3d 3.x (Apache-2.0, run as a tool) and NumPy.
- `tjunction.vtkhdf`: MurmelCraft's surface file of that STL, written by MurmelCraft 0.7.2 (main 25a4ccb) with `murmel run --script` of `mesh.open` (the STL) and `patch.save`. MurmelCraft guessed the roles from the solid names. This file is the contract test of the format KoflCraft shares with MurmelCraft ([MurmelCraft docs/surface-file.md](https://github.com/chiefenne/MurmelCraft/blob/main/docs/surface-file.md)); rewrite it with a newer MurmelCraft to check that KoflCraft still reads it.
