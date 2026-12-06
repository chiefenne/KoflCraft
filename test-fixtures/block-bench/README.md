# Block smoother benchmark topologies

The `koflcraft.block-topology` files of the B0/B1 smoother benchmark
([research/block-smoother-benchmark.md](../../research/block-smoother-benchmark.md))
that no template makes:

- `tee.json`: round T-junction, main pipe radius 0.5 along x (x = -2..2), branch radius 0.35 along +y up to y = 1.5; 29 blocks, 61,632 cells, wall spacing 0.003.
- `square_to_round.json`: square duct of side 1 (x = 0..2) into a round pipe of diameter 1 (x = 4..6), corner radius growing by smoothstep in between; 20 blocks, 47,424 cells.
- `pent_roof.json` + `pent_roof.stl`: a chamber [0, 2] × [0, 1] under the roof z = 0.6 + (1 − |x − 1|)(0.5 + 0.08 sin πy), an STL of 3,072 facets (binary); its ridge is a crease inside the one roof surface, 0.08 above the straight block edge between its ends in the middle; 2 blocks, 15,360 cells, roof spacing 0.008 (B2 part 3, feature curves).
- `cylinder_duct.json`: cylinder of diameter 1 between duct walls at y = ±2 (x = -4..10), one span cell; 12 blocks, 5,480 cells.

STEP fixtures (B2, block grids on exact CAD faces), written by `make_step_cases.py`:

- `elbow.step`: the fluid of the benchmark's 90° elbow (radius 50 mm, bend radius 150 mm, legs 150 mm) as one solid in millimetres: inlet cylinder, torus, outlet cylinder (faces 0 to 2, seamless: two full-circle loops each) and two discs. The benchmark case `elbow_step` puts the elbow template's walls on faces 0 to 2.
- `barrel_chamber.step` + `barrel_chamber.json`: a box [0, 2] × [0, 1] × [0, 0.6] m under a barrel roof (a cylinder about x rising 0.15 above the eaves), six faces, twelve sharp edges (the two where the roof meets the end walls are circular arcs); the topology has 2 blocks, 6,144 cells, every wall face on one `step` surface of all six faces.
- `split_chamber.step` + `split_chamber.json`: the barrel chamber with the edges a CAD model adds (keep or relax, B2 step 3): roof and floor split in two faces at x = 1, and a 45° chamfer 10 mm high along the floor edge at y = 0 (a face 14 mm wide); nine faces, 21 edges; the topology is the barrel's with its bottom corners at the chamfer's top (z = 10 mm).

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like the repository; analytic geometry, no tool and no third-party data. Rebuild with `python3 test-fixtures/block-bench/make_cases.py` and `python3 test-fixtures/block-bench/make_step_cases.py` (Python 3 standard library only; the STEP files are written entity by entity as ISO 10303-21 text).
