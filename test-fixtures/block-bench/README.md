# Block smoother benchmark topologies

Four `koflcraft.block-topology` files of the B0/B1 smoother benchmark
([research/block-smoother-benchmark.md](../../research/block-smoother-benchmark.md))
that no template makes:

- `tee.json`: round T-junction, main pipe radius 0.5 along x (x = -2..2), branch radius 0.35 along +y up to y = 1.5; 29 blocks, 61,632 cells, wall spacing 0.003.
- `square_to_round.json`: square duct of side 1 (x = 0..2) into a round pipe of diameter 1 (x = 4..6), corner radius growing by smoothstep in between; 20 blocks, 47,424 cells.
- `pent_roof.json` + `pent_roof.stl`: a chamber [0, 2] × [0, 1] under the roof z = 0.6 + (1 − |x − 1|)(0.5 + 0.08 sin πy), an STL of 3,072 facets (binary); its ridge is a crease inside the one roof surface, 0.08 above the straight block edge between its ends in the middle; 2 blocks, 15,360 cells, roof spacing 0.008 (B2 part 3, feature curves).
- `cylinder_duct.json`: cylinder of diameter 1 between duct walls at y = ±2 (x = -4..10), one span cell; 12 blocks, 5,480 cells.

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like the repository; analytic geometry, no tool and no third-party data. Rebuild with `python3 test-fixtures/block-bench/make_cases.py` (Python 3 standard library only).
