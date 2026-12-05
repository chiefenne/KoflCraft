# Block smoother benchmark topologies

Three `koflcraft.block-topology` files of the B0/B1 smoother benchmark
([research/block-smoother-benchmark.md](../../research/block-smoother-benchmark.md))
that no template makes:

- `tee.json`: round T-junction, main pipe radius 0.5 along x (x = -2..2), branch radius 0.35 along +y up to y = 1.5; 29 blocks, 61,632 cells, wall spacing 0.003.
- `square_to_round.json`: square duct of side 1 (x = 0..2) into a round pipe of diameter 1 (x = 4..6), corner radius growing by smoothstep in between; 20 blocks, 47,424 cells.
- `cylinder_duct.json`: cylinder of diameter 1 between duct walls at y = ±2 (x = -4..10), one span cell; 12 blocks, 5,480 cells.

Provenance (LIC-10): written for KoflCraft by its contributors, MIT like the repository; analytic geometry, no tool and no third-party data. Rebuild with `python3 test-fixtures/block-bench/make_cases.py` (Python 3 standard library only).
