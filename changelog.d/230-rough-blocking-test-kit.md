- Test kit for the rough blocking: `python3 tools/checks/rough_blocking.py`
  builds `kofl`, blocks five public test parts from their bare STL files
  (bent pipe, stepped chamber, bowl sector, two wheel passages) through
  `patch.propose`, `patch.set_role`, `--plan` and `--confirm`, and prints
  one PASS or FAIL line per step; `--part FILE` with `--role PATCH=ROLE`
  does the same for your own STL file. The new example
  `rough_blocking_parts` of mesh-engine writes the test parts. Guide:
  docs/rough-blocking-test.md. No change to the meshing.
