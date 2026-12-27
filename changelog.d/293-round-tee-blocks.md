- **A round T-junction is blocked automatically**: `kofl mesh PART PLAN
  --mesher block --plan` finds a straight round pipe with a branch at a right
  angle in the STL and proposes its blocks, 27 for a half model with a
  symmetry plane and 54 for the full part, also when the edge between the
  pipes is rounded (gallery and recipe 293).
