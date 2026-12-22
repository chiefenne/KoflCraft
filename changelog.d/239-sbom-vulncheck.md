- **Bills of materials with every release.** `tools/sbom.sh` writes a
  CycloneDX 1.6 file for each program and release target; Executables
  attaches them to the release and lists them in `SHA256SUMS.txt`.
- **Known vulnerabilities stop a release.** `tools/vulncheck.sh` checks the
  lock file against the RustSec advisories, in CI on every push and pull
  request, once a day, and before each release.
- **Updated dependencies:** `serde_json` 1.0.157 (RUSTSEC-2026-0649, -0650,
  -0659: deeply nested JSON could end the MCP server) and `serde` 1.0.230
  (1.0.229 was withdrawn).
