# Making a release

A release is the annotated Git tag `v<version>` on `main` plus a GitHub
release whose notes are that version's section of
[CHANGELOG.md](../CHANGELOG.md). Versions follow semantic versioning:
every 1.x version reads the files and settings that 1.0.0 reads and writes.
A file format may gain optional entries under a new minor version of the
format; removing or changing one needs KoflCraft 2.0. Meshes are not part of
this promise: cell counts and shapes may change with any version.

1. In a pull request (branch `release-v<version>-changelog`):
   - set `version` in `[workspace.package]` of `Cargo.toml` and run
     `cargo build` so `Cargo.lock` follows;
   - move every fragment of `changelog.d/` into a new section
     `## <version> (YYYY-MM-DD) – <title>` of `CHANGELOG.md`: a paragraph
     "In one paragraph", the highlights, the known limits and all changes
     grouped by topic; delete the fragments (keep `changelog.d/README.md`);
   - add the version's row at the top of the `## Summary` table;
   - update the status block of the README.
2. Merge it when CI is green.
3. Run the **Release** workflow on `main` (Actions ▸ Release ▸ Run workflow,
   or through the GitHub API) with `version` = the number without the `v`,
   first with *dry run* checked (it prints the notes and the commit it would
   tag), then without. It refuses a version whose changelog section is
   missing or that differs from `Cargo.toml`.

A subrelease (1.1.1 after 1.1.0) that takes only fixes, while `main` already
holds new features, comes from a branch `release-1-1` made from the tag
`v1.1.0`: each fix is merged into `main` first and copied there with
`git cherry-pick -x`; the pull request of step 1 has that branch as its base
and moves only the fragments of the copied fixes. Run the Release workflow
from that branch with `branch` = `release-1-1`; it refuses a version of
another line. Then add the version's changelog section and summary row to
`main` and delete those fragments there. The version in `main`'s
`Cargo.toml` follows with the next release from `main`.

Tags cannot be pushed from the cloud sessions; the workflow creates them.
Locally, after the release: `git checkout main && git pull --tags`.

## Executables

After it creates the release, the Release workflow starts **Executables**
(`.github/workflows/executables.yml`), which builds `kofl` and `mesh-mcp`
and attaches them to the release:
`koflcraft-<version>-macos-universal.tar.gz` (Apple silicon and Intel),
`koflcraft-<version>-linux-x86_64.tar.gz`,
`koflcraft-<version>-linux-aarch64.tar.gz` (64-bit ARM),
`koflcraft-<version>-windows-x86_64.zip` and `SHA256SUMS.txt`. It also
attaches the four `kraxn-<system>` files (no version in the name) of
MurmelCraft's latest release: Kraxn, the
installer of all three programs (`Kraxn.app` in a `.dmg`, a `.exe`, a
`.tar.gz` for each Linux).

To attach them to a release that exists already, run Executables by hand
with `tag` = `v<version>` and *upload* checked (unchecked, it only builds,
and the files are an artifact of the run). When GitHub has no free Mac with
Apple silicon (the Mac jobs end as cancelled or "not acquired by Runner"),
no file is attached; run it with `mac_runner` = `macos-15-intel` then, which
builds the same universal programs. A pull request that changes
`executables.yml` builds everything without uploading. The Mac builds are
signed with the Apple Developer ID and notarized by Apple (repository
secrets `APPLE_CERT_P12_BASE64`, `APPLE_CERT_PASSWORD`,
`APPLE_API_KEY_P8_BASE64`, `APPLE_API_KEY_ID`, `APPLE_API_ISSUER_ID`; how
to renew them is in MurmelCraft's `docs/release.md`, "Signing the Mac
programs"). Without the secrets (a fork) they are signed ad hoc only.

## Bills of materials and known vulnerabilities

Every release carries a software bill of materials (SBOM) per program and
target, `<program>-<version>-<target>.cdx.json` (CycloneDX 1.6), made from
`Cargo.lock` and listed in `SHA256SUMS.txt`. The workflow **Known
vulnerabilities** checks the lock file against the RustSec advisories on
every push and pull request and once a day; the Release workflow does not
start before it passes. By hand:

```sh
cargo install cargo-cyclonedx --locked --version 0.5.10   # once
cargo install cargo-deny --locked --version 0.22.3        # once
tools/sbom.sh --target all-release --out target/sbom      # without --target: this machine
tools/vulncheck.sh --target all-release
```

When it finds something, update the crate (`cargo update -p <crate>`). Only
when no fixed version exists, add an exception to `deny.toml` with the last
day it holds and the reason; it fails again after that day.
