#!/usr/bin/env bash
# Software bills of materials (SBOM, CycloneDX 1.6 JSON) of the released
# programs, one file per program and target, made from Cargo.lock.
#
#   tools/sbom.sh                                    this machine's target
#   tools/sbom.sh --target aarch64-apple-darwin      one target
#   tools/sbom.sh --target all-release --out DIR     every release target
#
# The files are DIR/<program>-<version>-<target>.cdx.json (default
# target/sbom). The path of this checkout is taken out of them.
# Needs: cargo install cargo-cyclonedx --locked --version 0.5.10
set -euo pipefail
CYCLONEDX_VERSION=0.5.10
CRATES="mesh-cli mesh-mcp"
BINS="kofl mesh-mcp"
RELEASE_TARGETS="x86_64-unknown-linux-gnu aarch64-unknown-linux-gnu x86_64-pc-windows-msvc aarch64-apple-darwin x86_64-apple-darwin"

root="$(cd "$(dirname "$0")/.." && pwd)"
targets="$(rustc -vV | sed -n 's/^host: //p')"
out="$root/target/sbom"
while [ $# -gt 0 ]; do
  case "$1" in
    --target) targets="${2:?--target needs a value}"; shift 2 ;;
    --out) out="${2:?--out needs a folder}"; shift 2 ;;
    -h|--help) sed -n '2,/^set -/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
    *) echo "sbom: unknown argument $1 (see --help)" >&2; exit 2 ;;
  esac
done
[ "$targets" = all-release ] && targets="$RELEASE_TARGETS"

have="$(cargo cyclonedx --version 2>/dev/null | awk '{print $NF}' || true)"
if [ "$have" != "$CYCLONEDX_VERSION" ]; then
  echo "sbom: needs cargo-cyclonedx $CYCLONEDX_VERSION (found: ${have:-none}):" >&2
  echo "  cargo install cargo-cyclonedx --locked --version $CYCLONEDX_VERSION" >&2
  exit 1
fi

mkdir -p "$out"; out="$(cd "$out" && pwd)"
cd "$root"
# cargo-cyclonedx writes beside each Cargo.toml: take its files away again
clean() { find . -path ./target -prune -o -name "*_bin.cdx.json" -type f -print0 | xargs -0 rm -f; }
trap clean EXIT
clean
for t in $targets; do
  cargo cyclonedx --quiet --format json --spec-version 1.6 --describe binaries --target "$t"
  for c in $CRATES; do
    version="$(cargo metadata --locked --no-deps --format-version 1 \
      | python3 -c 'import json,sys; print(next(p["version"] for p in json.load(sys.stdin)["packages"] if p["name"]==sys.argv[1]))' "$c")"
    for b in $BINS; do
      f="crates/$c/${b}_bin.cdx.json"
      [ -f "$f" ] || continue
      file="$out/$b-$version-$t.cdx.json"
      ROOT="$root" python3 - "$f" "$file" <<'P'
import json, os, sys
root = os.environ["ROOT"]
text = open(sys.argv[1], encoding="utf-8").read().replace(root, "")
bom = json.loads(text)
with open(sys.argv[2], "w", encoding="utf-8") as f:
    json.dump(bom, f, indent=1, ensure_ascii=False)
    f.write("\n")
print(f"{os.path.basename(sys.argv[2])}: {len(bom.get('components', []))} components")
P
    done
  done
  clean
done
