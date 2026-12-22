#!/usr/bin/env bash
# Known vulnerabilities, unsound and yanked crates among the locked
# dependencies (cargo-deny with the RustSec advisory database).
#
#   tools/vulncheck.sh                                  this machine's target
#   tools/vulncheck.sh --target x86_64-pc-windows-msvc  one target
#   tools/vulncheck.sh --target all-release             every release target
#
# Exceptions stand in deny.toml, each with a reason that starts with its
# last day ("until 2027-03-31: ..."). An exception without a day, or past
# it, fails the check.
# Needs: cargo install cargo-deny --locked --version 0.22.3
set -euo pipefail
DENY_VERSION=0.22.3
RELEASE_TARGETS="x86_64-unknown-linux-gnu aarch64-unknown-linux-gnu x86_64-pc-windows-msvc aarch64-apple-darwin x86_64-apple-darwin"

root="$(cd "$(dirname "$0")/.." && pwd)"
targets="$(rustc -vV | sed -n 's/^host: //p')"
while [ $# -gt 0 ]; do
  case "$1" in
    --target) targets="${2:?--target needs a value}"; shift 2 ;;
    -h|--help) sed -n '2,/^set -/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
    *) echo "vulncheck: unknown argument $1 (see --help)" >&2; exit 2 ;;
  esac
done
[ "$targets" = all-release ] && targets="$RELEASE_TARGETS"
cd "$root"

have="$(cargo deny --version 2>/dev/null | awk '{print $NF}' || true)"
if [ "$have" != "$DENY_VERSION" ]; then
  echo "vulncheck: needs cargo-deny $DENY_VERSION (found: ${have:-none}):" >&2
  echo "  cargo install cargo-deny --locked --version $DENY_VERSION" >&2
  exit 1
fi

python3 - <<'P'
import datetime, re, sys
bad = 0
for line in open("deny.toml", encoding="utf-8"):
    m = re.search(r'\bid\s*=\s*"([^"]+)"', line.split("#")[0])
    if not m:
        continue
    day = re.search(r'reason\s*=\s*"until (\d{4}-\d{2}-\d{2}): \S', line)
    if not day:
        print(f'vulncheck: exception {m[1]} needs reason = "until YYYY-MM-DD: why"', file=sys.stderr); bad = 1
    elif datetime.date.fromisoformat(day[1]) < datetime.date.today():
        print(f"vulncheck: exception {m[1]} ended on {day[1]}", file=sys.stderr); bad = 1
sys.exit(bad)
P
args=(); for t in $targets; do args+=(--target "$t"); done
cargo deny --locked --all-features "${args[@]}" check advisories
