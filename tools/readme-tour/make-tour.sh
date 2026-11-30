#!/usr/bin/env bash
# Make the README slideshow (assets/readme/tour.webp and the stills in
# assets/readme/tour/) from the KoflCraft Manifold mesh, pictured by MurmelCraft's
# headless export.image. Needs a release build of kofl here, a release
# build of MurmelCraft's murmel (MURMEL, default murmel on the PATH), a
# Vulkan driver (Mesa lavapipe is enough) and Python 3 with Pillow.
#
#   tools/readme-tour/make-tour.sh [WORK_DIR]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
work=$(realpath -m "${1:-$repo/target/readme-tour}")
kofl=$repo/target/release/kofl
mkdir -p "$work/meshes"
cd "$repo"

mesh() { # folder, geometry, then the further arguments of kofl mesh
  local out=$work/meshes/$1 geometry=$2; shift 2
  [ -f "$out/foehncraft.vtu" ] || "$kofl" mesh "$geometry" "$out" "$@" --handoff vtu > "$out.json"
}
m=test-fixtures/manifold
mesh manifold $m/manifold.stl --patches $m/patches.json --settings $m/settings.json

python3 -I "$here/tour.py" "$work/meshes" "$work/shots"
python3 -I "$here/make_webp.py" "$work/shots" "$repo/assets/readme"
