#!/usr/bin/env python3
"""The rough-blocking test kit: one command that builds kofl and blocks
seven public test parts from their bare STL files, the way an engineer
would, on this machine.

    python3 tools/checks/rough_blocking.py

For each part it runs `patch.propose`, names the openings it leaves open
(`patch.set_role`), proposes the blocks (`kofl mesh PART PLAN --mesher
block --plan`) and writes the mesh (`kofl mesh PLAN/blocks.json MESH
--confirm`); for the four wheel passages it also writes the whole wheel
of eight turned copies, and proposes and writes the passage a second
time with wall layers on the vane, the hub and the shroud
(`layers.first_height`). It prints one line per step: PASS or FAIL and
the numbers that matter (the gate's verdict, the smallest scaled
Jacobian, the worst face angle, the cells; with wall layers the wall
cells the trial grid got beside the height asked). Everything a step wrote and its whole
output stay in target/rough-blocking-check/<part>/: open the
`mesh/foehncraft.vtkhdf` files in ParaView (`mesh-layers/` with wall
layers), and `plan/blocks.svg` shows the proposed blocks. The last line says whether every step passed;
the exit status is 0 only then. Needs Python 3 and cargo.

Your own STL file, in two runs (docs/rough-blocking-test.md):

    python3 tools/checks/rough_blocking.py --part ~/parts/my.stl
    python3 tools/checks/rough_blocking.py --part ~/parts/my.stl --role opening_1=inlet --role opening_2=outlet

The first run proposes the patches and lists those left without a role;
the second names them and proposes and writes the blocks. Results go to
target/rough-blocking-check/my/.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "rough-blocking-check"
KOFL = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target")).resolve() / "release" / "kofl"

# part: the patches to name after patch.propose (name, role); for one
# passage of a wheel (its cut faces a periodic pair) the first cell height
# of the wall layers of its second proposal, and the gate verdicts that
# proposal may get. The swept-back vane with layers is kept and flagged:
# its cells lean with the sweep, and the thin cells at the vane's tail
# show it (docs/rough-blocking-test.md).
PARTS = [
    ("bent-pipe", [("opening_1", "inlet"), ("opening_2", "outlet")], None, ()),
    ("stepped-chamber", [("opening_1", "inlet"), ("opening_2", "outlet")], None, ()),
    ("bowl-sector", [("zmax", "wall")], None, ()),
    ("vaned-passage", [("zmin", "inlet"), ("zmax", "outlet")], 0.03, ("good",)),
    ("cambered-vane-passage", [("zmin", "inlet"), ("zmax", "outlet")], 0.03, ("good",)),
    ("radial-wheel-passage", [("zmin", "inlet"), ("opening_1", "outlet")], 0.04, ("good",)),
    ("swept-vane-passage", [("zmin", "inlet"), ("opening_1", "outlet")], 0.08, ("good", "flagged")),
]

results = []


def step(name, command, judge, cwd=REPO):
    """Run a command, let `judge(status, stdout)` say (passed, note), print one line."""
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True)
    seconds = time.time() - start
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(str(c) for c in command) + f"\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n")
    try:
        passed, note = judge(done.returncode, done.stdout)
    except Exception as problem:  # unexpected output is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append((name, passed, log))
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<40} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def built(status, out):
    return status == 0, "built" if status == 0 else "the build failed"


def wrote(status, out):
    return status == 0, f"{len(out.split())} parts written" if status == 0 else "failed"


def named(folder, roles):
    def judge(status, out):
        patches = json.loads((folder / "part.patches.json").read_text())["patches"]
        names = {p["name"]: p.get("role") for p in patches}
        ok = status == 0 and all(names.get(n) == r for n, r in roles)
        found = ", ".join(f"{n} {r}" for n, r in names.items())
        return ok, found

    return judge


def planned(folder):
    def judge(status, out):
        proposal = json.loads((folder / "plan" / "proposal.json").read_text())
        regions = proposal["regions"]
        gates = [r.get("gate") or {} for r in regions]
        verdicts = [g.get("verdict") for g in gates]
        ok = status == 0 and proposal.get("complete") is True and all(v == "good" for v in verdicts)
        g = min(gates, key=lambda g: g.get("min_scaled_jacobian", 9.0))
        note = (
            f"{len(regions)} region(s) {'blocked whole' if proposal.get('complete') else 'NOT all blocked'}, "
            f"gate {'/'.join(str(v) for v in verdicts)}, scaled Jacobian {g.get('min_scaled_jacobian', float('nan')):.2f}, "
            f"worst face {g.get('max_non_orthogonality_deg', float('nan')):.1f} deg"
        )
        for r in regions:
            g = r.get("gate") or {}
            if g.get("verdict") != "good":
                why = r.get("reason") or (f"gate {g.get('verdict')}" if g else "")
                print(f"      region {r.get('kind')}: {r.get('route')}  {why}")
        return ok, note

    return judge


def layered(folder, asked, verdicts):
    """The proposal with wall layers: blocked whole, the gate's verdict one
    of `verdicts`, the wall cells no higher than asked (median up to 5 %,
    the tallest up to 25 % over it), more than one cell across the ring."""

    def judge(status, out):
        proposal = json.loads((folder / "plan-layers" / "proposal.json").read_text())
        region = proposal["regions"][0]
        gate = region.get("gate") or {}
        wall = gate.get("wall_spacing") or {}
        cells = region.get("cells") or {}
        median, largest = wall.get("median", float("nan")), wall.get("largest", float("nan"))
        ok = (
            status == 0
            and proposal.get("complete") is True
            and gate.get("verdict") in verdicts
            and median <= 1.05 * asked
            and largest <= 1.25 * asked
            and cells.get("across_ring", 0) > 1
            and cells.get("span", 0) >= cells.get("cut_to_cut", 1)
        )
        note = (
            f"gate {gate.get('verdict')}, scaled Jacobian {gate.get('min_scaled_jacobian', float('nan')):.2f}, "
            f"wall cells {median:.3f} (tallest {largest:.3f}, asked {asked}), "
            f"{cells.get('span')} cells hub to shroud, {cells.get('across_ring')} across the ring"
        )
        return ok, note

    return judge


def meshed(folder, sub, copies):
    def judge(status, out):
        report = json.loads((folder / sub / "report.json").read_text())
        whole = report.get("full_part") or {}
        cells = whole.get("cells", report.get("cells"))
        text = f"{cells:,} cells" if isinstance(cells, int) else "written"
        if copies:
            text += f", {whole.get('copies')} turned copies"
            if whole.get("copies") != copies:
                return False, text + f" (expected {copies})"
        return status == 0 and (folder / sub / "foehncraft.vtkhdf").exists(), text

    return judge


def call(folder, tool, request):
    path = folder / f"{tool.replace('.', '-')}-{len(list(folder.glob('*.request.json')))}.request.json"
    path.write_text(json.dumps(request))
    return [str(KOFL), "call", tool, "--input", path.name]


def run_part(part, stl, roles, layers=None, verdicts=(), propose_only=False):
    """Patches, roles, --plan, --confirm (and the whole wheel) of one part."""
    folder = WORK / part
    folder.mkdir(parents=True)
    shutil.copy(stl, folder / "part.stl")
    # kofl writes new files only: each step its own map, the last part.patches.json
    maps = [f"patches-{k}.json" for k in range(len(roles))] + ["part.patches.json"]
    commands = [call(folder, "patch.propose", {"surface": "part.stl", "output": maps[0]})]
    for k, (name, role) in enumerate(roles):
        commands.append(
            call(folder, "patch.set_role", {"surface": "part.stl", "patches": maps[k], "name": name, "role": role, "output": maps[k + 1]})
        )
    labels = [f"{part}: patch.propose"] + [f"{part}: name {n} {r}" for n, r in roles]
    if propose_only:
        return step(labels[0], commands[0], proposed(folder / maps[0]), cwd=folder)
    if not all(step(l, c, (lambda s, o: (s == 0, "ok")), cwd=folder) for l, c in zip(labels[:-1], commands[:-1])):
        return False
    if not step(labels[-1], commands[-1], named(folder, roles), cwd=folder):
        return False
    patches = json.loads((folder / "part.patches.json").read_text())["patches"]
    wheel = any(p.get("role") == "periodic" for p in patches)
    if not step(f"{part}: --plan", [str(KOFL), "mesh", "part.stl", "plan", "--mesher", "block", "--plan"], planned(folder), cwd=folder):
        return False
    ok = step(f"{part}: --confirm", [str(KOFL), "mesh", "plan/blocks.json", "mesh", "--confirm"], meshed(folder, "mesh", 0), cwd=folder)
    if wheel:
        (folder / "wheel.json").write_text(json.dumps({"output": {"full_part": True}}))
        ok = step(
            f"{part}: whole wheel",
            [str(KOFL), "mesh", "plan/blocks.json", "wheel", "--confirm", "--settings", "wheel.json"],
            meshed(folder, "wheel", 8),
            cwd=folder,
        ) and ok
    if layers:
        (folder / "layers.json").write_text(json.dumps({"layers": {"first_height": layers}}))
        ok = (
            step(
                f"{part}: --plan, wall layers",
                [str(KOFL), "mesh", "part.stl", "plan-layers", "--mesher", "block", "--plan", "--settings", "layers.json"],
                layered(folder, layers, verdicts),
                cwd=folder,
            )
            and step(
                f"{part}: --confirm, wall layers",
                [str(KOFL), "mesh", "plan-layers/blocks.json", "mesh-layers", "--confirm"],
                meshed(folder, "mesh-layers", 0),
                cwd=folder,
            )
            and ok
        )
    return ok


def proposed(path):
    def judge(status, out):
        patches = json.loads(path.read_text())["patches"]
        open_ = [p["name"] for p in patches if p.get("role") in (None, "unspecified")]
        found = ", ".join(f"{p['name']} {p.get('role')}" for p in patches)
        print(f"      patches: {found}")
        if open_:
            print("      name the open ones with --role, e.g. " + " ".join(f"--role {n}=inlet" for n in open_[:1]) + (" " + " ".join(f"--role {n}=outlet" for n in open_[1:2]) if len(open_) > 1 else ""))
            print("      roles: inlet, outlet, wall, symmetry (patch.set_role takes the others too)")
        return status == 0, f"{len(patches)} patches, {len(open_)} without a role"

    return judge


def main():
    args = argparse.ArgumentParser(description="The rough-blocking test kit.")
    args.add_argument("--part", help="your own STL file instead of the seven test parts")
    args.add_argument("--role", action="append", default=[], help="PATCH=ROLE, a role for a patch patch.propose left open")
    args = args.parse_args()
    if args.part:
        stl = Path(args.part).expanduser().resolve()
        if not stl.is_file():
            sys.exit(f"no file {stl}")
        roles = []
        for r in args.role:
            name, _, role = r.partition("=")
            if not role:
                sys.exit(f"--role {r}: write PATCH=ROLE, e.g. opening_1=inlet")
            roles.append((name, role))
        shutil.rmtree(WORK / stl.stem, ignore_errors=True)
        WORK.mkdir(parents=True, exist_ok=True)
        print(f"Rough blocking of {stl.name}. Results and logs: {(WORK / stl.stem).relative_to(REPO)}/.\n")
        if step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
            run_part(stl.stem, stl, roles, propose_only=not roles)
        return finish()
    shutil.rmtree(WORK, ignore_errors=True)
    WORK.mkdir(parents=True)
    print(f"Rough-blocking test kit. Results and logs: {WORK.relative_to(REPO)}/. About four minutes after the build.\n")
    ok = step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built) and step(
        "write the seven test parts",
        ["cargo", "run", "--release", "--locked", "-q", "-p", "mesh-engine", "--example", "rough_blocking_parts", "--", str(WORK / "parts")],
        wrote,
    )
    if ok:
        for part, roles, layers, verdicts in PARTS:
            run_part(part, WORK / "parts" / f"{part}.stl", roles, layers, verdicts)
    finish()


def finish():
    print()
    failed = [name for name, passed, _ in results if not passed]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
