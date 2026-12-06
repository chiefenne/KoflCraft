#!/usr/bin/env python3
"""One command that checks block grid nodes on STL creases (B2 part 3) on
this machine.

    python3 tools/checks/block_creases.py

It builds the tests and kofl, runs the feature curve tests, the pent roof
crease test, the STL pipe test, the block tests of mesh-algorithms and
mesh-engine, the pent roof bench case (TFI and variational) and
`kofl mesh` on the pent roof topology, and prints one line per step: PASS
or FAIL and the numbers that matter. The whole output of a step is kept
in target/block-creases-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. Needs Python 3 and
cargo.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "block-creases-check"

results = []


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    seconds = time.time() - start
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n")
    try:
        passed, note = judge(done.returncode, done.stdout, done.stderr)
    except Exception as problem:  # unexpected output is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append((name, passed, log))
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<36} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def built(status, out, err):
    return status == 0, "built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def bench(status, out, err):
    rows = {}
    for line in out.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) >= 12 and cells[0] == "pent_roof":
            rows[cells[1]] = cells
    t, v = rows["tfi"], rows["variational"]
    tfi_off, var_deg, var_off, var_jac = float(t[10]), float(v[3]), float(v[10]), float(v[6])
    ok = status == 0 and tfi_off < 0.05 and var_off < 0.05 and var_deg < 20.0 and int(v[8]) == 0
    return ok, (f"TFI {t[3]} deg, variational {var_deg} deg (was 27.5), min scaled J {var_jac}, "
                f"ridge off the roof {var_off} first spacings (was 10.1)")


def mesh(status, out, err):
    report = json.loads((WORK / "pent-roof-mesh" / "report.json").read_text())
    nodes = report["smoothing"]["nodes"]
    crease_edges = [e for e in report["edges"] if e.get("follows") == "stl_crease"]
    dev = report["surface_deviation"][0]["from_facets"]["max_of_diagonal"]
    ok = status == 0 and nodes["on_creases"] >= 20 and len(crease_edges) == 1 and dev < 1e-4
    return ok, (f"{report['cells']} cells, {nodes['on_creases']} nodes slide on the ridge, "
                f"{len(crease_edges)} edge on the crease, off the STL {dev:.1e} of its size")


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Block creases check. Logs: {WORK.relative_to(REPO)}/. About five minutes after the build.\n")
    test = ["cargo", "test", "--release", "--locked"]
    if step("build tests", test + ["-p", "mesh-engine", "-p", "mesh-algorithms", "--no-run"], built) and \
            step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("feature curve tests (new)", test + ["-p", "mesh-algorithms", "--lib", "block::feature"], tests(3))
        step("pent roof ridge slides (new)", test + ["-p", "mesh-engine", "--lib", "crease_nodes_slide"], tests(1))
        step("pipe on an STL (part 2)", test + ["-p", "mesh-engine", "--lib", "stl_walls"], tests(1))
        step("mesh-algorithms block tests", test + ["-p", "mesh-algorithms", "--lib", "block::"], tests(55))
        step("mesh-engine block tests", test + ["-p", "mesh-engine", "--lib", "block"], tests(35))
        step("pent roof bench case", ["cargo", "run", "--release", "--locked", "-q", "-p", "mesh-engine",
                                      "--example", "block_smoother_benchmark", "--", "pent_roof"], bench)
        kofl = REPO / "target" / "release" / "kofl"
        step("kofl mesh pent roof", [str(kofl), "mesh", "test-fixtures/block-bench/pent_roof.json",
                                     str(WORK / "pent-roof-mesh")], mesh)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
