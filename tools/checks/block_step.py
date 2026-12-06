#!/usr/bin/env python3
"""One command that checks block grids on exact STEP faces (B2, block grids
on CAD, step 2) on this machine.

    python3 tools/checks/block_step.py

It builds the tests and kofl, runs the trimmed-face tests (the heat
exchanger, the elbow and the barrel chamber STEP files), the surface
parameter test, the STEP elbow and barrel chamber grid tests and the block
tests of mesh-engine, the bench cases elbow_step and barrel_chamber (TFI
and variational), `kofl call step.inspect` on the elbow and `kofl mesh`
on the barrel chamber topology, and prints one line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/block-step-check/NN-step.log. The last line says whether every step
passed; the exit status is 0 only then. Needs Python 3 and cargo.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "block-step-check"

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


def bench_rows(out, case):
    rows = {}
    for line in out.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) >= 12 and cells[0] == case:
            rows[cells[1]] = cells
    return rows["tfi"], rows["variational"]


def bench_elbow(status, out, err):
    t, v = bench_rows(out, "elbow_step")
    ok = status == 0 and float(v[3]) < 14.5 and int(v[8]) == 0
    return ok, f"TFI {t[3]} deg, variational {v[3]} deg (analytic elbow: 28.3 and 13.6), {v[11]} s"


def bench_barrel(status, out, err):
    t, v = bench_rows(out, "barrel_chamber")
    ok = status == 0 and float(v[3]) < float(t[3]) and float(v[3]) < 15.0 and int(v[8]) == 0
    return ok, f"TFI {t[3]} deg, variational {v[3]} deg, min scaled J {v[6]}, {v[11]} s"


def inspect(status, out, err):
    result = json.loads(out)["result"]
    kinds = [f["kind"] for f in result["faces"]]
    ok = status == 0 and len(result["bodies"]) == 1 and kinds == ["cylinder", "torus", "cylinder", "plane", "plane"]
    return ok, f"unit {result['unit']}, {len(result['bodies'])} body, faces: {', '.join(kinds)}"


def mesh(status, out, err):
    report = json.loads((WORK / "barrel-mesh" / "report.json").read_text())
    nodes = report["smoothing"]["nodes"]
    on_edges = [e for e in report["edges"] if e.get("follows") == "cad_edge"]
    dev = report["surface_deviation"][0]
    off = dev["from_exact_faces"]["max"]
    ok = status == 0 and dev["kind"] == "step" and off < 1e-10 and nodes["on_creases"] >= 100 and len(on_edges) == 16
    return ok, (f"{report['cells']} cells, {nodes['on_creases']} nodes slide on sharp CAD edges, "
                f"{len(on_edges)} block edges follow CAD edges, wall nodes {off:.1e} m off the faces")


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Block grids on STEP faces check. Logs: {WORK.relative_to(REPO)}/. About three minutes after the build.\n")
    test = ["cargo", "test", "--release", "--locked"]
    bench = ["cargo", "run", "--release", "--locked", "-q", "-p", "mesh-engine",
             "--example", "block_smoother_benchmark", "--"]
    if step("build tests", test + ["-p", "mesh-geometry", "-p", "mesh-engine", "--no-run"], built) and \
            step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("trimmed STEP faces (new)", test + ["-p", "mesh-geometry", "--lib", "trimmed"], tests(5))
        step("surface parameters (new)", test + ["-p", "mesh-geometry", "--lib", "cad"], tests(4))
        step("elbow on STEP = analytic (new)", test + ["-p", "mesh-engine", "--lib", "step_walls"], tests(1))
        step("barrel roof creases (new)", test + ["-p", "mesh-engine", "--lib", "step_creases"], tests(1))
        step("mesh-engine block tests", test + ["-p", "mesh-engine", "--lib", "block"], tests(37))
        step("bench elbow_step", ["env", "BENCH_METHODS=tfi,variational"] + bench + ["elbow_step"], bench_elbow)
        step("bench barrel_chamber", ["env", "BENCH_METHODS=tfi,variational"] + bench + ["barrel_chamber"],
             bench_barrel)
        kofl = REPO / "target" / "release" / "kofl"
        request = WORK / "inspect.json"
        request.write_text(json.dumps({"file": "test-fixtures/block-bench/elbow.step"}))
        step("kofl step.inspect elbow", [str(kofl), "call", "step.inspect", "--input", str(request)], inspect)
        step("kofl mesh barrel chamber", [str(kofl), "mesh", "test-fixtures/block-bench/barrel_chamber.json",
                                          str(WORK / "barrel-mesh")], mesh)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
