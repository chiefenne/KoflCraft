#!/usr/bin/env python3
"""One command that checks the crankshaft and piston pin offset of the
crank-slider (requirement MOT-24) on this machine.

    python3 tools/checks/crank_offset.py

It builds kofl, runs the tests of the motion laws, the bundle tests, the
tool registry and the command line tests, then builds a motion bundle of
the generated cylinder with a pin offset of 4 mm and a crankshaft offset of
-9 mm (stroke 90 mm, rod 150 mm) and replays it. It prints one line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/crank-offset-check/NN-step.log. The last line says
whether every step passed; the exit status is 0 only then. About two
minutes after the build. Needs Python 3 and cargo, nothing else. It writes
only below target/.
"""

import json
import math
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "crank-offset-check"
KOFL = str(REPO / "target" / "release" / "kofl")

results = []


def run(command):
    """Exit status, stdout, stderr and seconds of a command run in the repository."""
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except Exception as problem:  # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{mark}  {name:<30} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def first_line(text):
    try:
        return json.loads(text)["error"]["message"][:110]
    except (ValueError, KeyError):
        return (text.strip().splitlines() or ["no output"])[-1][:110]


def built(status, out, err):
    return status == 0, "built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def bundle(status, out, err):
    """The law in motion.json and where the cylinder is smallest."""
    if status != 0:
        return False, first_line(err)
    index = json.loads((WORK / "cylinder" / "motion.json").read_text())
    law = index["bodies"][0]["motion"]
    e, r, rod = 0.013, 0.045, 0.15
    shift = math.degrees(math.asin(e / (rod + r)))
    rows = index["certificate"]["epochs"][0]
    smallest = min(zip(rows["domain_volume"], rows["theta"]))
    largest = max(zip(rows["domain_volume"], rows["theta"]))
    ratio = largest[0] / smallest[0]
    ok = (
        abs(law["pin_offset"] - e) < 1e-15
        and abs(law["tdc"] + shift) < 1e-12
        and smallest[1] % 360 == 0
        and ratio < 11.0
    )
    return ok, (
        f"offset {law['pin_offset'] * 1000:.1f} mm, tdc in the file {law['tdc']:.2f} deg, "
        f"smallest volume at {smallest[1]:g} deg, largest at {largest[1]:g} deg, ratio {ratio:.4f} (at most 11)"
    )


def replay(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    return result["passed"] is True, f"passed: {str(result['passed']).lower()}, {len(result['failures'])} failures"


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Crank and pin offset check (MOT-24). Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    config = WORK / "cylinder.json"
    config.write_text(json.dumps({
        "case": "cylinder_piston", "bore": 0.08, "stroke": 0.09, "rod": 0.15,
        "pin_offset": 0.004, "crank_offset": -0.009, "compression_ratio": 11.0,
        "core_cells": 3, "radial_cells": 2, "axial_cells": 4,
    }, indent=2))
    if step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("motion law tests", cargo_test + ["-p", "mesh-engine", "--lib", "--", "motion::law"], tests(5))
        step("all bundle tests", cargo_test + ["-p", "mesh-engine", "--test", "motion"], tests(16))
        step("tool registry tests", cargo_test + ["-p", "mesh-tools"], tests(7))
        step("command line tests", cargo_test + ["-p", "mesh-cli", "--test", "kofl", "--", "motion", "tools_md"],
             tests(5))
        cylinder = str(WORK / "cylinder")
        if step("cylinder with offsets", [KOFL, "motion", "build", str(config), cylinder], bundle):
            step("replay of the cylinder", [KOFL, "motion", "check", cylinder], replay)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
