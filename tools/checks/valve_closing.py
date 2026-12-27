#!/usr/bin/env python3
"""One command that checks valves that close in a motion bundle (MOT-25) on
this machine.

    python3 tools/checks/valve_closing.py

It builds kofl, runs the tests of the feature, and builds and replays the
gallery bundle and two variants, and prints one line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/valve-closing-check/. The last line says whether every step passed;
the exit status is 0 only then. Needs Python 3 and cargo, nothing else. It
writes only below target/.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "valve-closing-check"
KOFL = str(REPO / "target" / "release" / "kofl")
GALLERY = REPO / "examples" / "gallery" / "motion" / "valve-closing" / "valve-closing.json"
LIMIT = 1e-10  # the closure limit of the format (docs/motion-bundle.md, section 6)
CARGO = ["cargo", "test", "--release", "--locked", "-p", "mesh-engine"]

results = []


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(f"$ {' '.join(command)}\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n")
    try:
        passed, note = judge(done.returncode, done.stdout, done.stderr)
    except Exception as problem:  # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append(passed)
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<36} {note}  [{time.time() - start:.0f} s]{tail}", flush=True)


def built(status, out, err):
    return status == 0, "kofl built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        counts = re.findall(r"test result: \w+\. (\d+) passed; (\d+) failed", out)
        passed, failed = (sum(int(c[k]) for c in counts) for k in (0, 1))
        return status == 0 and failed == 0 and passed >= least, f"{passed} passed, {failed} failed"

    return judge


def bundle(closed, moves):
    """The epochs named in `closed` ((start, end) pairs) are the closed ones,
    and the events of the seal hand over identity cells only unless `moves`."""

    def judge(status, out, err):
        if status != 0:
            return False, err.strip().splitlines()[-1]
        result = json.loads(out)
        have = [(e["start"], e["end"]) for e in result["epochs"] if e["closed_seals"]]
        seat = [e for e in result["events"] if e["seals_closed"] or e["seals_opened"]]
        rows = sum(e["cells"]["rows"] for e in seat)
        worst = max(max(e["closure"].values()) for e in result["events"])
        ok = have == closed and len(seat) == 2 and (moves or rows == 0) and worst < LIMIT
        return ok, f"{len(result['epochs'])} meshes, closed in {have}, {rows} cells change with the seal, closure {worst:.1e}"

    return judge


def replay(status, out, err):
    if status != 0:
        return False, err.strip().splitlines()[-1]
    result = json.loads(out)
    return result["passed"] is True, f"{len(result['checked'])} kinds of checks, {len(result['failures'])} failures"


def refused(word):
    def judge(status, out, err):
        text = out + err
        return status != 0 and "MOT001" in text and word in text, f"refused with MOT001: {word}"

    return judge


def main():
    shutil.rmtree(WORK, ignore_errors=True)
    WORK.mkdir(parents=True)

    def config(name, value):
        path = WORK / f"{name}.json"
        path.write_text(json.dumps(value))
        return str(path)

    step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built)
    step("cut of a mesh, measures, laws", [*CARGO, "--lib", "motion::"], tests(10))
    step("bundles of the format", [*CARGO, "--test", "motion"], tests(19))
    small = {"case": "valve_in_pipe", "closed": {"from": 330, "to": 30}}
    other = {**small, "layers": {"spacing": 0.0015}, "alternate": {"radial_cells": [2, 5, 3, 4]}}
    for name, path, closed, moves in [
        ("gallery valve", str(GALLERY), [(0.0, 330.0), (570.0, 720.0)], False),
        ("default law, no layers", config("small", small), [(0.0, 30.0), (330.0, 360.0)], False),
        ("two cross-sections in turn", config("other", other), [(0.0, 30.0), (330.0, 360.0)], True),
    ]:
        out = str(WORK / name.replace(" ", "-").replace(",", ""))
        step(f"build: {name}", [KOFL, "motion", "build", path, out], bundle(closed, moves))
        step(f"replay: {name}", [KOFL, "motion", "check", out], replay)
    moving = {**small, "motion": {"kind": "harmonic", "amplitude": -0.004, "phase": 0}, "lift_min": 0.001}
    step("a law that moves while closed", [KOFL, "motion", "build", config("moving", moving), str(WORK / "moving")],
         refused("must rest while it is closed"))
    failed = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not failed else f"{failed} OF {len(results)} STEPS FAILED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
