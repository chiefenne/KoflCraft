#!/usr/bin/env python3
"""One command that checks the layer directions in corners (BL-12).

    python3 tools/checks/layer_corners.py

It builds kofl, runs the tests of the change and meshes the square tee and
the furnace with the directions along the wall normals and with those that
turn towards the corners. One line per step: PASS or FAIL, the numbers and
the seconds. The output of a step is kept in target/layer-corners-check/.
Needs Python 3 and cargo; writes only below target/.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "layer-corners-check"
KOFL = REPO / "target" / "release" / "kofl"
TESTS = REPO / "test-fixtures"
results = []


def step(name, action):
    start = time.time()
    try:
        ok, note = action(WORK / f"{len(results) + 1:02}.log")
    except Exception as error:  # a broken step is a failed step
        ok, note = False, str(error)
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<36} {note}  [{time.time() - start:.0f} s]", flush=True)


def run(command, log):
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    log.write_text(done.stdout + done.stderr)
    return done


def cargo(*arguments):
    def action(log):
        done = run(["cargo", *arguments], log)
        counts = re.findall(r"(\d+) passed; (\d+) failed", done.stdout)
        passed, failed = (sum(int(c[k]) for c in counts) for k in (0, 1))
        tests = "test" in arguments
        note = f"{passed} passed, {failed} failed" if tests else "built" if done.returncode == 0 else "see the log"
        return done.returncode == 0 and (passed > 0 or not tests), note

    return action


def compare(name, surface, patches, layers, base):
    """Both meshes: more height kept and fewer poor faces with the new one."""

    def action(log):
        got = {}
        for way in ("plain", "smooth"):
            settings = json.loads(base.read_text())
            settings.setdefault("layers", {}).update(layers)
            settings.setdefault("advanced", {})["plain_layer_growth"] = way == "plain"
            file = WORK / f"{name}-{way}.json"
            file.write_text(json.dumps(settings))
            out = WORK / f"{name}-{way}"
            done = run([KOFL, "mesh", surface, out, "--patches", patches, "--settings", file], log)
            if done.returncode:
                return False, f"{way} mesh failed, see {log}"
            growth = json.loads((out / "report.json").read_text())["layer_growth"]
            got[way] = growth["mean_share"], growth["non_orthogonality"]["beside"]["above_70"]
        (a, m), (b, n) = got["plain"], got["smooth"]
        return b > a and n < m, f"height kept {100 * a:.1f} -> {100 * b:.1f} %, faces above 70 deg {m} -> {n}"

    return action


def main():
    shutil.rmtree(WORK, ignore_errors=True)
    WORK.mkdir(parents=True)
    release = ["--release", "--locked"]
    step("build kofl", cargo("build", *release, "-p", "mesh-cli"))
    step("direction field unit tests", cargo("test", *release, "-p", "mesh-algorithms", "--lib", "duct::growth"))
    step("tee test, old against new", cargo("test", *release, "-p", "mesh-engine", "--test", "layer_growth"))
    tee, furnace = TESTS / "tee", TESTS / "furnace"
    step("tee, 6 layers", compare("tee", tee / "tee.stl", tee / "tee.patches.json",
                                  {"count": 6, "first_height": 0.01, "growth": 1.3},
                                  REPO / "examples/gallery/polyhedral/layer-corners/settings.json"))
    step("furnace, 6 layers", compare("furnace", furnace / "furnace.stl", furnace / "furnace.patches.json",
                                      {"count": 6, "first_height": 0.008, "growth": 1.3}, furnace / "settings.json"))
    good = all(results)
    print(f"ALL {len(results)} STEPS PASSED" if good else f"{results.count(False)} OF {len(results)} STEPS FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
