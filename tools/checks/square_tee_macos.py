#!/usr/bin/env python3
"""One command that checks the wall offset fix of the polyhedral scaffold
(square tee and fork on macOS) on this machine.

    python3 tools/checks/square_tee_macos.py

It builds the tests, runs the square tee and fork test that failed on
macOS, the new shifted fork test (three shifts that turned a scaffold
tetrahedron over before the fix), every fill test, the mesh-algorithms
tests and the rest of the mesh-engine tests, and prints one line per step:
PASS or FAIL and the counts. The whole output of a step is kept in
target/square-tee-check/NN-step.log. The last line says whether every step
passed; the exit status is 0 only then. Needs Python 3 and cargo.
"""

import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "square-tee-check"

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
    return status == 0, "tests built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Square tee on macOS check. Logs: {WORK.relative_to(REPO)}/. About eight minutes after the build.\n")
    test = ["cargo", "test", "--release", "--locked"]
    if step("build tests", test + ["-p", "mesh-engine", "-p", "mesh-algorithms", "--no-run"], built):
        step("square tee and fork (failed on Mac)", test + ["-p", "mesh-engine", "--test", "fill", "--",
                                                           "--exact", "square_tee_and_fork_join"], tests(1))
        step("shifted fork, three shifts (new)", test + ["-p", "mesh-engine", "--test", "fill", "--",
                                                        "--exact", "shifted_fork_keeps_its_scaffold_valid"], tests(1))
        step("all fill tests", test + ["-p", "mesh-engine", "--test", "fill"], tests(13))
        step("mesh-algorithms tests", test + ["-p", "mesh-algorithms", "--lib"], tests(150))
        step("all mesh-engine tests", test + ["-p", "mesh-engine"], tests(110))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
