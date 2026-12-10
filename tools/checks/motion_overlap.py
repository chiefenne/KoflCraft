#!/usr/bin/env python3
"""One command that checks the overlap operator between two meshes (stage
KE1: motion.transfer, polyhedral events) on this machine.

    python3 tools/checks/motion_overlap.py

It builds kofl, runs the tests of the feature, the benchmark and the
commands of the two gallery entries, and prints one line per step: PASS or
FAIL and the numbers that matter. The whole output of a step is kept in
target/motion-overlap-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. Needs Python 3 and cargo,
nothing else. It writes only below target/.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "motion-overlap-check"
KOFL = str(REPO / "target" / "release" / "kofl")
LIMIT = 1e-10  # the closure limit of the format (docs/motion-bundle.md, section 6)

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
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def built(status, out, err):
    return status == 0, "kofl built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def benchmark(status, out, err):
    exact = [line.split() for line in out.splitlines() if line.startswith("exact")]
    plain = [line.split() for line in out.splitlines() if line.startswith("floating point")]
    if status != 0 or len(exact) != 3 or len(plain) != 3:
        return False, "the benchmark did not run through"
    # columns of an exact line: name, pairs, open, rows, columns, moments, ...
    is_open = sum(int(row[2]) for row in exact)
    worst = max(float(value) for row in exact for value in row[3:6])
    left_open = ", ".join(row[3] for row in plain)
    ok = is_open == 0 and worst < LIMIT
    return ok, f"exact: {is_open} cells open, worst closure {worst:.1e}; floating point leaves {left_open} open"


def worst_of(closure):
    return max(float(value) for value in closure.values())


def bundle(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    events = result["events"]
    kinds = sorted({e["kind"] for e in events})
    worst = max(worst_of(e["closure"]) for e in events)
    ok = kinds == ["polyhedral"] and worst < LIMIT
    return ok, f"{len(result['epochs'])} meshes, {len(events)} events {'/'.join(kinds)}, worst closure {worst:.1e}"


def replay(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    return result["passed"] is True, f"passed: {str(result['passed']).lower()}, {len(result['failures'])} failures"


def meshed(status, out, err):
    return status == 0, "mesh written" if status == 0 else first_line(err)


def estimate(status, out, err):
    if status != 0:
        return False, first_line(err)
    cells = json.loads(out)["cells"]
    return cells > 0 and not (WORK / "elbow-handover").exists(), f"{cells:,} rows to compute, nothing written"


def handover(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    there, back = result["closure"], result["back"]["closure"]
    files = sorted(p.name for p in (WORK / "elbow-handover").iterdir())
    ok = (
        worst_of(there) < LIMIT
        and worst_of(back) < LIMIT
        and files == ["transfer.h5", "transfer.json", "transfer_back.h5"]
        and result["cells"]["pairs"] == result["back"]["cells"]["pairs"]
    )
    return ok, (
        f"{result['cells']['pairs']:,} overlaps, rows {there['rows']:.1e}, columns {there['columns']:.1e}, "
        f"moments {there['moments']:.1e}, back {worst_of(back):.1e}"
    )


def refused(status, out, err):
    if status == 0:
        return False, "not refused: a hand-over between two different domains was written"
    try:
        code = json.loads(err)["error"]["diagnostic"]
    except (ValueError, KeyError):
        code = "no diagnostic"
    written = (WORK / "elbow-refused").exists()
    ok = status != 0 and code == "MOT004" and not written
    return ok, f"refused with {code}, " + ("but a directory was written" if written else "nothing written")


def first_line(text):
    try:
        return json.loads(text)["error"]["message"][:110]
    except (ValueError, KeyError):
        return (text.strip().splitlines() or ["no output"])[-1][:110]


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Overlap operator check (KE1). Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    out = lambda name: str(WORK / name)
    coarse, medium, hexa = (out(f"elbow-{n}/foehncraft.vtkhdf") for n in ("coarse", "medium", "hex"))
    elbow = "test-fixtures/elbow/elbow.stl"
    if step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("kernel tests", cargo_test + ["-p", "mesh-algorithms", "--lib", "--", "overlap", "predicates"], tests(15))
        step("mesh file tests", cargo_test + ["-p", "mesh-io", "--lib", "--", "motion"], tests(5))
        step("SU2 reader tests", cargo_test + ["-p", "mesh-io", "--lib", "--", "su2"], tests(2))
        step("bundle and transfer tests", cargo_test + ["-p", "mesh-engine", "--test", "motion"], tests(17))
        step("motion unit tests", cargo_test + ["-p", "mesh-engine", "--lib", "--", "motion"], tests(6))
        step("tool registry tests", cargo_test + ["-p", "mesh-tools"], tests(7))
        step("command line tests", cargo_test + ["-p", "mesh-cli", "--test", "kofl", "--", "motion", "tools_md"], tests(3))
        step("benchmark exact / floating point",
             ["cargo", "run", "--release", "--locked", "-p", "mesh-engine", "--example", "overlap_benchmark"], benchmark)
        step("cylinder, two cross-sections",
             [KOFL, "motion", "build", "examples/gallery/motion/cylinder-alternate/cylinder-alternate.json",
              out("cylinder-alternate")], bundle)
        step("replay of that bundle", [KOFL, "motion", "check", out("cylinder-alternate")], replay)
        step("elbow mesh, coarse", [KOFL, "mesh", elbow, out("elbow-coarse"), "--level", "coarse"], meshed)
        step("elbow mesh, medium", [KOFL, "mesh", elbow, out("elbow-medium"), "--level", "medium"], meshed)
        step("estimate of the hand-over",
             [KOFL, "--check", "motion", "transfer", coarse, medium, out("elbow-handover")], estimate)
        step("elbow hand-over, there and back",
             [KOFL, "motion", "transfer", coarse, medium, out("elbow-handover"), "--back"], handover)
        step("elbow mesh, swept hexahedra", [KOFL, "mesh", elbow, out("elbow-hex"), "--mesher", "auto"], meshed)
        step("other domain is refused", [KOFL, "motion", "transfer", coarse, hexa, out("elbow-refused")], refused)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
