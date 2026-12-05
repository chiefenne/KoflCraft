#!/usr/bin/env python3
"""One command that checks the tangle check and the mesher's fix (CORE-09)
on this machine.

    python3 tools/checks/tangled_cells.py

It builds kofl, runs the tests of the change, meshes the elbow and the
Manifold from their bare STL files and compares the tangle check with the
reference on both (the overlap of the mesh with itself), and prints one
line per step: PASS or FAIL and the numbers that matter. The whole output
of a step is kept in target/tangled-cells-check/NN-step.log. The last line
says whether every step passed; the exit status is 0 only then. Needs
Python 3 and cargo, nothing else. It writes only below target/.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "tangled-cells-check"
KOFL = str(REPO / "target" / "release" / "kofl")

results = []


def run(command, cwd):
    """Exit status, stdout, stderr and seconds of a command."""
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge, cwd=REPO):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command, cwd)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except Exception as problem:  # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{mark}  {name:<36} {note}  [{seconds:.0f} s]{tail}", flush=True)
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


def first_line(text):
    try:
        return json.loads(text)["error"]["message"][:110]
    except (ValueError, KeyError):
        return (text.strip().splitlines() or ["no output"])[-1][:110]


def ports(status, out, err):
    return status == 0, "inlet and outlet found" if status == 0 else first_line(err)


def meshed(directory, low, high):
    """A mesh was written, its evidence counts no tangled cell and its size is the known one."""

    def judge(status, out, err):
        if status != 0:
            return False, first_line(err)
        evidence = json.loads((directory / "mesh" / "mesh-evidence.json").read_text())
        summary = evidence["summary"]
        cells, tangled, inverted = summary["cells"], summary["tangled_cells"], summary["inverted_faces"]
        ok = tangled == 0 and inverted == 0 and low <= cells <= high and evidence["format_version"] == "1.2"
        size = "" if low <= cells <= high else f" (expected {low:,} to {high:,})"
        return ok, f"{cells:,} cells{size}, {tangled} tangled, {inverted} inverted faces"

    return judge


def reference(status, out, err):
    """The tangle check and the overlap of the mesh with itself name the same cells: none."""
    if status != 0:
        return False, first_line(err)
    line = next(line for line in out.splitlines() if line.startswith("result:"))
    words = line.split()
    value = {words[i]: words[i + 1] for i in range(1, len(words) - 1, 2)}
    tangled, off = int(value["tangled"]), int(value["reference"])
    ok = tangled == 0 and off == 0 and value["same"] == "yes"
    return ok, (
        f"check {tangled}, self-overlap {off} of {int(value['cells']):,} cells off; "
        f"the star-shaped rule alone names {int(value['rule']):,}"
    )


def mesh_and_compare(name, title, low, high, level):
    """Three steps on a bare STL of the fixtures: ports, mesh, the check against the reference."""
    directory = WORK / name
    directory.mkdir()
    shutil.copy(REPO / "test-fixtures" / name / f"{name}.stl", directory)
    (directory / "detect.json").write_text(json.dumps({"surface": f"{name}.stl", "output": "ports.json"}))
    if not step(f"{title}: find the openings", [KOFL, "call", "patch.detect_ports", "--input", "detect.json"],
                ports, cwd=directory):
        return
    command = [KOFL, "mesh", f"{name}.stl", "mesh", "--patches", "ports.json"] + level
    if step(f"{title}: mesh", command, meshed(directory, low, high), cwd=directory):
        step(f"{title}: check against self-overlap",
             ["cargo", "run", "--release", "--locked", "-p", "mesh-engine", "--example", "tangle_benchmark", "--",
              str(directory / "mesh" / "foehncraft.vtkhdf")], reference)


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Tangled cells check (CORE-09). Logs: {WORK.relative_to(REPO)}/. About four minutes after the build.\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    if step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("tangle check tests",
             cargo_test + ["-p", "mesh-algorithms", "--lib", "--", "tangle", "tilted_polygons"], tests(7))
        step("mesh summary tests",
             cargo_test + ["-p", "mesh-io", "--lib", "--", "a_cell_that_the_merge_tangles", "two_faces_between"],
             tests(2))
        step("refusal test",
             cargo_test + ["-p", "mesh-engine", "--lib", "--", "a_mesh_with_a_tangled_cell"], tests(1))
        step("elbow test against the overlap", cargo_test + ["-p", "mesh-engine", "--test", "tangle"], tests(1))
        step("command line tests",
             cargo_test + ["-p", "mesh-cli", "--test", "workflow", "--",
                           "median_dual_core", "nonconvex_elbow", "vtkhdf_handoff"], tests(3))
        step("estimate and tools page tests",
             cargo_test + ["-p", "mesh-cli", "--test", "kofl", "--", "estimates_match", "tools_md"], tests(2))
        # the sizes are the bands of the regression ladder (tests/ladder/ladder.toml)
        mesh_and_compare("elbow", "elbow, fine", 14032, 15510, ["--level", "fine"])
        mesh_and_compare("manifold", "Manifold, coarse", 56061, 61963, [])
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
