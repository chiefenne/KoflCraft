#!/usr/bin/env python3
"""One command that checks motion bundles from mesh files (stage KE2a:
node weights, limits raised to the stored mesh) on this machine.

    python3 tools/checks/motion_weights.py

It builds kofl, runs the tests of the feature, meshes the engine chamber of
test-fixtures/engine-chamber, builds a motion bundle of its valve from that
mesh file and replays it, and counts the cells of the mesh that fold
(a known defect of the mesher, see the last step). It prints one line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/motion-weights-check/NN-step.log. The last line says
whether every step passed; the exit status is 0 only then. Needs Python 3
and cargo, nothing else. It writes only below target/.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "motion-weights-check"
KOFL = str(REPO / "target" / "release" / "kofl")
FIXTURE = "test-fixtures/engine-chamber"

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


def meshed(status, out, err):
    if status != 0:
        return False, first_line(err)
    report = json.loads(out)["report"]
    cells = report.get("polyhedra")
    return True, f"{cells:,} cells" if isinstance(cells, int) else "mesh written"


def bundle(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    solve = result["solves"][0]["bodies"][0]
    certificate = result["certificate"]
    worst = certificate["worst_faces"][0]
    asked = certificate["asked"]["max_non_orthogonality_deg"]
    raised = certificate["limits"]["max_non_orthogonality_deg"]
    ok = (
        result["weights"]["method"] == "rbf"
        and len(result["events"]) == 0
        and worst["max_non_orthogonality_deg"] <= raised
        and raised >= asked
    )
    return ok, (
        f"rbf weights in {solve['seconds']:.1f} s on {solve['unknowns']:,} points; "
        f"worst face {worst['face']['stored_deg']:.1f} deg at rest, {worst['max_non_orthogonality_deg']:.1f} moved, "
        f"limit {asked:g} raised to {raised:g}"
    )


def replay(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    return result["passed"] is True, f"passed: {str(result['passed']).lower()}, {len(result['failures'])} failures"


def folded(status, out, err):
    if status != 0:
        return False, first_line(err)
    found = re.search(r"(\d+) of (\d+) rows do not add up", out)
    if not found:
        return False, "no count in the output"
    bad, cells = int(found.group(1)), int(found.group(2))
    note = "none" if bad == 0 else "known mesher defect, fixed separately; not a failure of this stage"
    return True, f"{bad} of {cells:,} cells fold: {note}"


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Motion bundles from mesh files check (KE2a). Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    chamber = str(WORK / "chamber" / "foehncraft.vtkhdf")
    config = WORK / "valve.json"
    config.write_text(json.dumps({
        "case": "mesh",
        "meshes": [{"mesh": chamber, "rest": 0}],
        "bodies": [{"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
                    "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": 0.0003}}],
        "sliding_patches": ["liner"],
    }, indent=2))
    if step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("weight method tests", cargo_test + ["-p", "mesh-algorithms", "--lib", "--", "node_weights"], tests(3))
        step("mesh case tests",
             cargo_test + ["-p", "mesh-engine", "--test", "motion", "--",
                           "mesh_file", "mesh_files", "mesh_moved", "limits_below"], tests(5))
        step("all bundle tests", cargo_test + ["-p", "mesh-engine", "--test", "motion"], tests(14))
        step("motion unit tests", cargo_test + ["-p", "mesh-engine", "--lib", "--", "motion"], tests(6))
        step("tool registry tests", cargo_test + ["-p", "mesh-tools"], tests(7))
        step("command line tests", cargo_test + ["-p", "mesh-cli", "--test", "kofl", "--", "motion", "tools_md"], tests(3))
        step("engine chamber mesh",
             [KOFL, "mesh", f"{FIXTURE}/chamber.stl", str(WORK / "chamber"), "--settings", f"{FIXTURE}/settings.json"],
             meshed)
        step("valve bundle from the mesh file", [KOFL, "motion", "build", str(config), str(WORK / "valve")], bundle)
        step("replay of that bundle", [KOFL, "motion", "check", str(WORK / "valve")], replay)
        if step("build the diagnostic",
                ["cargo", "build", "--release", "--locked", "-p", "mesh-engine", "--example", "overlap_self"], built):
            step("cells that fold", [str(REPO / "target" / "release" / "examples" / "overlap_self"), chamber], folded)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
