#!/usr/bin/env python3
"""One command that checks motion bundles from mesh files (stage KE2a:
node weights, limits raised to the stored mesh) on this machine.

    python3 tools/checks/motion_weights.py

It builds kofl, runs the tests of the feature, meshes the engine chamber of
test-fixtures/engine-chamber twice (valve lift 8 and 7.6 mm), builds a
motion bundle of the valve from one mesh file and one from both (two
hand-overs between meshes of kofl mesh), and replays them. It prints one line per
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


def meshed(folder):
    def judge(status, out, err):
        if status != 0:
            return False, first_line(err)
        cells = json.loads(out)["report"]["polyhedra"]
        tangled = json.loads((folder / "mesh-evidence.json").read_text())["summary"]["tangled_cells"]
        return tangled == 0, f"{cells:,} cells, {tangled} tangled"

    return judge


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


def handed_over(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    events = result["events"]
    worst = max(max(float(v) for v in e["closure"].values()) for e in events)
    pairs = sum(e["cells"]["pairs"] for e in events)
    ok = len(result["epochs"]) == 2 and len(events) == 2 and worst < 1e-10
    return ok, f"{len(events)} events, {pairs:,} overlaps, worst closure {worst:.1e} (limit 1e-10)"


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Motion bundles from mesh files check (KE2a). Logs: {WORK.relative_to(REPO)}/. About five minutes after the build.\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    chamber = str(WORK / "chamber" / "foehncraft.vtkhdf")
    closer = str(WORK / "chamber-76" / "foehncraft.vtkhdf")
    two = WORK / "valve-two.json"
    two.write_text(json.dumps({
        "case": "mesh",
        "meshes": [{"mesh": chamber, "rest": 0}, {"mesh": closer, "rest": 180}],
        "bodies": [{"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
                    "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": 0.0004}}],
        "sliding_patches": ["liner"],
    }, indent=2))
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
        step("engine chamber mesh, lift 8 mm",
             [KOFL, "mesh", f"{FIXTURE}/chamber.stl", str(WORK / "chamber"), "--settings", f"{FIXTURE}/settings.json"],
             meshed(WORK / "chamber"))
        step("valve bundle from the mesh file", [KOFL, "motion", "build", str(config), str(WORK / "valve")], bundle)
        step("replay of that bundle", [KOFL, "motion", "check", str(WORK / "valve")], replay)
        step("chamber surface, lift 7.6 mm",
             [sys.executable, f"{FIXTURE}/make_chamber.py", str(WORK / "chamber-76.stl"), "--lift", "0.0076"],
             lambda status, out, err: (status == 0, "written" if status == 0 else first_line(err)))
        step("engine chamber mesh, lift 7.6 mm",
             [KOFL, "mesh", str(WORK / "chamber-76.stl"), str(WORK / "chamber-76"), "--settings",
              f"{FIXTURE}/settings.json"], meshed(WORK / "chamber-76"))
        step("valve bundle from two mesh files", [KOFL, "motion", "build", str(two), str(WORK / "valve-two")],
             handed_over)
        step("replay of the two-mesh bundle", [KOFL, "motion", "check", str(WORK / "valve-two")], replay)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
