#!/usr/bin/env python3
"""One command that checks the epoch planner (stage KE2b: motion bundles
from an STL, meshed by kofl mesh where a mesh runs out) on this machine.

    python3 tools/checks/motion_planner.py [--quick]

It builds kofl, runs the tests of the feature, lets the planner choose the
meshes of a piston cycle in the engine cylinder of
test-fixtures/engine-chamber, replays that bundle, builds it again from the
plan its index holds, and then plans the valve cycle of the flat-valve
chamber (the benchmark of research/motion-epoch-planner.md, about 15
minutes; --quick leaves it out). It prints one line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/motion-planner-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. Needs Python 3 and cargo,
nothing else. It writes only below target/.
"""

import json
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "motion-planner-check"
KOFL = str(REPO / "target" / "release" / "kofl")
FIXTURE = REPO / "test-fixtures" / "engine-chamber"

results = []


def run(command):
    """Exit status, stdout, stderr and seconds of a command run in the repository."""
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def crash_report(since, stem):
    """The newest macOS crash report of kofl written after `since`, copied beside the logs as `stem`.ips."""
    folder = Path.home() / "Library" / "Logs" / "DiagnosticReports"
    if not folder.is_dir():
        return None
    for _ in range(20):  # the report is written a few seconds after the crash
        reports = [p for p in folder.glob("kofl*") if p.stat().st_mtime >= since - 1]
        if reports:
            newest = max(reports, key=lambda p: p.stat().st_mtime)
            kept = WORK / f"{stem}{newest.suffix}"
            shutil.copyfile(newest, kept)
            return kept
        time.sleep(1)
    return None


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    started = time.time()
    status, out, err, seconds = run(command)
    stem = f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}"
    log = WORK / f"{stem}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except Exception as problem:  # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    if status < 0:  # stopped by a signal: name it, and keep the crash report where macOS wrote one
        try:
            signal_name = signal.Signals(-status).name
        except ValueError:
            signal_name = f"signal {-status}"
        report = crash_report(started, stem)
        passed = False
        note = f"stopped by {signal_name}" + (f", crash report {report.relative_to(REPO)}" if report else ", no crash report found")
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    time_note = f"{seconds:.0f} s" if seconds < 120 else f"{seconds / 60:.1f} min"
    print(f"{mark}  {name:<34} {note}  [{time_note}]{tail}", flush=True)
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


def planned(least, keep=None):
    """A bundle from an STL: at least `least` epochs, every event closed,
    plan.json in the work directory; `keep` gets the result."""

    def judge(status, out, err):
        if status != 0:
            return False, first_line(err)
        result = json.loads(out)
        plan = result["plan"]
        epochs = plan["epochs"]
        worst = max(max(float(v) for v in e["closure"].values()) for e in result["events"])
        plan_file = REPO / result["plan_file"] if not Path(result["plan_file"]).is_absolute() else Path(result["plan_file"])
        ok = result["case"] == "stl" and len(epochs) >= least and worst < 1e-10 and plan_file.is_file()
        if keep is not None:
            keep.update(result)
        cells = [e["cells"] for e in epochs]
        return ok, (
            f"{len(epochs)} epochs from {plan['meshes_built']} meshes ({plan['placement']}), "
            f"{min(cells):,} to {max(cells):,} cells, worst closure {worst:.1e} (limit 1e-10)"
        )

    return judge


def same_plan(first):
    """The bundle built again from the plan in the index: the same epochs,
    one mesh per epoch."""

    def judge(status, out, err):
        if status != 0:
            return False, first_line(err)
        result = json.loads(out)
        again = [(e["rest"], e["start"], e["end"]) for e in result["plan"]["epochs"]]
        before = [(e["rest"], e["start"], e["end"]) for e in first["plan"]["epochs"]]
        built_now = result["plan"]["meshes_built"]
        ok = again == before and built_now == len(again)
        return ok, f"{len(again)} epochs, {built_now} meshes built, same angles as the search: {str(again == before).lower()}"

    return judge


def replay(status, out, err):
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    return result["passed"] is True, f"passed: {str(result['passed']).lower()}, {len(result['failures'])} failures"


def main():
    quick = "--quick" in sys.argv[1:]
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    length = "a minute" if quick else "about 15 minutes"
    print(f"Epoch planner check (KE2b). Logs: {WORK.relative_to(REPO)}/. {length.capitalize()} after the build and the tests.\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    coarse = WORK / "coarse.json"
    coarse.write_text(json.dumps({"size": {"max": 0.01}, "advanced": {"feature_angle": 2}}))
    piston = WORK / "piston.json"
    piston.write_text(json.dumps({
        "case": "stl",
        "geometry": str(FIXTURE / "cylinder.stl"),
        "settings": str(coarse),
        "rest": 180,
        "sliding_patches": ["liner"],
        "bodies": [{"name": "piston", "patches": ["piston"],
                    "axis": [-1, 0, 0], "motion": {"kind": "crank_slider", "stroke": 0.03, "rod": 0.1}}],
        "limits": {"min_volume_ratio": 0.5},
        "plan": {"step": 10},
    }, indent=2))
    valve = WORK / "valve.json"
    valve.write_text(json.dumps({
        "case": "stl",
        "geometry": str(FIXTURE / "flat.stl"),
        "settings": str(FIXTURE / "settings.json"),
        "rest": 0,
        "bodies": [{"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
                    "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": 0.006, "phase": 0}}],
        "plan": {"step": 2},
    }, indent=2))
    first = {}
    if step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("planner tests", cargo_test + ["-p", "mesh-engine", "--test", "motion_plan"], tests(5))
        step("all bundle tests", cargo_test + ["-p", "mesh-engine", "--test", "motion"], tests(15))
        step("motion unit tests", cargo_test + ["-p", "mesh-engine", "--lib", "--", "motion"], tests(7))
        step("overlap, predicate and transfer file tests",
             cargo_test + ["-p", "mesh-algorithms", "-p", "mesh-io", "--lib", "--", "overlap", "motion", "predicates"],
             tests(23))
        step("tool registry tests", cargo_test + ["-p", "mesh-tools"], tests(7))
        step("command line tests", cargo_test + ["-p", "mesh-cli", "--test", "kofl", "--", "motion", "tools_md"],
             tests(5))
        cylinder = str(WORK / "piston")
        if step("plan of a piston cycle", [KOFL, "motion", "build", str(piston), cylinder], planned(3, first)):
            step("replay of the piston bundle", [KOFL, "motion", "check", cylinder], replay)
            again = WORK / "piston-again.json"
            index = json.loads((WORK / "piston" / "motion.json").read_text())
            again.write_text(json.dumps(index["generator"]["config"], indent=2))
            step("the same plan from the index",
                 [KOFL, "motion", "build", str(again), str(WORK / "piston-again")], same_plan(first))
        if not quick:
            bundle = str(WORK / "valve")
            if step("plan of the flat valve cycle", [KOFL, "motion", "build", str(valve), bundle], planned(3)):
                step("replay of the valve bundle", [KOFL, "motion", "check", bundle], replay)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
