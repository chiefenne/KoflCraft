#!/usr/bin/env python3
"""One command that checks the meshing of walls of surfaces of revolution
(CORE-10: tie flips in the wall recovery, flat wall tetrahedra) on this
machine.

    python3 tools/checks/seat_chamber.py

It builds kofl, runs the tests of the change, meshes the engine chamber
with the 45 degree seat (test-fixtures/engine-chamber) at 31 valve lifts
from 2 to 8 mm and the flat valve of the epoch planner with the coarser
size, builds the motion bundles of stage KE2a from chamber meshes (one mesh;
two meshes handed over at lift 8 and 7.6 mm, and at 2.6 and 2.2 mm, where
the move tangles cells), and meshes the elbow and the furnace, which must
not change. It prints one line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/seat-chamber-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. Needs Python 3 and cargo,
nothing else. It writes only below target/.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "seat-chamber-check"
KOFL = str(REPO / "target" / "release" / "kofl")
FIXTURE = REPO / "test-fixtures" / "engine-chamber"
# valve lifts in mm: a 0.25 mm grid and the lifts that failed on main
LIFTS = ["2.0", "2.25", "2.5", "2.75", "3.0", "3.25", "3.5", "3.75", "3.9", "4.0", "4.1", "4.25", "4.5",
         "4.75", "5.0", "5.25", "5.5", "5.75", "5.8", "6.0", "6.1", "6.2", "6.3", "6.4", "6.5", "6.75",
         "7.0", "7.25", "7.5", "7.75", "8.0"]

results = []


def run(command, cwd=REPO):
    """Exit status, stdout, stderr and seconds of a command."""
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def log_path(name):
    number = len(results) + 1
    return WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"


def report(name, passed, note, seconds, log):
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{mark}  {name:<38} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def step(name, command, judge, cwd=REPO):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    print(f"  ...  {name}", end="\r", flush=True)
    log = log_path(name)
    status, out, err, seconds = run(command, cwd)
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except Exception as problem:  # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    return report(name, passed, note, seconds, log)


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


def summary(folder):
    return json.loads((folder / "mesh-evidence.json").read_text())["summary"]


def build_report(out):
    """The scaffold numbers of a `kofl mesh` report (recovery points and flips)."""
    build = json.loads(out)["report"]["scaffold"]["build"]
    return build["recovery_points"], build["recovery_flips"]


def meshed(folder, low=None, high=None):
    """A mesh was written with no tangled cell, and its size is in the band when one is given."""

    def judge(status, out, err):
        if status != 0:
            return False, first_line(err)
        s = summary(folder)
        cells, tangled = s["cells"], s["tangled_cells"]
        points, flips = build_report(out)
        in_band = low is None or low <= cells <= high
        size = "" if in_band else f" (expected {low:,} to {high:,})"
        return tangled == 0 and in_band, (
            f"{cells:,} cells{size}, {tangled} tangled, {points} recovery points, {flips} flips")

    return judge


def lift_scan():
    """Mesh the seat chamber at every lift of LIFTS, two at a time."""
    name = f"seat chamber at {len(LIFTS)} lifts, 2 to 8 mm"
    print(f"  ...  {name}", end="\r", flush=True)
    log = log_path(name)
    scan = WORK / "lifts"
    scan.mkdir()
    settings = str(FIXTURE / "settings.json")

    def one(lift):
        stl = scan / f"lift-{lift}.stl"
        status, _, err, _ = run([sys.executable, str(FIXTURE / "make_chamber.py"), str(stl),
                                 "--lift", repr(float(lift) / 1000)])
        if status != 0:
            return lift, False, f"surface not written: {first_line(err)}"
        folder = scan / f"mesh-{lift}"
        status, out, err, seconds = run([KOFL, "mesh", str(stl), str(folder), "--settings", settings])
        if status != 0:
            return lift, False, first_line(err)
        s = summary(folder)
        points, flips = build_report(out)
        return lift, s["tangled_cells"] == 0, (
            f"{s['cells']} cells, {s['tangled_cells']} tangled, min volume {s['min_volume']:.2e}, "
            f"{points} recovery points, {flips} flips, {seconds:.1f} s")

    start = time.time()
    with ThreadPoolExecutor(max_workers=2) as pool:
        done = list(pool.map(one, LIFTS))
    seconds = time.time() - start
    log.write_text("".join(f"lift {lift} mm: {'ok' if ok else 'FAILED'}: {note}\n" for lift, ok, note in done))
    failed = [lift for lift, ok, _ in done if not ok]
    cells = [int(note.split()[0]) for _, ok, note in done if ok]
    if failed:
        note = f"{len(LIFTS) - len(failed)} of {len(LIFTS)} lifts meshed; failed at {', '.join(failed)} mm"
    else:
        note = f"all {len(LIFTS)} meshed, {min(cells):,} to {max(cells):,} cells, none tangled"
    return report(name, not failed, note, seconds, log)


def bundle(status, out, err):
    """A bundle of the valve from one chamber mesh: one epoch, the worst face within the raised limit."""
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    certificate = result["certificate"]
    worst = certificate["worst_faces"][0]
    raised = certificate["limits"]["max_non_orthogonality_deg"]
    ok = len(result["events"]) == 0 and worst["max_non_orthogonality_deg"] <= raised
    return ok, (f"{len(result['events'])} events; worst face {worst['face']['stored_deg']:.1f} deg at rest, "
                f"{worst['max_non_orthogonality_deg']:.1f} moved, limit {raised:g}")


def handed_over(status, out, err):
    """A bundle from two chamber meshes: two hand-overs that add up."""
    if status != 0:
        return False, first_line(err)
    result = json.loads(out)
    events = result["events"]
    worst = max(max(float(v) for v in e["closure"].values()) for e in events)
    pairs = sum(e["cells"]["pairs"] for e in events)
    ok = len(result["epochs"]) == 2 and len(events) == 2 and worst < 1e-10
    return ok, f"{len(events)} events, {pairs:,} overlaps, worst closure {worst:.1e} (limit 1e-10)"


def written(status, out, err):
    return status == 0, "written" if status == 0 else first_line(err)


def ports(status, out, err):
    return status == 0, "inlet and outlet found" if status == 0 else first_line(err)


def pair_meshes(low, high):
    """Mesh the seat chamber at two lifts (mm) for a hand-over, in one step."""
    name = f"chamber meshes, lift {high} and {low} mm"
    print(f"  ...  {name}", end="\r", flush=True)
    log = log_path(name)
    start, notes, ok = time.time(), [], True
    for lift in (high, low):
        stl, folder = WORK / f"chamber-{lift}.stl", WORK / f"chamber-{lift}"
        status, _, err, _ = run([sys.executable, str(FIXTURE / "make_chamber.py"), str(stl),
                                 "--lift", repr(float(lift) / 1000)])
        if status == 0:
            status, out, err, _ = run([KOFL, "mesh", str(stl), str(folder), "--settings",
                                       str(FIXTURE / "settings.json")])
        if status != 0:
            ok = False
            notes.append(f"{lift} mm: {first_line(err)}")
            continue
        s = summary(folder)
        ok &= s["tangled_cells"] == 0
        notes.append(f"{s['cells']:,} and" if lift == high else f"{s['cells']:,} cells")
    log.write_text("\n".join(notes) + "\n")
    return report(name, ok, " ".join(notes), time.time() - start, log)


def two_meshes(high, low, amplitude):
    """The settings of a bundle from the chamber meshes at two lifts."""
    config = WORK / f"valve-{high}-{low}.json"
    config.write_text(json.dumps({
        "case": "mesh",
        "meshes": [{"mesh": str(WORK / f"chamber-{high}" / "foehncraft.vtkhdf"), "rest": 0},
                   {"mesh": str(WORK / f"chamber-{low}" / "foehncraft.vtkhdf"), "rest": 180}],
        "bodies": [{"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
                    "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": amplitude}}],
        "sliding_patches": ["liner"],
    }, indent=2))
    return config


def motion_configs():
    """The two bundle settings of the KE2a check (tools/checks/motion_weights.py)."""
    chamber = str(WORK / "chamber" / "foehncraft.vtkhdf")
    closer = str(WORK / "chamber-76" / "foehncraft.vtkhdf")
    body = {"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"], "axis": [1, 0, 0]}
    one = WORK / "valve.json"
    one.write_text(json.dumps({
        "case": "mesh",
        "meshes": [{"mesh": chamber, "rest": 0}],
        "bodies": [dict(body, motion={"kind": "harmonic", "amplitude": 0.0003})],
        "sliding_patches": ["liner"],
    }, indent=2))
    two = WORK / "valve-two.json"
    two.write_text(json.dumps({
        "case": "mesh",
        "meshes": [{"mesh": chamber, "rest": 0}, {"mesh": closer, "rest": 180}],
        "bodies": [dict(body, motion={"kind": "harmonic", "amplitude": 0.0004})],
        "sliding_patches": ["liner"],
    }, indent=2))
    return one, two


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Seat chamber check (CORE-10). Logs: {WORK.relative_to(REPO)}/. About eight minutes after the build.\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    if not step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        return
    step("scaffold tests", cargo_test + ["-p", "mesh-algorithms", "--lib", "--", "scaffold"], tests(6))
    step("region proposal tests", cargo_test + ["-p", "mesh-engine", "--test", "regions"], tests(7))
    step("seat chamber test, 3 lifts", cargo_test + ["-p", "mesh-engine", "--test", "seat_chamber"], tests(1))
    lift_scan()

    flat = WORK / "flat"
    flat.mkdir()
    (flat / "settings.json").write_text(json.dumps({"size": {"max": 0.005}, "advanced": {"feature_angle": 2}}))
    if step("flat valve surface, lift 6.6 mm",
            [sys.executable, str(FIXTURE / "make_chamber.py"), "flat.stl", "--flat", "--height", "0.0349",
             "--lift", "0.0066"], written, cwd=flat):
        step("flat valve, size.max 0.005",
             [KOFL, "mesh", "flat.stl", "mesh", "--settings", "settings.json"], meshed(flat / "mesh"), cwd=flat)

    one, two = motion_configs()
    if step("engine chamber mesh, lift 8 mm",
            [KOFL, "mesh", str(FIXTURE / "chamber.stl"), str(WORK / "chamber"), "--settings",
             str(FIXTURE / "settings.json")], meshed(WORK / "chamber")):
        step("valve bundle from that mesh", [KOFL, "motion", "build", str(one), str(WORK / "valve")], bundle)
        if step("chamber surface, lift 7.6 mm",
                [sys.executable, str(FIXTURE / "make_chamber.py"), str(WORK / "chamber-76.stl"),
                 "--lift", "0.0076"], written) and step(
                "engine chamber mesh, lift 7.6 mm",
                [KOFL, "mesh", str(WORK / "chamber-76.stl"), str(WORK / "chamber-76"), "--settings",
                 str(FIXTURE / "settings.json")], meshed(WORK / "chamber-76")):
            step("valve bundle from two meshes", [KOFL, "motion", "build", str(two), str(WORK / "valve-two")],
                 handed_over)

    if pair_meshes("2.2", "2.6"):
        step("valve bundle, 2.6 to 2.2 mm",
             [KOFL, "motion", "build", str(two_meshes("2.6", "2.2", 0.0004)), str(WORK / "valve-low")],
             handed_over)

    # unchanged meshes; the bands are those of the regression ladder (tests/ladder/ladder.toml), and the
    # furnace's is the same +-5 % around its count of main (16,917)
    elbow = WORK / "elbow"
    elbow.mkdir()
    shutil.copy(REPO / "test-fixtures" / "elbow" / "elbow.stl", elbow)
    (elbow / "detect.json").write_text(json.dumps({"surface": "elbow.stl", "output": "ports.json"}))
    if step("elbow: find the openings", [KOFL, "call", "patch.detect_ports", "--input", "detect.json"], ports,
            cwd=elbow):
        step("elbow, fine",
             [KOFL, "mesh", "elbow.stl", "mesh", "--patches", "ports.json", "--level", "fine"],
             meshed(elbow / "mesh", 14032, 15510), cwd=elbow)
    furnace = REPO / "test-fixtures" / "furnace"
    step("furnace, one tube",
         [KOFL, "mesh", str(furnace / "furnace.stl"), str(WORK / "furnace"), "--patches",
          str(furnace / "furnace.patches.json"), "--settings", str(furnace / "settings.json")],
         meshed(WORK / "furnace", 16071, 17763))


def finish():
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
    finish()
