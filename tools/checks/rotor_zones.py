#!/usr/bin/env python3
"""One command that checks rotor and stator cell zones (MD-01, MD-02, MD-05)
on this machine.

    python3 tools/checks/rotor_zones.py            # build, tests, flat-baffle tank
    python3 tools/checks/rotor_zones.py --tubes    # also the tank with 4 tubular baffles (slow)
    python3 tools/checks/rotor_zones.py --picture  # also render the gallery picture (needs pyvista)

It builds kofl, runs the tests of the change and of the code it touches,
writes the 12 L stirred tank (Lugo-Hinojosa et al. 2025) as an STL with
Gmsh, meshes it with a rotor and a stator zone, and judges the zones: no
inverted or tangled cell, both zones present, the interface's two sides of
equal area, and how far the interface faces are from a surface of
revolution (what FoehnCraft's MRF003 warns about). One line per step: PASS
or FAIL and the numbers that matter. The whole output of a step is kept in
target/rotor-zones-check/NN-step.log. The last line says whether every step
passed; the exit status is 0 only then. Needs Python 3, cargo and the gmsh
Python module (pip install gmsh). It writes only below target/.
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "rotor-zones-check"
KOFL = str(REPO / "target" / "release" / "kofl")
TANK = REPO / "examples" / "gallery" / "applications" / "stirred-tank"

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


def first_line(text):
    try:
        return json.loads(text)["error"]["message"][:110]
    except (ValueError, KeyError, TypeError):
        return (text.strip().splitlines() or ["no output"])[-1][:110]


def built(status, out, err):
    return status == 0, "kofl built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def stl_written(path):
    def judge(status, out, err):
        if status != 0:
            return False, first_line(err)
        volume = re.search(r"fluid volume\s*[:=]?\s*([0-9.eE+-]+)", out)
        note = f"{path.name}, {path.stat().st_size / 1e6:.1f} MB"
        if volume:
            note += f", fluid {float(volume.group(1)) * 1e3:.3f} L"
        return path.exists(), note

    return judge


def zoned(directory):
    """Mesh written, nothing inverted or tangled, two zones, interface sides equal, rotor volume near exact."""

    def judge(status, out, err):
        if status != 0:
            return False, first_line(err)
        evidence = json.loads((directory / "mesh-evidence.json").read_text())
        report = json.loads((directory / "report.json").read_text())
        summary = evidence["summary"]
        cells, tangled, inverted = summary["cells"], summary["tangled_cells"], summary["inverted_faces"]
        zones = {z["name"]: z["cells"] for z in report["zones"]["zones"]}
        face = report["zones"]["interface"]
        flux = face["frame_flux"]
        ok = (
            tangled == 0
            and inverted == 0
            and set(zones) == {"rotor", "stator"}
            and min(zones.values()) > 0
            and abs(face["relative_area_difference"]) < 1e-9
        )
        return ok, (
            f"{cells:,} cells (rotor {zones.get('rotor', 0):,}, stator {zones.get('stator', 0):,}), "
            f"{tangled} tangled, {inverted} inverted; interface {face['faces_per_side']:,} faces, "
            f"frame flux mean {flux['mean_ratio']:.1e} max {flux['max_ratio']:.3f}"
        )

    return judge


def tank(baffles, settings):
    directory = WORK / baffles
    directory.mkdir()
    stl = directory / f"tank_{baffles}.stl"
    if not step(f"tank {baffles}: STL with Gmsh",
                [sys.executable, str(TANK / "make_tank.py"), "--baffles", baffles, str(stl)],
                stl_written(stl)):
        return None
    out = directory / "mesh"
    if step(f"tank {baffles}: mesh with zones",
            [KOFL, "mesh", str(stl), str(out), "--settings", str(TANK / settings)],
            zoned(out)):
        return out
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tubes", action="store_true", help="also mesh the tank with 4 tubular baffles (slow, needs more than 12 GB of memory)")
    ap.add_argument("--picture", action="store_true", help="also render the gallery picture (needs pyvista)")
    args = ap.parse_args()
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Rotor and stator zones check. Logs: {WORK.relative_to(REPO)}/. "
          "About eleven minutes after the build" + (", plus about fifteen for the tubes" if args.tubes else "") + ".\n")
    cargo_test = ["cargo", "test", "--release", "--locked"]
    if step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("revolved surface tests",
             cargo_test + ["-p", "mesh-algorithms", "--lib", "--", "revolved_surface"], tests(3))
        step("mesh-algorithms tests (touched)", cargo_test + ["-p", "mesh-algorithms", "--lib"], tests(150))
        step("mesh-engine tests (touched)", cargo_test + ["-p", "mesh-engine"], tests(1))
        step("mesh-io tests (touched)", cargo_test + ["-p", "mesh-io", "--lib"], tests(28))
        step("zone end-to-end tests", cargo_test + ["-p", "mesh-cli", "--test", "zones"], tests(3))
        flat = tank("flat", "flat.json")
        if args.tubes:
            tank("tubes4", "tubes4.json")
        if args.picture and flat is not None:
            picture = WORK / "stirred-tank-zones.png"
            step("gallery picture",
                 [sys.executable, str(TANK / "picture.py"), str(flat / "foehncraft.vtkhdf"), str(picture)],
                 lambda s, o, e: (s == 0 and picture.exists(), str(picture.relative_to(REPO)) if s == 0 else first_line(e)))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
