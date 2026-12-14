#!/usr/bin/env python3
"""One command that checks how MurmelCraft's blocking editor builds blocks
through the shared crate (BS-40).

    python3 tools/checks/blocking_build_edits.py

The module `mesh_blocking::build` turns the editor's four ways of building
into edits: a block from eight corners, a face pulled off the wall, a
section swept along its duct, outside faces extruded; a chain split at its
nearest cell border; blocks removed (the editor may remove the last one).
New blocks take their counts from their neighbours and their outside faces
are sorted: faces on a wall go to the patch named as the surface, the rest
to `open`. The edit `SetFaces` (tool `block.set_faces`) moves boundary
faces between patches and surfaces.

The script checks the format, the crate layers, the status page and
clippy; that the shared crate builds alone; the eight build tests, all
tests of the shared crate, the block tests of mesh-engine (with a pipe
built the editor's ways and gridded) and the block tools through `kofl`
(with block.set_faces and tools.md); then one chain through `kofl` itself:
a unit cube's top face is put on a new patch, the result is checked and
meshed and its report read (no tangled cell, the smoothing settled), and
three wrong requests are refused with no file written. It prints one line
per step: PASS or FAIL and the numbers that matter. The whole output of a
step is kept in target/blocking-build-check/NN-step.log. The last line says
whether every step passed; the exit status is 0 only then. Needs Python 3
and cargo.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "blocking-build-check"

results = []


def step(name, command, judge, cwd=REPO):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True)
    seconds = time.time() - start
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n")
    try:
        passed, note = judge(done.returncode, done.stdout, done.stderr)
    except Exception as problem:  # unexpected output is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append((name, passed, log))
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<44} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def clean(word):
    def judge(status, out, err):
        return status == 0, word if status == 0 else "failed"

    return judge


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def layering(status, out, err):
    ok = status == 0 and "1 shared crate reaches only what is listed" in out
    return ok, out.strip().removeprefix("layering: ") if status == 0 else "failed"


def answer(out):
    return json.loads(out)["result"]


def file(name):
    return json.loads((WORK / name).read_text())


def cube():
    """A unit cube on the patch `walls`, and two cubes welded at a face."""
    one = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
           [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]]
    faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    topo = {"format": "koflcraft.block-topology", "format_version": "1.0", "vertices": one,
            "blocks": [{"vertices": list(range(8)), "cells": [4, 4, 4]}],
            "patches": [{"name": "walls", "role": "wall", "faces": faces}]}
    (WORK / "cube.json").write_text(json.dumps(topo))
    two = {"format": "koflcraft.block-topology", "format_version": "1.0",
           "vertices": one + [[2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [2.0, 0.0, 1.0], [2.0, 1.0, 1.0]],
           "blocks": [{"vertices": list(range(8)), "cells": [4, 4, 4]},
                      {"vertices": [1, 8, 9, 2, 5, 10, 11, 6], "cells": [4, 4, 4]}],
           "patches": [{"name": "walls", "role": "wall",
                        "faces": [f for f in faces if f != [1, 2, 6, 5]]
                        + [[1, 2, 9, 8], [5, 10, 11, 6], [1, 8, 10, 5], [8, 9, 11, 10], [9, 2, 6, 11]]}]}
    (WORK / "two.json").write_text(json.dumps(two))


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Blocking build check. Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
    step("format", ["cargo", "fmt", "--all", "--check"], clean("as rustfmt writes it"))
    step("layers and what the shared crate reaches", ["cargo", "xtask", "layering"], layering)
    step("status page", ["cargo", "xtask", "status", "--check"], clean("up to date"))
    step("clippy, warnings are errors",
         ["cargo", "clippy", "--workspace", "--all-targets", "--locked", "--", "-D", "warnings"], clean("clean"))
    step("the shared crate builds alone",
         ["cargo", "build", "--release", "--locked", "-p", "mesh-blocking"], clean("built"))
    test = ["cargo", "test", "--release", "--locked"]
    crates = ["-p", "mesh-blocking", "-p", "mesh-engine", "-p", "mesh-tools", "-p", "mesh-cli"]
    if not (step("build tests", test + crates + ["--lib", "--test", "kofl", "--no-run"], clean("built"))
            and step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], clean("built"))):
        return finish()
    step("building blocks (crate tests of build)", test + ["-p", "mesh-blocking", "--lib", "--", "build::"], tests(8))
    step("all tests of the shared crate", test + ["-p", "mesh-blocking", "--lib"], tests(43))
    step("block tests of mesh-engine, a built pipe gridded", test + crates + ["--lib", "--", "block::tests"], tests(16))
    step("block tools, set_faces and tools.md through kofl",
         test + crates + ["--test", "kofl", "--", "block", "tools_md", "welded", "new_patch"], tests(8))
    kofl = str(REPO / "target" / "release" / "kofl")

    def call(name, tool, request, judge):
        path = WORK / (re.sub("[^a-z0-9]+", "-", name.lower()).strip("-") + ".json")
        path.write_text(json.dumps(request))
        return step(name, [kofl, "call", tool, "--input", str(path)], judge, cwd=WORK)

    def refused(words):
        def judge(status, out, err):
            m = json.loads(out)["diagnostics"][0]["message"]
            return status != 0 and words in m and not (WORK / "never.json").exists(), "refused: " + m[:110]

        return judge

    cube()

    def moved(status, out, err):
        top = file("top.json")
        names = [p["name"] for p in top["patches"]]
        good = (status == 0 and names == ["walls", "inlet"] and len(top["patches"][0]["faces"]) == 5
                and top["patches"][1]["faces"] == [[4, 5, 6, 7]] and top["patches"][1]["role"] == "inlet")
        return good, f"patches {names}, faces {[len(p['faces']) for p in top['patches']]}, inlet {top['patches'][1]['faces']}"

    call("kofl block.set_faces, the top face to a new patch", "block.set_faces",
         {"topology": "cube.json", "output": "top.json", "faces": [[7, 6, 5, 4]], "patch": "inlet", "role": "inlet"},
         moved)

    def checked(status, out, err):
        c = answer(out)["check"]
        good = status == 0 and c["cells"] == 64 and c["boundary_block_faces"] == {"walls": 5, "inlet": 1}
        return good, f"{c['blocks']} block, {c['cells']} cells, boundary faces {c['boundary_block_faces']}"

    call("kofl block.check of the result", "block.check", {"topology": "top.json"}, checked)

    def meshed(status, out, err):
        r = json.loads((WORK / "mesh" / "report.json").read_text())
        s = r["summary"]
        good = (status == 0 and r["cells"] == 64 and s["inverted_faces"] == 0 and s["tangled_cells"] == 0
                and r["min_scaled_jacobian"] > 0.99)
        settled = r.get("smoothing", {}).get("converged", "no smoothing")
        return good, (f"{r['cells']} cells, {s['tangled_cells']} tangled, {s['inverted_faces']} inverted faces, "
                      f"smoothing settled: {settled}, min scaled J {r['min_scaled_jacobian']:.4f}")

    step("kofl mesh of the result", [kofl, "mesh", "top.json", "mesh"], meshed, cwd=WORK)
    call("kofl refuses a face of no block", "block.set_faces",
         {"topology": "cube.json", "output": "never.json", "faces": [[0, 1, 2, 4]], "patch": "inlet"},
         refused("no face of a block"))
    call("kofl refuses a face two blocks share", "block.set_faces",
         {"topology": "two.json", "output": "never.json", "faces": [[1, 2, 6, 5]], "patch": "inlet"},
         refused("shared by two blocks"))
    call("kofl refuses an unknown surface", "block.set_faces",
         {"topology": "cube.json", "output": "never.json", "faces": [[4, 5, 6, 7]], "patch": "inlet",
          "surface": "nowhere"}, refused("no surface"))
    finish()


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
