#!/usr/bin/env python3
"""One command that checks how MurmelCraft's blocking editor connects blocks
through the shared crate (BS-41).

    python3 tools/checks/blocking_connect_edits.py

The module `mesh_blocking::build` turns the editor's Connect tool into
edits: a bridge between two outside faces apart, a block in the corner
between two faces that share an edge (its far corners settle on a corner,
a line or the wall), one block in a gap whose twelve edges are all block
edges, and the weld of one face onto another as one `WeldVertices` edit.
The second face's corners go over the first's with the least twist.

The script checks the format, the crate layers, the status page and
clippy; that the shared crate builds alone; the four connect tests, all
tests of the shared crate, the block tests of mesh-engine (a pipe bridged
or welded, gridded) and the weld through `kofl` (its tool test and
tools.md); then one chain through `kofl` itself: the face of one cube is
welded onto a second cube's face with four pairs, the result is checked
and meshed and its report read (no tangled cell, the smoothing settled),
and a weld that would flatten a block is refused with no file written. It
prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/blocking-connect-check/NN-step.log.
The last line says whether every step passed; the exit status is 0 only
then. Needs Python 3 and cargo.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "blocking-connect-check"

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


def apart():
    """Two unit cubes on the patch `walls`, a unit apart along x."""
    one = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
           [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]]
    two = [[p[0] + 2.0, p[1], p[2]] for p in one]
    faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    topo = {"format": "koflcraft.block-topology", "format_version": "1.0", "vertices": one + two,
            "blocks": [{"vertices": list(range(8)), "cells": [4, 4, 4]},
                       {"vertices": list(range(8, 16)), "cells": [4, 4, 4]}],
            "patches": [{"name": "walls", "role": "wall",
                         "faces": faces + [[v + 8 for v in f] for f in faces]}]}
    (WORK / "apart.json").write_text(json.dumps(topo))


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Blocking connect check. Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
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
    step("connecting blocks (bridge, corner, gap, weld)",
         test + ["-p", "mesh-blocking", "--lib", "--", "bridged", "closed_gap", "corner_is_filled", "welded_onto"],
         tests(4))
    step("all tests of the shared crate", test + ["-p", "mesh-blocking", "--lib"], tests(56))
    step("block tests of mesh-engine, a pipe bridged or welded gridded",
         test + crates + ["--lib", "--", "block::tests"], tests(17))
    step("the weld and tools.md through kofl",
         test + crates + ["--test", "kofl", "--", "weld", "tools_md"], tests(2))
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

    apart()

    def welded(status, out, err):
        w = file("welded.json")
        walls = w["patches"][0]["faces"]
        good = status == 0 and len(w["vertices"]) == 12 and len(walls) == 10
        return good, f"{len(w['vertices'])} corners, {len(w['blocks'])} blocks, {len(walls)} wall faces"

    call("kofl block.weld_vertices, a face onto a face", "block.weld_vertices",
         {"topology": "apart.json", "output": "welded.json", "pairs": [[8, 1], [11, 2], [15, 6], [12, 5]]},
         welded)

    def checked(status, out, err):
        c = answer(out)["check"]
        good = status == 0 and c["blocks"] == 2 and c["cells"] == 128
        return good, f"{c['blocks']} blocks, {c['cells']} cells, boundary faces {c['boundary_block_faces']}"

    call("kofl block.check of the result", "block.check", {"topology": "welded.json"}, checked)

    def meshed(status, out, err):
        r = json.loads((WORK / "mesh" / "report.json").read_text())
        s = r["summary"]
        good = (status == 0 and r["cells"] == 128 and s["inverted_faces"] == 0 and s["tangled_cells"] == 0
                and r["min_scaled_jacobian"] > 0.5)
        settled = r.get("smoothing", {}).get("converged", "no smoothing")
        return good, (f"{r['cells']} cells, {s['tangled_cells']} tangled, {s['inverted_faces']} inverted faces, "
                      f"smoothing settled: {settled}, min scaled J {r['min_scaled_jacobian']:.4f}")

    step("kofl mesh of the result", [kofl, "mesh", "welded.json", "mesh"], meshed, cwd=WORK)
    call("kofl refuses a weld that flattens a block", "block.weld_vertices",
         {"topology": "apart.json", "output": "never.json", "pairs": [[1, 0]]},
         refused("on one point"))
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
