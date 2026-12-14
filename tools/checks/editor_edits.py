#!/usr/bin/env python3
"""One command that checks the blocking editor's edits in the shared crate
(BS-38): the gate that warns instead of refusing, and the weld of vertices.

    python3 tools/checks/editor_edits.py

MurmelCraft's blocking editor calls the edits of `mesh-blocking` with the
gate `Gate::Sound`: a topology must be sound (format, recipes, indices,
finite points), not pass the whole check, so the editor's live check warns
and takes no edit back. `kofl`'s tools keep the whole check. The edit
`WeldVertices` (tool `block.weld_vertices`) joins blocks at a face.

The script checks the format, the crate layers, the status page and
clippy; that the shared crate builds alone; the two new crate tests, all
tests of the shared crate, the block tests of mesh-engine and the block
tools through `kofl` (with the weld and tools.md); then one chain through
`kofl` itself: two unit cubes written side by side are welded at a face,
the result is listed, meshed and its report read (no tangled cell, the
smoothing settled, both cubes' cells), and three welds are refused with no
file written. It prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/editor-edits-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. Needs Python 3 and cargo.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "editor-edits-check"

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


def two_cubes():
    """Two unit cubes side by side, each with its own eight corners, on the patch `walls`."""
    def cube(x0):
        return [[x0, 0.0, 0.0], [x0 + 1, 0.0, 0.0], [x0 + 1, 1.0, 0.0], [x0, 1.0, 0.0],
                [x0, 0.0, 1.0], [x0 + 1, 0.0, 1.0], [x0 + 1, 1.0, 1.0], [x0, 1.0, 1.0]]

    def faces(o):
        return [[o, o + 3, o + 2, o + 1], [o + 4, o + 5, o + 6, o + 7], [o, o + 1, o + 5, o + 4],
                [o + 1, o + 2, o + 6, o + 5], [o + 2, o + 3, o + 7, o + 6], [o + 3, o, o + 4, o + 7]]

    topo = {"format": "koflcraft.block-topology", "format_version": "1.0",
            "vertices": cube(0.0) + cube(1.0),
            "blocks": [{"vertices": list(range(8)), "cells": [4, 4, 4]},
                       {"vertices": list(range(8, 16)), "cells": [4, 4, 4]}],
            "patches": [{"name": "walls", "role": "wall", "faces": faces(0) + faces(8)}]}
    (WORK / "two.json").write_text(json.dumps(topo))


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Editor edits check. Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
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
    step("the editor's gate and the weld (crate tests)",
         test + ["-p", "mesh-blocking", "--lib", "--", "the_editor_gate", "a_weld_joins"], tests(2))
    step("all tests of the shared crate", test + ["-p", "mesh-blocking", "--lib"], tests(35))
    step("block tests of mesh-engine", test + crates + ["--lib", "--", "block::tests"], tests(15))
    step("block tools, the weld and tools.md through kofl",
         test + crates + ["--test", "kofl", "--", "block", "tools_md", "welded"], tests(7))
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

    two_cubes()

    def welded(status, out, err):
        one = file("one.json")
        r = answer(out)
        good = (status == 0 and len(one["vertices"]) == 12 and len(one["patches"][0]["faces"]) == 10
                and one["blocks"][1]["vertices"] == [1, 8, 9, 2, 5, 10, 11, 6])
        return good, (f"{len(one['vertices'])} vertices (16 before), {len(one['patches'][0]['faces'])} wall faces "
                      f"(12 before), removed {r['change']['vertices']}")

    call("kofl block.weld_vertices, two cubes at a face", "block.weld_vertices",
         {"topology": "two.json", "output": "one.json", "pairs": [[8, 1], [11, 2], [12, 5], [15, 6]]}, welded)

    def checked(status, out, err):
        c = answer(out)["check"]
        good = status == 0 and c["shared_block_faces"] == 1 and c["cells"] == 128
        return good, (f"{c['blocks']} blocks, {c['cells']} cells, {c['shared_block_faces']} shared face, "
                      f"boundary faces {c['boundary_block_faces']}")

    call("kofl block.check of the welded file", "block.check", {"topology": "one.json"}, checked)

    def meshed(status, out, err):
        r = json.loads((WORK / "mesh" / "report.json").read_text())
        s = r["summary"]
        good = (status == 0 and r["cells"] == 128 and s["inverted_faces"] == 0 and s["tangled_cells"] == 0
                and r["min_scaled_jacobian"] > 0.99)
        settled = r.get("smoothing", {}).get("converged", "no smoothing")
        return good, (f"{r['cells']} cells, {s['tangled_cells']} tangled, {s['inverted_faces']} inverted faces, "
                      f"smoothing settled: {settled}, min scaled J {r['min_scaled_jacobian']:.4f}")

    step("kofl mesh of the welded file", [kofl, "mesh", "one.json", "mesh"], meshed, cwd=WORK)
    call("kofl refuses a weld that collapses a block", "block.weld_vertices",
         {"topology": "two.json", "output": "never.json", "pairs": [[0, 1]]}, refused("on one point"))
    call("kofl refuses a vertex welded twice", "block.weld_vertices",
         {"topology": "two.json", "output": "never.json", "pairs": [[8, 1], [8, 2]]}, refused("welded twice"))
    call("kofl refuses a vertex welded and welded onto", "block.weld_vertices",
         {"topology": "two.json", "output": "never.json", "pairs": [[8, 1], [1, 2]]},
         refused("welded and welded onto"))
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
