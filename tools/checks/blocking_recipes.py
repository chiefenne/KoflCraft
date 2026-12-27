#!/usr/bin/env python3
"""One command that checks format 1.3 of the block topology file (BS-42,
stage K2 of MurmelCraft's blocking editor) on this machine.

    python3 tools/checks/blocking_recipes.py

Format 1.3 adds, each optional, the recipes of the blocking editor: the
tie of each corner, the way and the must-pass points of each edge, and
block names. The script checks the format, the crate layers, the status
page and clippy; that the shared crate builds alone; the tests of the
recipes, of the whole shared crate, the block tests of mesh-engine and the
block tools through `kofl`; then one chain through `kofl` itself: a pipe
from its template with its wall on an STL, a corner tied, an edge given a
way with a must-pass point, a block named, `block.list` read, the mesh of
the 1.3 file compared byte for byte with the mesh of the 1.0 file and its
report read, everything cleared again and the file compared with the 1.0
file byte for byte, and three refusals. It prints one line per step:
PASS or FAIL and the numbers that matter. The whole output of a step is
kept in target/blocking-file-1-1-check/NN-step.log. The last line says
whether every step passed; the exit status is 0 only then. Needs Python 3
and cargo.
"""

import json
import math
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "blocking-file-1-1-check"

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


def pipe_stl():
    """The pipe wall (radius 0.05, length 0.2) as 64 x 8 facets in the solid `wall`."""
    r, l, around, along = 0.05, 0.2, 64, 8

    def p(i, j):
        a = math.tau * (i % around) / around
        return (l * j / along, r * math.cos(a), r * math.sin(a))

    lines = ["solid wall"]
    for j in range(along):
        for i in range(around):
            for t in ((p(i, j), p(i + 1, j), p(i + 1, j + 1)), (p(i, j), p(i + 1, j + 1), p(i, j + 1))):
                lines += ["facet normal 0 0 0", "outer loop"]
                lines += [f"vertex {x!r} {y!r} {z!r}" for x, y, z in t]
                lines += ["endloop", "endfacet"]
    lines.append("endsolid wall")
    (WORK / "pipe.stl").write_text("\n".join(lines) + "\n")


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Blocking recipes check. Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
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
    step("tests of the recipes (format 1.3)", test + crates + ["--lib", "--", "recipe::tests"], tests(7))
    step("all tests of the shared crate", test + ["-p", "mesh-blocking", "--lib"], tests(33))
    step("block tests of mesh-engine", test + crates + ["--lib", "--", "block::tests"], tests(15))
    step("block tools and tools.md through kofl",
         test + crates + ["--test", "kofl", "--", "block", "tools_md"], tests(6))
    kofl = str(REPO / "target" / "release" / "kofl")

    def call(name, tool, request, judge):
        path = WORK / (re.sub("[^a-z0-9]+", "-", name.lower()).strip("-") + ".json")
        path.write_text(json.dumps(request))
        return step(name, [kofl, "call", tool, "--input", str(path)], judge, cwd=WORK)

    def ok(note):
        def judge(status, out, err):
            return status == 0, note(answer(out)) if status == 0 else "refused: " + out.strip()[:200]

        return judge

    def refused(words):
        def judge(status, out, err):
            m = json.loads(out)["diagnostics"][0]["message"]
            return status != 0 and words in m and not (WORK / "never.json").exists(), "refused: " + m[:110]

        return judge

    pipe_stl()
    call("kofl block.template, a pipe", "block.template",
         {"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.2, "core_cells": 4,
                     "radial_cells": 3, "axial_cells": 6}, "output": "cyl.json"},
         ok(lambda r: f"{r['check']['blocks']} blocks, {r['check']['cells']} cells"))
    wall = file("cyl.json")["surfaces"][0]["name"]
    call("kofl block.set_surface, wall on the STL", "block.set_surface",
         {"topology": "cyl.json", "output": "plain.json", "name": wall,
          "shape": {"kind": "stl", "file": "pipe.stl", "patches": ["wall"]}, "patch": "walls"},
         ok(lambda r: f"file {file('plain.json')['format_version']}, {len(file('plain.json')['surfaces'][0]['faces'])} wall faces"))
    face = file("plain.json")["surfaces"][0]["faces"][0]
    a, b = face[0], face[1]
    call("kofl block.set_tie, a corner on the wall", "block.set_tie",
         {"topology": "plain.json", "output": "r1.json", "vertex": a, "tie": {"on": "wall", "surface": wall}},
         ok(lambda r: f"file {file('r1.json')['format_version']}, vertex {a} tied"))
    call("kofl block.set_edge_way, the other way round", "block.set_edge_way",
         {"topology": "r1.json", "output": "r2.json", "edge": [b, a], "way": {"kind": "shortest", "surface": wall},
          "must_pass": [[0.1, 0.0, 0.05], [0.05, 0.0, 0.05]]},
         ok(lambda r: f"edge {b}–{a}, {len(r['change']['edges'])} edge changed"))
    call("kofl block.set_block_name", "block.set_block_name",
         {"topology": "r2.json", "output": "r3.json", "block": 0, "name": "core"},
         ok(lambda r: "block 0 is `core`"))

    def stored(status, out, err):
        listed = answer(out)
        tie = listed["ties"][0]
        edge = next(e for e in listed["edges"] if "way" in e)
        # stored in the file's edge direction: the must-pass order turns with it
        first = [0.05, 0.0, 0.05] if edge["vertices"] == [a, b] else [0.1, 0.0, 0.05]
        good = (status == 0 and file("r3.json")["format_version"] == "1.3" and tie["vertex"] == a
                and tie["on"] == "wall" and edge["way"]["kind"] == "shortest" and edge["must_pass"][0] == first
                and listed["blocks"][0]["name"] == "core")
        return good, (f"file 1.3: tie {tie['on']} on vertex {tie['vertex']}, edge {edge['vertices']} "
                      f"{edge['way']['kind']} with {len(edge['must_pass'])} points, block 0 `{listed['blocks'][0]['name']}`")

    call("kofl block.list shows the recipes", "block.list", {"topology": "r3.json"}, stored)
    step("kofl mesh of the 1.0 file", [kofl, "mesh", "plain.json", "mesh0"], clean("meshed"), cwd=WORK)

    def same_mesh(status, out, err):
        r0 = json.loads((WORK / "mesh0" / "report.json").read_text())
        r1 = json.loads((WORK / "mesh1" / "report.json").read_text())
        same = (WORK / "mesh0" / "foehncraft.vtkhdf").read_bytes() == (WORK / "mesh1" / "foehncraft.vtkhdf").read_bytes()
        s = r1["summary"]
        good = (status == 0 and same and r1["cells"] == r0["cells"] and s["inverted_faces"] == 0
                and s["tangled_cells"] == 0 and r1["smoothing"]["converged"] and r1["min_scaled_jacobian"] > 0.7)
        return good, (f"{r1['cells']} cells, mesh bytes {'the same' if same else 'DIFFER'}, "
                      f"{s['tangled_cells']} tangled, smoothing settled: {r1['smoothing']['converged']}, "
                      f"min scaled J {r1['min_scaled_jacobian']:.3f}")

    step("kofl mesh of the 1.3 file, compared", [kofl, "mesh", "r3.json", "mesh1"], same_mesh, cwd=WORK)
    call("kofl block.set_tie, freed", "block.set_tie",
         {"topology": "r3.json", "output": "c1.json", "vertex": a}, ok(lambda r: "tie taken away"))
    call("kofl block.set_edge_way, taken away", "block.set_edge_way",
         {"topology": "c1.json", "output": "c2.json", "edge": [a, b]}, ok(lambda r: "way taken away"))

    def back(status, out, err):
        same = (WORK / "c3.json").read_bytes() == (WORK / "plain.json").read_bytes()
        return status == 0 and same, ("file 1.0 again, byte for byte the file before" if same
                                      else f"file {file('c3.json')['format_version']}, DIFFERS from the file before")

    call("kofl block.set_block_name, taken away", "block.set_block_name",
         {"topology": "c2.json", "output": "c3.json", "block": 0}, back)
    call("kofl refuses a tie to no surface", "block.set_tie",
         {"topology": "plain.json", "output": "never.json", "vertex": a, "tie": {"on": "wall", "surface": "nowhere"}},
         refused("not an STL or STEP surface"))
    call("kofl refuses a name twice", "block.set_block_name",
         {"topology": "r3.json", "output": "never.json", "block": 1, "name": "core"}, refused("both named"))
    mixed = file("r3.json")
    mixed["format_version"] = "1.0"
    (WORK / "mixed.json").write_text(json.dumps(mixed))
    call("kofl refuses recipes in a file that says 1.0", "block.check", {"topology": "mixed.json"},
         refused("has the version 1.3, not 1.0"))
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
