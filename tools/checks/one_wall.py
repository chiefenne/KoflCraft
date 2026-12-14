#!/usr/bin/env python3
"""One command that checks the wall of the blocking editor (BS-38, stage K3
of MurmelCraft's blocking editor) on this machine.

    python3 tools/checks/one_wall.py

The shared crate answers the editor's questions on an STL or STEP surface:
where a corner snaps and with which tie, the first hit of the pointer's
ray, the wall normal, where a tied corner goes when dragged, the sections
of a duct and their march; `block.check` warns about tied corners off their
targets. The script checks the format, the crate layers, the status page
and clippy; that the shared crate builds alone; the tests of the triangle
tree, of the wall, of the whole shared crate and the block tests of
mesh-engine; the times of the queries on a pipe of a million triangles;
then one chain through `kofl` itself: a pipe from its template with its
wall on an STL, a corner tied to the wall on it, `block.check` without a
warning, the corner moved off the wall and tied to a line the pipe does not
have, `block.check` with both warnings, and the mesh of the file read. It
prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/one-wall-check/NN-step.log. The
last line says whether every step passed; the exit status is 0 only then.
Needs Python 3 and cargo.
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
WORK = REPO / "target" / "one-wall-check"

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
    print(f"One wall check. Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
    step("format", ["cargo", "fmt", "--all", "--check"], clean("as rustfmt writes it"))
    step("layers and what the shared crate reaches", ["cargo", "xtask", "layering"], layering)
    step("status page", ["cargo", "xtask", "status", "--check"], clean("up to date"))
    step("clippy, warnings are errors",
         ["cargo", "clippy", "--workspace", "--all-targets", "--locked", "--", "-D", "warnings"], clean("clean"))
    step("the shared crate builds alone",
         ["cargo", "build", "--release", "--locked", "-p", "mesh-blocking"], clean("built"))
    test = ["cargo", "test", "--release", "--locked"]
    crates = ["-p", "mesh-algorithms", "-p", "mesh-blocking", "-p", "mesh-engine"]
    if not (step("build tests", test + crates + ["--lib", "--no-run"], clean("built"))
            and step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], clean("built"))):
        return finish()
    step("tests of the triangle tree (ray, near, cut)", test + ["-p", "mesh-algorithms", "--lib", "--", "tri_queries"], tests(2))
    step("tests of the wall", test + ["-p", "mesh-blocking", "--lib", "--", "wall::tests", "--skip", "million"], tests(8))

    def times(status, out, err):
        line = next(l for l in out.splitlines() if l.startswith("million triangles"))
        return status == 0, line.removeprefix("million triangles: ")

    step("a million triangles under the pointer",
         test + ["-p", "mesh-blocking", "--lib", "--", "million", "--nocapture"], times)
    step("all tests of the shared crate", test + ["-p", "mesh-blocking", "--lib"], tests(42))
    step("block tests of mesh-engine", test + crates + ["--lib", "--", "block::tests"], tests(15))
    kofl = str(REPO / "target" / "release" / "kofl")

    def call(name, tool, request, judge):
        path = WORK / (re.sub("[^a-z0-9]+", "-", name.lower()).strip("-") + ".json")
        path.write_text(json.dumps(request))
        return step(name, [kofl, "call", tool, "--input", str(path)], judge, cwd=WORK)

    def ok(note):
        def judge(status, out, err):
            return status == 0, note(answer(out)) if status == 0 else "refused: " + out.strip()[:200]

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
         ok(lambda r: f"{len(file('plain.json')['surfaces'][0]['faces'])} wall faces"))
    face = file("plain.json")["surfaces"][0]["faces"][0]
    a, b = face[0], face[1]
    call("kofl block.set_tie, a wall corner", "block.set_tie",
         {"topology": "plain.json", "output": "t1.json", "vertex": a, "tie": {"on": "wall", "surface": wall}},
         ok(lambda r: f"vertex {a} tied to the wall"))

    def clean_ties(status, out, err):
        t = answer(out)["check"]["ties"]
        good = status == 0 and t["checked"] == 1 and t["off"] == 0 and not t["warnings"]
        return good, f"{t['checked']} tie checked, {t['off']} off"

    call("kofl block.check, the corner on its wall", "block.check", {"topology": "t1.json"}, clean_ties)
    # a corner of the core, off the wall (a corner on a wall face must lie on
    # the wall: the check refuses that before it looks at ties), tied to it
    off = file("t1.json")
    on_wall = {v for f in off["surfaces"][0]["faces"] for v in f}
    core = next(v for v in range(len(off["vertices"])) if v not in on_wall)
    p = off["vertices"][core]
    want = 0.05 - math.hypot(p[1], p[2])
    off["ties"][str(core)] = {"on": "wall", "surface": wall}
    off["ties"][str(b)] = {"on": "line", "surface": wall, "line": 3}
    (WORK / "t2.json").write_text(json.dumps(off))

    def warned(status, out, err):
        t = answer(out)["check"]["ties"]
        words = sorted((w["vertex"], w["problem"]) for w in t["warnings"])
        gap = next(w["gap"] for w in t["warnings"] if w["problem"] == "off_target")
        good = (status == 0 and t["checked"] == 3 and t["off"] == 2
                and words == sorted([(core, "off_target"), (b, "unknown_line")]) and abs(gap - want) < 1e-3 * 0.05)
        return good, f"warnings {words}, gap {gap:.4f} (core corner {want:.4f} inside the wall); the check still answers"

    call("kofl block.check, a core corner off the wall, a line not there", "block.check", {"topology": "t2.json"}, warned)

    def meshed(status, out, err):
        r = json.loads((WORK / "mesh" / "report.json").read_text())
        s = r["summary"]
        good = (status == 0 and s["tangled_cells"] == 0 and r["smoothing"]["converged"]
                and r["min_scaled_jacobian"] > 0.7)
        return good, (f"{r['cells']} cells, {s['tangled_cells']} tangled, smoothing settled: "
                      f"{r['smoothing']['converged']}, min scaled J {r['min_scaled_jacobian']:.3f}")

    step("kofl mesh of the tied file", [kofl, "mesh", "t1.json", "mesh"], meshed, cwd=WORK)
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
