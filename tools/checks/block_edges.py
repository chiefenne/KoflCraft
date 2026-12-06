#!/usr/bin/env python3
"""One command that checks keep or relax edges (virtual topology, B2 step 3
of block grids on CAD) on this machine.

    python3 tools/checks/block_edges.py

It builds the tests and kofl, runs the new tests (edge facts of STEP face
sets, the classification rules, the split chamber's classes and warnings,
and how kept and relaxed edges change the grid) and the block tests of
mesh-engine, then on a copy of the split chamber fixture: `block.check`
(the class and reason of every edge), `block.set_edges` (keep the
chamfer's top edge through its face group), and `kofl mesh` on both
topologies. It prints one line per step: PASS or FAIL and the numbers that
matter. The whole output of a step is kept in
target/block-edges-check/NN-step.log. The last line says whether every step
passed; the exit status is 0 only then. Needs Python 3 and cargo.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "block-edges-check"

results = []


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    seconds = time.time() - start
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n")
    try:
        passed, note = judge(done.returncode, done.stdout, done.stderr)
    except Exception as problem:  # unexpected output is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append((name, passed, log))
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<36} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def built(status, out, err):
    return status == 0, "built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def surface(out):
    return json.loads(out)["result"]["check"]["surface_edges"][0]


def check(status, out, err):
    s = surface(out)
    reasons = {}
    for e in s["edges"]:
        word = e["reason"].split(":")[0]
        reasons[word] = reasons.get(word, 0) + 1
    ok = status == 0 and s["kept"] == 14 and s["relaxed"] == 7 and len(s["warnings"]) == 2
    listed = ", ".join(f"{n} {w}" for w, n in sorted(reasons.items()))
    return ok, f"{s['kept']} kept, {s['relaxed']} relaxed ({listed}), {len(s['warnings'])} warnings"


def set_edges(status, out, err):
    result = json.loads(out)["result"]
    changed = result["change"]["edges"]
    s = result["check"]["surface_edges"][0]
    ok = (status == 0 and [(e["id"], e["before"], e["after"]) for e in changed] == [(14, "relax", "keep")]
          and s["kept"] == 15 and s["set_by_engineer"] == 1)
    return ok, f"edge 14 {changed[0]['before']} -> {changed[0]['after']}, now {s['kept']} kept"


def mesh(folder, held, on):
    def judge(status, out, err):
        report = json.loads((WORK / folder / "report.json").read_text())
        nodes = report["smoothing"]["nodes"]
        dev = report["surface_deviation"][0]["grid_faces"]
        across = max((e["max"] for e in dev["across_relaxed_edges"]), default=0.0)
        ok = (status == 0 and nodes["held_on_creases"] == held and nodes["on_creases"] == on
              and 0.004 < across <= 0.01 and report["summary"]["inverted_faces"] == 0)
        return ok, (f"{report['cells']} cells, {nodes['on_creases']} nodes slide on kept edges, "
                    f"{nodes['held_on_creases']} held, faces {across * 1e3:.1f} mm off across relaxed edges, "
                    f"min scaled J {report['min_scaled_jacobian']:.3f}")

    return judge


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Keep or relax edges check. Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
    test = ["cargo", "test", "--release", "--locked"]
    if step("build tests", test + ["-p", "mesh-geometry", "-p", "mesh-algorithms", "-p", "mesh-engine",
                                   "--no-run"], built) and \
            step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("edge facts of STEP faces (new)", test + ["-p", "mesh-geometry", "--lib", "edges_carry"], tests(1))
        step("classification rules (new)", test + ["-p", "mesh-algorithms", "--lib", "block::edges"], tests(2))
        step("split chamber classes (new)", test + ["-p", "mesh-engine", "--lib", "split_chamber_edges"], tests(1))
        step("keep and relax change the grid (new)",
             test + ["-p", "mesh-engine", "--lib", "kept_and_relaxed"], tests(1))
        step("mesh-engine block tests", test + ["-p", "mesh-engine", "--lib", "block"], tests(39))
        kofl = str(REPO / "target" / "release" / "kofl")
        for name in ["split_chamber.json", "split_chamber.step"]:
            shutil.copy(REPO / "test-fixtures" / "block-bench" / name, WORK / name)
        topology = str(WORK / "split_chamber.json")
        kept = str(WORK / "split_chamber_kept.json")
        request = WORK / "check.json"
        request.write_text(json.dumps({"topology": topology}))
        step("kofl block.check split chamber", [kofl, "call", "block.check", "--input", str(request)], check)
        request = WORK / "set-edges.json"
        request.write_text(json.dumps({"topology": topology, "output": kept, "surface": "chamber",
                                       "class": "keep", "faces": [4, 5]}))
        step("kofl block.set_edges keep chamfer top",
             [kofl, "call", "block.set_edges", "--input", str(request)], set_edges)
        step("kofl mesh, chamfer relaxed", [kofl, "mesh", topology, str(WORK / "mesh-relaxed")],
             mesh("mesh-relaxed", 39, 197))
        step("kofl mesh, chamfer top kept", [kofl, "mesh", kept, str(WORK / "mesh-kept")],
             mesh("mesh-kept", 8, 228))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
