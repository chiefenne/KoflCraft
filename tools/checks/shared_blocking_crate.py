#!/usr/bin/env python3
"""One command that checks the shared block crate `mesh-blocking` (SW-21)
on this machine.

    python3 tools/checks/shared_blocking_crate.py

The crate holds the block topology file, its check, the templates and the
edits, moved as they were from mesh-engine, for MurmelCraft's blocking
editor to pin. The script checks the format, the crate layers and what the
shared crate reaches, the status page and clippy; that the crate builds
alone and that nothing MurmelCraft would compile with it is one of the
engine's exact pins (toml, sha2) or has file access (cap-std); then the
tests of the crate, the block tests of mesh-engine, the block tools
through `kofl`, the tests of xtask, and one chain through `kofl` itself: a
pipe from its template, a count set, a block split, the check, and
`kofl mesh` with its report read. It prints one line per step: PASS or
FAIL and the numbers that matter. The whole output of a step is kept in
target/shared-blocking-crate-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. Needs Python 3 and
cargo.
"""

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "shared-blocking-crate-check"

# every crate mesh-blocking may reach (SHARED in crates/xtask)
REACHED = {"mesh-blocking", "mesh-algorithms", "block-smoother", "mesh-core", "mesh-geometry", "mesh-step",
           "serde", "serde_json", "step-io"}
# what must stay out: the engine's exact pins and file access
KEPT_OUT = {"toml", "sha2", "cap-std", "blake3", "mesh-io", "mesh-engine", "mesh-tools"}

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
    print(f"{'PASS' if passed else 'FAIL'}  {name:<40} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def clean(word):
    def judge(status, out, err):
        return status == 0, word if status == 0 else "failed"

    return judge


def layering(status, out, err):
    ok = status == 0 and "1 shared crate reaches only what is listed" in out
    return ok, out.strip().removeprefix("layering: ") if status == 0 else "failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def tree(status, out, err):
    """What a program that depends on mesh-blocking compiles: no engine pin, no file access."""
    names = {line.split()[0] for line in out.splitlines() if line.strip()}
    ours = {n for n in names if n.startswith("mesh-")}
    wrong = sorted(names & KEPT_OUT) + sorted(ours - REACHED)
    missing = sorted(REACHED - names)
    ok = status == 0 and not wrong and not missing
    note = f"{len(names)} crates, {len(ours)} of KoflCraft ({', '.join(sorted(ours))}); no toml, sha2 or cap-std"
    if wrong:
        note = "reaches " + ", ".join(wrong)
    elif missing:
        note = "no longer reaches " + ", ".join(missing)
    return ok, note


def answer(out):
    return json.loads(out)["result"]


def template(status, out, err):
    c = answer(out)["check"]
    ok = status == 0 and c["blocks"] == 5 and c["cells"] == 6 * (16 + 4 * 12)
    return ok, f"{c['blocks']} blocks, {c['cells']} cells"


def set_count(status, out, err):
    r = answer(out)
    ok = status == 0 and r["check"]["cells"] == 10 * (16 + 4 * 12) and r["change"]["blocks"] == [0, 1, 2, 3, 4]
    return ok, f"{r['check']['cells']} cells, the chain runs through {len(r['change']['blocks'])} blocks"


def split(status, out, err):
    c = answer(out)["check"]
    ok = status == 0 and c["blocks"] == 10 and c["cells"] == 10 * (16 + 4 * 12)
    return ok, f"{c['blocks']} blocks, {c['cells']} cells kept"


def checked(status, out, err):
    c = answer(out)["check"]
    ok = status == 0 and c["blocks"] == 10 and len(c["chains"]) > 0
    return ok, f"{c['blocks']} blocks, {len(c['chains'])} chains, {c['shared_block_faces']} shared block faces"


def refused(status, out, err):
    d = json.loads(out)["diagnostics"][0]
    ok = status != 0 and d["name"] == "unknown_patch"
    return ok, f"refused with {d['code']} {d['name']}"


def mesh(status, out, err):
    # a mesh run without an error is not yet a good mesh: the report is read
    report = json.loads((WORK / "mesh" / "report.json").read_text())
    s = report["summary"]
    ok = (status == 0 and report["cells"] == 640 and s["inverted_faces"] == 0 and s["tangled_cells"] == 0
          and report["smoothing"]["converged"] and report["min_scaled_jacobian"] > 0.7)
    return ok, (f"{report['cells']} cells, {s['inverted_faces']} inverted faces, {s['tangled_cells']} tangled, "
                f"smoothing settled: {report['smoothing']['converged']}, "
                f"min scaled J {report['min_scaled_jacobian']:.3f}")


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Shared block crate check. Logs: {WORK.relative_to(REPO)}/. About two minutes after the build.\n")
    step("format", ["cargo", "fmt", "--all", "--check"], clean("as rustfmt writes it"))
    step("layers and what the shared crate reaches", ["cargo", "xtask", "layering"], layering)
    step("status page", ["cargo", "xtask", "status", "--check"], clean("up to date"))
    step("clippy, warnings are errors",
         ["cargo", "clippy", "--workspace", "--all-targets", "--locked", "--", "-D", "warnings"], clean("clean"))
    step("what MurmelCraft would compile",
         ["cargo", "tree", "--locked", "-p", "mesh-blocking", "-e", "normal", "--prefix", "none"], tree)
    step("the shared crate builds alone",
         ["cargo", "build", "--release", "--locked", "-p", "mesh-blocking"], clean("built"))
    test = ["cargo", "test", "--release", "--locked"]
    crates = ["-p", "mesh-blocking", "-p", "mesh-engine", "-p", "mesh-tools", "-p", "mesh-cli", "-p", "xtask"]
    if step("build tests", test + crates + ["--lib", "--bins", "--test", "kofl", "--no-run"], clean("built")) and \
            step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], clean("built")):
        step("tests of the shared crate",
             test + crates + ["--lib", "--", "file::tests", "edit::tests", "triangle::tests", "tet::tests",
                              "insert::tests"], tests(26))
        step("block tests of mesh-engine", test + crates + ["--lib", "--", "block::tests"], tests(15))
        step("block tools through kofl", test + crates + ["--test", "kofl", "--", "block"], tests(4))
        step("layers, pins and status tests of xtask", test + crates + ["--bins"], tests(4))
        kofl = str(REPO / "target" / "release" / "kofl")

        def call(name, tool, request, judge):
            path = WORK / (re.sub("[^a-z0-9]+", "-", name.lower()).strip("-") + ".json")
            path.write_text(json.dumps(request))
            return step(name, [kofl, "call", tool, "--input", str(path)], judge, cwd=WORK)

        call("kofl block.template, a pipe", "block.template",
             {"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.2, "core_cells": 4,
                         "radial_cells": 3, "axial_cells": 6}, "output": "t0.json"}, template)
        core = json.loads((WORK / "t0.json").read_text())["blocks"][0]["vertices"]
        call("kofl block.set_count along the pipe", "block.set_count",
             {"topology": "t0.json", "output": "t1.json", "edge": [core[0], core[4]], "cells": 10}, set_count)
        call("kofl block.split_block", "block.split_block",
             {"topology": "t1.json", "output": "t2.json", "block": 0, "axis": 2, "at": 4}, split)
        call("kofl block.check", "block.check", {"topology": "t2.json"}, checked)
        call("kofl block.set_patch, unknown patch", "block.set_patch",
             {"topology": "t2.json", "output": "bad.json", "name": "no_such_patch", "rename": "x"}, refused)
        step("kofl mesh, with its report read", [kofl, "mesh", "t2.json", "mesh"], mesh, cwd=WORK)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
