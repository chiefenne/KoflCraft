#!/usr/bin/env python3
"""One command that checks the B3 engine head block template on this machine.

    python3 tools/checks/block_head.py

It builds the tests and kofl, and runs these steps:

- the tests of the exact faces (seams, the nearest face of a face set,
  B-spline bases of any degree), the meridian hold, tied-ring and wedge
  tests of the smoother, and the revolution tests of mesh-engine;
- `kofl call step.inspect` on the head's STEP file (120 named faces);
- `kofl call block.check` on the template;
- `kofl mesh` of the template with TFI, then with the variational grid
  (the default), with each valve held on its meridian planes, capped at
  1,000 descent steps (with the intake notches and the ports the descent
  stays just above its stopping rule and would run to 20,000; 1,000 steps
  already give a valid mesh with a lower worst wall angle than TFI).

It prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/block-head-check/NN-step.log,
written as it comes: `tail -f target/block-head-check/09-*.log` follows the
variational mesh. While a step runs, its last line of standard error shows
on the status line (cargo's build, kofl's progress: kofl prints a progress
line every 30 s while the smoother runs, with the step, the time so far and
at most to go). Piped (`... | tee check.txt`), the progress lines print as
lines. The last line says whether every step passed; the exit status is 0
only then.
Needs Python 3 and cargo. The variational mesh takes about 30 minutes on 4
threads, less on more.
"""

import json
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "block-head-check"
HEAD = REPO / "test-fixtures" / "engine-head"

results = []
shown = 0                       # length of the status line on the terminal
LOW_BLOCKS = 60                 # notch tip pockets and strips, and the O-grid blocks round the stems and bosses


def status(text):
    """Show `text` on the status line of a terminal (cut to its width)."""
    global shown
    width = shutil.get_terminal_size().columns - 1
    text = text[:width]
    print("\r" + text.ljust(shown), end="", flush=True)
    shown = len(text)


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line.

    Standard error goes to the step's log as it comes (`tail -f` follows
    it); on a terminal its last line shows on the status line, otherwise
    (output piped, e.g. to tee) kofl's progress lines print as lines.
    """
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    terminal = sys.stdout.isatty()
    if terminal:
        status(f"  ...  {name}")
    start = time.time()
    err = []
    with open(log, "w") as file:
        file.write("$ " + " ".join(command) + "\n--- stderr\n")
        file.flush()
        run = subprocess.Popen(command, cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        out = []
        reader = threading.Thread(target=lambda: out.append(run.stdout.read()))
        reader.start()
        for line in run.stderr:
            err.append(line)
            file.write(line)
            file.flush()
            line = line.strip()
            if terminal and line:
                status(f"  ...  {name}: {line.removeprefix('progress: ')}")
            elif line.startswith("progress:"):
                print(f"       {line}", flush=True)
        reader.join()
        code = run.wait()
        file.write(f"--- stdout\n{out[0]}\n[exit {code}]\n")
    seconds = time.time() - start
    try:
        passed, note = judge(code, out[0], "".join(err))
    except Exception as problem:  # unexpected output is a failure, with the reason
        passed, note = False, f"unexpected output ({problem})"
    results.append((name, passed, log))
    tail = "" if passed else f"   -> {log.relative_to(REPO)}"
    if terminal:
        status("")
        print("\r", end="")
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


def inspect(status, out, err):
    result = json.loads(out)["result"]
    faces = result["faces"]
    unnamed = [f for f in faces if not f.get("name")]
    ok = status == 0 and len(faces) == 120 and not unnamed
    return ok, f"{len(faces)} faces, {len(unnamed)} without a name"


def check(status, out, err):
    c = json.loads(out)["result"]["check"]
    ok = status == 0 and c["blocks"] == 1920 and c["cells"] == 365996 and c["t_junctions"]["edges"] == 0
    return ok, f"{c['blocks']} blocks, {c['cells']} cells, {c['points']} points"


def report(name):
    data = json.loads((WORK / name / "report.json").read_text())
    return data.get("report", data)


def symmetry(r):
    off = max(x["off_meridian"]["max"] for x in r["revolutions"])
    spread = max(max(x["ring_spread"]["radius"], x["ring_spread"]["axial"]) for x in r["revolutions"])
    faces = max(x["from_exact_faces"]["max"] for x in r["surface_deviation"] if "from_exact_faces" in x)
    return off, spread, faces


def tfi(status, out, err):
    r = report("tfi")
    off, spread, faces = symmetry(r)
    # the lowest cells sit in the intake stem collars (0.036); TFI puts a
    # few port wall nodes up to 0.13 mm off the faces, the smoother puts
    # them on
    ok = (status == 0 and r["summary"]["inverted_faces"] == 0 and r["min_scaled_jacobian"] > 0.03
          and off < 1e-12 and spread < 6e-6 and faces < 2e-4)
    return ok, (f"min scaled J {r['min_scaled_jacobian']:.3f}, ring spread {spread:.1e} m, "
                f"off meridians {off:.1e} m, wall nodes {faces * 1e3:.3f} mm off the faces")


def variational(status, out, err):
    r = report("variational")
    off, spread, faces = symmetry(r)
    s = r["smoothing"]
    wall = s["wall_angle_deg"]
    # after 1,000 steps the intake stem collars reach 0.046 (TFI 0.036);
    # the lowest 60 blocks are the pockets and strips at the notch tips
    # and the O-grid blocks round the stems and bosses, every other block
    # reaches 0.30
    blocks = sorted(b["min_scaled_jacobian"] for b in r["blocks"])
    rest = blocks[LOW_BLOCKS] if len(blocks) > LOW_BLOCKS else 1.0
    ok = (status == 0 and r["summary"]["inverted_faces"] == 0 and r["min_scaled_jacobian"] > 0.04
          and rest > 0.28 and off < 1e-12 and spread < 6e-6 and faces < 1e-6 and s["tied_rings"] > 2500
          and s["untied_rings"] == 0 and wall["max"] < wall["max_tfi"])
    return ok, (f"min scaled J {r['min_scaled_jacobian']:.3f} at the stem collars, {rest:.2f} past the lowest {LOW_BLOCKS} blocks, "
                f"worst wall angle {wall['max_tfi']:.1f} -> "
                f"{wall['max']:.1f} deg, {s['tied_rings']} tied rings, ring spread {spread:.1e} m, "
                f"off meridians {off:.1e} m, wall nodes {faces:.1e} m off the faces")


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    print(f"Engine head block template check. Logs: {WORK.relative_to(REPO)}/. About 35 minutes after the build.")
    print(f"Follow the variational mesh: tail -f {WORK.relative_to(REPO)}/09-kofl-mesh-template-variational.log\n")
    test = ["cargo", "test", "--release", "--locked"]
    kofl = str(REPO / "target" / "release" / "kofl")
    template = str(HEAD / "head-template.json")
    if step("build tests", test + ["--no-run", "-p", "mesh-geometry", "-p", "mesh-algorithms", "-p", "mesh-engine"], built) \
            and step("build kofl", ["cargo", "build", "--release", "--locked", "-p", "mesh-cli"], built):
        step("tests of exact faces", test + ["-p", "mesh-geometry", "--lib", "--", "seam", "a_face_set_finds",
                                              "bezier_lines"], tests(5))
        step("meridians, tied rings, wedges", test + ["-p", "mesh-algorithms", "--lib", "--", "meridian", "tied_rings",
                                                      "narrow_wedge"], tests(3))
        step("revolutions in topologies", test + ["-p", "mesh-engine", "--lib", "--", "revolutions"], tests(2))
        request = WORK / "inspect.json"
        request.write_text(json.dumps({"file": str(HEAD / "head.step")}))
        step("kofl step.inspect head", [kofl, "call", "step.inspect", "--input", str(request)], inspect)
        request = WORK / "check.json"
        request.write_text(json.dumps({"topology": template}))
        step("kofl block.check template", [kofl, "call", "block.check", "--input", str(request)], check)
        settings = WORK / "tfi-settings.json"
        settings.write_text(json.dumps({"format": "koflcraft.mesh-settings", "format_version": 1,
                                        "mesher": {"block": {"kind": "tfi"}}}))
        step("kofl mesh template, TFI", [kofl, "mesh", template, str(WORK / "tfi"), "--settings", str(settings)], tfi)
        settings = WORK / "variational-settings.json"
        settings.write_text(json.dumps({"format": "koflcraft.mesh-settings", "format_version": 1,
                                        "mesher": {"block": {"kind": "variational", "max_iterations": 1000}}}))
        step("kofl mesh template, variational", [kofl, "mesh", template, str(WORK / "variational"),
                                                 "--settings", str(settings)], variational)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
