#!/usr/bin/env python3
"""The whole Francis-99 turbine for FoehnCraft, from the ready-made Fluent
meshes of the second Francis-99 workshop: one command that builds kofl,
unpacks the four parts, connects them twice with `mesh.connect` and checks
both FoehnCraft cases (`foehn flow CASE --check`, no flow run).

    python3 tools/checks/francis99_turbine.py

- the MRF mesh: every interface imprinted (one conformal mesh), and the
  case `mrf.toml`: steady, the runner as a frozen rotor (`[[mrf]]`);
- the sliding mesh: casing to guide vanes imprinted, the runner's two
  interfaces as FoehnCraft's sliding pair, and the case `sliding.toml`:
  transient, the runner turning 1 degree per step (`[[sliding]]`).

The operating point is the part load of the workshop (guide vanes 6.72
degrees, Q = 0.13962 m3/s, n = 332.84 rpm,
https://www.ntnu.edu/nvks/f99-test-case2). The meshes are not in the
repository: download the workshop's MSH folder; `--zips` names the folder
that holds SC-SV-HH-HighRe.zip, GV-06-72-AG5-HighRe.zip, RU-AG5-HighRe.zip
and DT-HighRe.zip (default ~/Downloads/f99w2_mesh/MSH/MSH).

It prints one line per step, PASS or FAIL with the numbers that matter;
the last line says whether every step passed, and the exit status is 0
only then. Results go to target/francis99-check/ (`--work`): fc/ holds
the two meshes (12.8 GB each), the two case files and the connect
settings, logs/ the whole output of every step. foehn is taken from the
PATH, or `--foehn PATH`; without it the case checks are skipped.

Each connect takes about 2 minutes and 10 GB of memory. Each case check
reads the whole mesh (more than 15 GB of memory). A run of either case
needs about 134 GB by FoehnCraft's memory model; then:

    cd target/francis99-check/fc
    foehn flow mrf.toml
    foehn flow sliding.toml

Needs Python 3 and cargo.
"""

import argparse
import json
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
KOFL = REPO / "target" / "release" / "kofl"
NAMES = ["SC-SV-HH-HighRe", "GV-06-72-AG5-HighRe", "RU-AG5-HighRe", "DT-HighRe"]
SIDES = [
    ("casing_to_vanes", "casing:SV-Outlet", "guide_vanes:velocity-inlet"),
    ("vanes_to_runner", "guide_vanes:outflow", "runner:velocity-inlet"),
    ("runner_to_draft_tube", "runner:outflow", "draft_tube:velocity-inlet"),
]
JOINS = {"mrf": ["imprint", "imprint", "imprint"], "sliding": ["imprint", "sliding", "sliding"]}
CELLS = 22984188

CASES = {
    "mrf": """# Francis-99 turbine, whole machine (spiral casing, 28 guide vanes, runner of
# 15 + 15 blades, draft tube), part load of the second Francis-99 workshop:
# guide vanes at 6.72 degrees, Q = 0.13962 m3/s, n = 332.84 rpm, water at
# 999.8 kg/m3 and nu = 9.57e-7 m2/s; measured casing inlet 218.08 kPa,
# draft tube outlet 113.17 kPa (both absolute), torque 416.39 Nm.
# Source: https://www.ntnu.edu/nvks/f99-test-case2
#
# Steady, the runner as a frozen rotor ([[mrf]]): the mesh from
# `mesh.connect` (every interface imprinted conformal), 22,984,188 cells.
#
# The runner turns clockwise seen from above (negative about +z), as in the
# Chalmers example case of the workshop meshes.

case_format = "0.7"

[mesh]
file = "turbine-mrf/foehncraft.vtkhdf"
renumber = "rcm"

[fluid]
density = 999.8
viscosity = 9.568e-4        # Pa s: nu = 9.57e-7 m2/s

[constants]
spin = -34.85492            # rad/s: -332.84 rpm about +z

[turbulence]
model = "k-omega-sst"
wall_treatment = "automatic"  # the meshes have y+ of about 20 to 50

[initial]
turbulence_intensity = 0.05
viscosity_ratio = 10.0
pressure = 113170.0

[flow]
convection = true

[[mrf]]
zone = "runner"
origin = [0.0, 0.0, 0.0]
axis = [0.0, 0.0, 1.0]
rpm = -332.84
walls = ["runner_wall"]

[boundary.casing_inlet]
type = "mass-flow-inlet"
mass_flow = 139.592         # kg/s: 999.8 kg/m3 x 0.13962 m3/s
turbulence_intensity = 0.05
viscosity_ratio = 10.0

[boundary.draft_tube_outflow]
type = "static-pressure-outlet"
pressure = 113170.0         # Pa, absolute: the measured draft tube outlet

[boundary.runner_wall]
type = "wall"
velocity = ["-spin * y", "spin * x", 0.0]

[boundary.casing_wall]
type = "wall"

[boundary.guide_vanes_wall]
type = "wall"

[boundary.draft_tube_wall]
type = "wall"

[solver]
algorithm = "coupled"
tolerance = 1e-5
max_iterations = 3000

[output]
vtkhdf = true
derived = ["relative-velocity", "frame-velocity", "turbomachinery",
           "total-pressure", "relative-total-pressure"]
""",
    "sliding": """# Francis-99 turbine, whole machine, part load of the second Francis-99
# workshop (guide vanes 6.72 degrees, Q = 0.13962 m3/s, n = 332.84 rpm;
# source: https://www.ntnu.edu/nvks/f99-test-case2), transient with the
# runner turning through the stator: the sliding mesh by imprinting
# ([[sliding]] with rotor_interface and stator_interface).
#
# The mesh from `mesh.connect`: casing to guide vanes imprinted
# (conformal); the runner's two interfaces (the cylinder r = 0.32 m to the
# guide vanes and the cone to the draft tube) are the boundaries
# runner_rotor_interface and runner_stator_interface, imprinted again at
# the runner angle of every time step. 22,984,188 cells.
#
# One time step turns the runner by 1 degree (0.18027 s per turn / 360);
# 720 steps are two turns. The flow starts from rest and the mass flow
# ramps up over the first 0.05 s. Every step builds the solver again on the
# imprinted mesh (FoehnCraft's variant B is made for the geometry, not yet
# for speed): expect a long run on 23 million cells.

case_format = "0.7"

[mesh]
file = "turbine-sliding/foehncraft.vtkhdf"
renumber = "rcm"

[fluid]
density = 999.8
viscosity = 9.568e-4        # Pa s: nu = 9.57e-7 m2/s

[constants]
spin = -34.85492            # rad/s: -332.84 rpm about +z

[turbulence]
model = "k-omega-sst"
wall_treatment = "automatic"

[initial]
turbulence_intensity = 0.05
viscosity_ratio = 10.0
pressure = 113170.0

[flow]
convection = true

[time]
scheme = "bdf2"
time_step = 5.0075e-4       # s: 1 degree of the runner
steps = 720                 # two turns
start_time = 0.0

[[sliding]]
zone = "runner"
origin = [0.0, 0.0, 0.0]
axis = [0.0, 0.0, 1.0]
rpm = -332.84
rotor_interface = "runner_rotor_interface"
stator_interface = "runner_stator_interface"
walls = ["runner_wall"]

[boundary.casing_inlet]
type = "mass-flow-inlet"
mass_flow = "139.592 * min(1.0, t / 0.05)"
turbulence_intensity = 0.05
viscosity_ratio = 10.0

[boundary.draft_tube_outflow]
type = "static-pressure-outlet"
pressure = 113170.0

[boundary.runner_wall]
type = "wall"
velocity = ["-spin * y", "spin * x", 0.0]

[boundary.casing_wall]
type = "wall"

[boundary.guide_vanes_wall]
type = "wall"

[boundary.draft_tube_wall]
type = "wall"

[solver]
tolerance = 1e-6
max_iterations = 3000
extrapolation = false       # needed by the sliding mesh by imprinting
outer_iterations = 4

[output]
vtkhdf = true
derived = ["vorticity", "total-pressure"]
fields_times = [0.09, 0.18, 0.27, 0.36]
""",
}

passed = []


def step(name, ok, text):
    passed.append(ok)
    print(("PASS " if ok else "FAIL ") + name + ": " + text, flush=True)
    return ok


def unpack(zips, msh):
    msh.mkdir(parents=True, exist_ok=True)
    for name in NAMES:
        z = zips / (name + ".zip")
        target = msh / (name + ".msh")
        if not z.exists():
            return step("unpack the meshes", False, "no " + str(z))
        with zipfile.ZipFile(z) as f:
            member = next((m for m in f.infolist() if m.filename.endswith(".msh")), None)
            if member is None:
                return step("unpack the meshes", False, "no .msh in " + str(z))
            if not target.exists() or target.stat().st_size != member.file_size:
                with f.open(member) as src, open(target, "wb") as dst:
                    shutil.copyfileobj(src, dst, 1 << 24)
    return step("unpack the meshes", True, "4 parts in " + str(msh))


def connect(kind, msh, fc, logs):
    out = fc / ("turbine-" + kind)
    shutil.rmtree(out, ignore_errors=True)
    parts = [
        {"name": "casing", "mesh": str(msh / "SC-SV-HH-HighRe.msh"),
         "rename": {"SC-Inlet": "inlet", "*": "wall"}},
        {"name": "guide_vanes", "mesh": str(msh / "GV-06-72-AG5-HighRe.msh"), "copies": 28},
        {"name": "runner", "mesh": str(msh / "RU-AG5-HighRe.msh"), "copies": 15,
         "rotating": {"rpm": -332.84}, "rename": {"*": "wall"}},
        {"name": "draft_tube", "mesh": str(msh / "DT-HighRe.msh")},
    ]
    settings = {
        "parts": parts,
        "interfaces": [{"name": n, "between": [a, b], "join": j}
                       for (n, a, b), j in zip(SIDES, JOINS[kind])],
        "output": str(out),
    }
    cfg = fc / ("connect-" + kind + ".json")
    cfg.write_text(json.dumps(settings, indent=1))
    res = logs / ("connect-" + kind + ".json")
    err = logs / ("connect-" + kind + ".txt")
    with open(res, "w") as fo, open(err, "w") as fe:
        subprocess.run([str(KOFL), "call", "mesh.connect", "--input", str(cfg)], stdout=fo, stderr=fe)
    try:
        r = json.loads(res.read_text())
    except ValueError:
        return step(kind + " mesh", False, "no result, see " + str(err))
    if r.get("status") != "finished":
        return step(kind + " mesh", False, str(r.get("diagnostics"))[:400] + " (log " + str(res) + ")")
    d = r["result"]["report"]
    s = json.loads((out / "mesh-evidence.json").read_text())["summary"]
    joins = "; ".join(
        f["name"] + " " + f["join"] + " "
        + (str(f["interior_faces"]) if f["join"] == "imprint" else "/".join(map(str, f["faces"])))
        + " faces, moved " + "%.1e" % max(f["largest_node_move"]) + " m"
        for f in d["interfaces"])
    patches = [p["name"] for p in s["patches"]]
    want = {"casing_inlet", "draft_tube_outflow", "runner_wall", "casing_wall",
            "guide_vanes_wall", "draft_tube_wall"}
    if kind == "sliding":
        want |= {"runner_rotor_interface", "runner_stator_interface"}
    ok = (d["cells"] == CELLS and s["tangled_cells"] == 0 and s["inverted_faces"] == 0
          and set(patches) == want)
    return step(kind + " mesh", ok, "%d cells, closure %.1e, tangled %d, inverted %d; %s; patches %s"
                % (d["cells"], s["max_relative_closure"], s["tangled_cells"], s["inverted_faces"],
                   joins, ", ".join(patches)))


def check(kind, foehn, fc, logs):
    (fc / (kind + ".toml")).write_text(CASES[kind])
    if not foehn:
        print("SKIP " + kind + " case check: foehn not on the PATH (give --foehn)", flush=True)
        return
    log = logs / ("check-" + kind + ".txt")
    with open(log, "w") as f:
        subprocess.run([foehn, "flow", kind + ".toml", "--check"], cwd=fc, stdout=f,
                       stderr=subprocess.STDOUT)
    t = log.read_text()
    est = [x for x in t.splitlines() if x.startswith("estimate:")]
    ok = "the case can be run" in t
    step(kind + " case check", ok,
         (est[0] if est else "no estimate") + ("" if ok else " (log " + str(log) + ")"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--zips", default=str(Path.home() / "Downloads/f99w2_mesh/MSH/MSH"))
    ap.add_argument("--work", default=str(REPO / "target" / "francis99-check"))
    ap.add_argument("--foehn", default=shutil.which("foehn"))
    a = ap.parse_args()
    if a.foehn:
        a.foehn = str(Path(a.foehn).expanduser().resolve())
    work = Path(a.work).expanduser().resolve()
    msh, fc, logs = work / "msh", work / "fc", work / "logs"
    fc.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    with open(logs / "build.txt", "w") as f:
        b = subprocess.run(["cargo", "build", "--release", "--locked", "-p", "mesh-cli"],
                           cwd=REPO, stdout=f, stderr=subprocess.STDOUT)
    if step("build kofl", b.returncode == 0, str(KOFL)) and unpack(Path(a.zips).expanduser(), msh):
        for kind in ("mrf", "sliding"):
            if connect(kind, msh, fc, logs):
                check(kind, a.foehn, fc, logs)
    n = len(passed)
    if all(passed):
        print("ALL %d STEPS PASSED" % n)
        return 0
    print("%d OF %d STEPS FAILED, logs in %s" % (passed.count(False), n, logs))
    return 1


if __name__ == "__main__":
    sys.exit(main())
