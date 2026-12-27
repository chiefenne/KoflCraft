#!/usr/bin/env python3
"""Hollow parts with openings, for the flow space (FS-10 to FS-14).

    python3 make.py OUT_DIR

Needs the Python package gmsh (written with 4.15.2, which uses Open CASCADE).
It is run as a separate program to make these files only; no code of either
is part of KoflCraft. Every part is a solid less its fluid. Prints the
volume of the fluid of each part in cubic millimetres, as the CAD kernel
has it.
"""
import math
import re
import sys

import gmsh

occ = gmsh.model.occ
out = sys.argv[1]


def save(name, build):
    gmsh.initialize(["-v", "1"])
    gmsh.model.add(name)
    body, fluid, rest = build()
    kept = occ.copy(fluid)
    volume = [occ.getMass(d, t) for d, t in kept if d == 3]
    occ.remove(kept, recursive=True)
    occ.cut(body, fluid + rest)
    occ.synchronize()
    solids = occ.getEntities(3)
    assert len(solids) == 1, (name, solids)
    path = f"{out}/{name}.step"
    gmsh.write(path)
    gmsh.finalize()
    text = open(path).read()
    # the time of writing and the path are no part of the shape
    text = re.sub(r"FILE_NAME\('[^']*','[^']*'", f"FILE_NAME('{name}','2026-12-23T00:00:00'", text)
    text = re.sub(r"Open CASCADE STEP translator [0-9. ]*", name, text)
    open(path, "w").write(text)
    print(name, " ".join(f"{v:.6f}" for v in volume))


def cyl(x, y, z, dx, dy, dz, r):
    return (3, occ.addCylinder(x, y, z, dx, dy, dz, r))


def join(*parts):
    parts = list(parts)
    return occ.fuse(parts[:1], parts[1:])[0]


def bend(r):
    """A quarter turn of radius 40 from +x at the origin to +y."""
    d = occ.addDisk(0, 0, 0, r, r)
    occ.rotate([(2, d)], 0, 0, 0, 0, 1, 0, math.pi / 2)
    made = occ.revolve([(2, d)], 0, 40, 0, 0, 0, 1, math.pi / 2)
    occ.remove([(2, d)])
    return next(x for x in made if x[0] == 3)


def flanged_elbow():
    """A bent pipe with a flange at each end, four bolt holes in each."""
    body = join(
        bend(13),
        cyl(-6, 0, 0, 6, 0, 0, 25),
        cyl(40, 40, 0, 0, 6, 0, 25),
    )
    fluid = join(bend(10), cyl(-6, 0, 0, 6, 0, 0, 10), cyl(40, 40, 0, 0, 6, 0, 10))
    bolts = []
    for k in range(4):
        a = math.pi / 4 + k * math.pi / 2
        c, s = 19 * math.cos(a), 19 * math.sin(a)
        bolts += [cyl(-6, c, s, 6, 0, 0, 2.5), cyl(40 + c, 40, s, 0, 6, 0, 2.5)]
    return body, fluid, bolts


def valve_body():
    """A block with a channel, a stepped branch with a bevelled mouth, bolt
    holes through it and a blind hole for a screw."""
    body = [(3, occ.addBox(0, 0, 0, 60, 40, 40))]
    fluid = join(
        cyl(0, 20, 20, 60, 0, 0, 8),
        cyl(30, 20, 20, 0, 0, 20, 5),
        cyl(30, 20, 32, 0, 0, 8, 7),
        (3, occ.addCone(30, 20, 39, 0, 0, 1, 7, 8)),
    )
    bolts = [cyl(x, y, 0, 0, 0, 40, 3) for x in (6, 54) for y in (6, 34)]
    screw = join(cyl(15, 20, 40, 0, 0, -8, 2), (3, occ.addCone(15, 20, 32, 0, 0, -1, 2, 0)))
    return body, fluid, bolts + screw


def slot_manifold():
    """A chamber with one long round-ended mouth and three oval outlets."""
    body = [(3, occ.addBox(0, 0, 0, 80, 40, 40))]
    fluid = [(3, occ.addBox(5, 5, 12, 70, 30, 16))]
    fluid += [(3, occ.addBox(28, 12, 0, 24, 16, 12))]
    fluid += [cyl(28, 20, 0, 0, 0, 12, 8), cyl(52, 20, 0, 0, 0, 12, 8)]
    for x in (16, 40, 64):
        o = occ.addDisk(x, 20, 28, 9, 5)
        fluid += [s for s in occ.extrude([(2, o)], 0, 0, 12) if s[0] == 3]
        occ.remove([(2, o)])
    return body, join(*fluid), []


def side_port():
    """A tube closed at one end, with a round hole through its curved wall."""
    body = [cyl(0, 0, 0, 0, 0, 60, 15)]
    fluid = join(cyl(0, 0, 0, 0, 0, 55, 12), cyl(0, 0, 40, 20, 0, 0, 6))
    # what lies outside the tube is no fluid of it
    fluid = occ.intersect(fluid, occ.copy(body), removeTool=True)[0]
    return body, fluid, []


def funnel():
    """A cone of sheet whose wide end runs out into a sharp edge."""
    body = [(3, occ.addCone(0, 0, 0, 0, 0, 30, 6, 20))]
    fluid = [(3, occ.addCone(0, 0, 0, 0, 0, 30, 5, 20))]
    return body, fluid, []


def ring_duct():
    """A core held in a pipe by three struts: both openings are rings."""
    pipe = cyl(0, 0, 0, 0, 0, 50, 20)
    bore = cyl(0, 0, 0, 0, 0, 50, 17)
    core = cyl(0, 0, 0, 0, 0, 50, 8)
    struts = []
    for k in range(3):
        s = (3, occ.addBox(5, -1.5, 20, 13, 3, 10))
        occ.rotate([s], 0, 0, 0, 0, 0, 1, 2 * math.pi * k / 3)
        struts.append(s)
    fluid = occ.cut([bore], [core] + struts)[0]
    return [pipe], fluid, []


def two_channels():
    """A plate with two passages that do not meet."""
    body = [(3, occ.addBox(0, 0, 0, 60, 50, 16))]
    return body, [cyl(0, 12, 8, 60, 0, 0, 5), cyl(0, 36, 8, 60, 0, 0, 4)], []


for f in (flanged_elbow, valve_body, slot_manifold, side_port, funnel, ring_duct, two_channels):
    save(f.__name__, f)
