#!/usr/bin/env python3
"""Small assemblies of several solid parts, for the flow spaces between them
(FS-15).

    python3 make.py OUT_DIR

Needs the Python package gmsh (written with 4.15.2, which uses Open CASCADE).
It is run as a separate program to make these files only; no code of either
is part of KoflCraft. Prints the volumes of the fluids of each assembly in
cubic millimetres, as the CAD kernel has them.
"""
import re
import sys

import gmsh

occ = gmsh.model.occ
out = sys.argv[1]


def save(name, build):
    gmsh.initialize(["-v", "1"])
    gmsh.model.add(name)
    parts, fluids = build()
    for what, dims in fluids.items():
        print(name, what, f"{sum(occ.getMass(d, t) for d, t in dims):.6f}")
        occ.remove(dims, recursive=True)
    occ.synchronize()
    solids = occ.getEntities(3)
    assert solids == [d for p in parts.values() for d in p], (name, solids, parts)
    path = f"{out}/{name}.step"
    gmsh.write(path)
    gmsh.finalize()
    text = open(path).read()
    # the time of writing and the path are no part of the shape
    text = re.sub(r"FILE_NAME\('[^']*','[^']*'", f"FILE_NAME('{name}','2026-12-23T00:00:00'", text)
    # the parts get their names; the CAD kernel numbers them from 1
    for k, part in enumerate(parts, 1):
        text = re.sub(rf"'Open CASCADE STEP translator [0-9.]+ \d+\.{k}'", f"'{part}'", text)
    text = re.sub(r"Open CASCADE STEP translator [0-9. ]*", name, text)
    open(path, "w").write(text)


def cyl(x, y, z, dx, dy, dz, r):
    return (3, occ.addCylinder(x, y, z, dx, dy, dz, r))


def box(x, y, z, dx, dy, dz):
    return (3, occ.addBox(x, y, z, dx, dy, dz))


def less(a, *b):
    return occ.cut([a], list(b))[0]


def loose_pipe():
    """A pipe in two halves through a tank with two ports: 0.1 mm of play
    round it in both walls, 0.1 mm between the halves, and a block that
    floats in the tank."""
    walls = [cyl(0, 20, 20, 80, 0, 0, 5.1)]
    ports = [cyl(15, 20, 35, 0, 0, 5, 4), cyl(65, 20, 35, 0, 0, 5, 4)]
    tank = less(box(0, 0, 0, 80, 40, 40), box(5, 5, 5, 70, 30, 30), *walls, *ports)
    half = less(cyl(0, 20, 20, 39.95, 0, 0, 5), cyl(0, 20, 20, 39.95, 0, 0, 4))
    other = less(cyl(40.05, 20, 20, 39.95, 0, 0, 5), cyl(40.05, 20, 20, 39.95, 0, 0, 4))
    float_ = [box(35, 15, 8, 10, 10, 4)]
    shell = less(box(5, 5, 5, 70, 30, 30), cyl(5, 20, 20, 70, 0, 0, 5), box(35, 15, 8, 10, 10, 4))
    shell += [cyl(15, 20, 35, 0, 0, 5, 4), cyl(65, 20, 35, 0, 0, 5, 4)]
    parts = {"tank": tank, "pipe_left": half, "pipe_right": other, "float": float_}
    return parts, {"shell": shell, "tube": [cyl(0, 20, 20, 80, 0, 0, 4)]}


def seat_valve():
    """A plug that sits in a conical seat and parts two chambers."""
    below = [cyl(15, 15, 0, 0, 0, 10, 6)]
    above = [cyl(15, 15, 16, 0, 0, 14, 12)]
    cone = (3, occ.addCone(15, 15, 10, 0, 0, 6, 6, 12))
    body = less(box(0, 0, 0, 30, 30, 30), *occ.copy(below + above), cone)
    plug = [(3, occ.addCone(15, 15, 11, 0, 0, 4, 7, 11))]
    low = occ.fuse(below, [(3, occ.addCone(15, 15, 10, 0, 0, 1, 6, 7))])[0]
    high = occ.fuse(above, [(3, occ.addCone(15, 15, 15, 0, 0, 1, 11, 12))])[0]
    return {"body": body, "plug": plug}, {"below": low, "above": high}


def ball_valve():
    """An open ball valve: the ball touches its housing on a sphere all
    round but where the channel passes."""
    body = less(
        box(0, 0, 0, 40, 30, 30),
        (3, occ.addSphere(20, 15, 15, 10)),
        cyl(0, 15, 15, 40, 0, 0, 5),
    )
    ball = less((3, occ.addSphere(20, 15, 15, 10)), cyl(0, 15, 15, 40, 0, 0, 5))
    return {"body": body, "ball": ball}, {"channel": [cyl(0, 15, 15, 40, 0, 0, 5)]}


for f in (loose_pipe, seat_valve, ball_valve):
    save(f.__name__, f)
