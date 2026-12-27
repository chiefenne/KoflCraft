#!/usr/bin/env python3
"""Everyday CAD shapes that need every way the tessellator lays a face out.

    python3 make.py OUT_DIR

Needs the Python package gmsh (written with 4.15.2, which uses Open CASCADE).
It is run as a separate program to make these files only; no code of either
is part of KoflCraft. Prints each shape's volume in cubic millimetres.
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
    build()
    occ.synchronize()
    path = f"{out}/{name}.step"
    gmsh.write(path)
    volume = sum(occ.getMass(d, t) for d, t in occ.getEntities(3))
    gmsh.finalize()
    text = open(path).read()
    # the time of writing and the path are no part of the shape
    text = re.sub(r"FILE_NAME\('[^']*','[^']*'", f"FILE_NAME('{name}','2026-12-23T00:00:00'", text)
    open(path, "w").write(text)
    print(f"{name} {volume:.6f}")


def cut(a, *tools):
    occ.cut([(3, a)], [(3, t) for t in tools])


def capsule():
    a = occ.addCylinder(0, 0, 0, 0, 0, 30, 8)
    occ.fuse([(3, a)], [(3, occ.addSphere(0, 0, z, 8)) for z in (0, 30)])


def box_with_bubble():
    cut(occ.addBox(0, 0, 0, 40, 40, 40), occ.addSphere(20, 20, 20, 8))


def corner_fillet():
    b = occ.addBox(0, 0, 0, 30, 20, 10)
    occ.fillet([b], [1, 3, 9, 5, 4, 10], [4])


def sphere_dent():
    cut(occ.addSphere(0, 0, 0, 10), occ.addCylinder(0, 3, 0, 0, 40, 5, 3))


def sphere_bore():
    cut(occ.addSphere(0, 0, 0, 10), occ.addCylinder(-20, 0, 0, 40, 0, 0, 3))


def torus_holes():
    cut(
        occ.addTorus(0, 0, 0, 20, 5),
        occ.addCylinder(20, 0, 0, 0, 0, 20, 2),
        occ.addCylinder(-18, 3, 0, -20, 0, 3, 1.5),
    )


def perforated_tube():
    # two staggered rows of windows: no straight line along the tube misses them
    holes = []
    for row in range(2):
        for k in range(3):
            hole = occ.addBox(0, -7, 4 + 14 * row, 20, 14, 10)
            occ.rotate([(3, hole)], 0, 0, 0, 0, 0, 1, (k + 0.5 * row) * 2 * math.pi / 3)
            holes.append(hole)
    cut(
        occ.addCylinder(0, 0, 0, 0, 0, 32, 10),
        occ.addCylinder(0, 0, -1, 0, 0, 34, 9),
        *holes,
    )


def spindle():
    # a profile that meets its axis at two sharp tips
    p = [occ.addPoint(*x) for x in [(0, 0, 0), (5, 0, 10), (6, 0, 18), (0, 0, 35)]]
    loop = occ.addCurveLoop([occ.addSpline(p), occ.addLine(p[-1], p[0])])
    f = occ.addPlaneSurface([loop])
    occ.revolve([(2, f)], 0, 0, 0, 0, 0, 1, 2 * math.pi)
    occ.remove([(2, f)])


save("sphere", lambda: occ.addSphere(0, 0, 0, 10))
save("hemisphere", lambda: occ.addSphere(0, 0, 0, 10, -1, 0, math.pi / 2))
save("cone_tip", lambda: occ.addCone(0, 0, 0, 0, 0, 20, 10, 0))
save("torus", lambda: occ.addTorus(0, 0, 0, 20, 5))
save("disc", lambda: occ.addCylinder(0, 0, 0, 0, 0, 2, 50))
save("capsule", capsule)
save("box_with_bubble", box_with_bubble)
save("corner_fillet", corner_fillet)
save("sphere_dent", sphere_dent)
save("sphere_bore", sphere_bore)
save("torus_holes", torus_holes)
save("perforated_tube", perforated_tube)
save("spindle", spindle)
