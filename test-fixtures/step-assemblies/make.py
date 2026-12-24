#!/usr/bin/env python3
"""Small assemblies with round parts, for the join of STEP bodies and the
multi-domain mesher (MD-06, MD-10, MD-21, MD-24): tubes, sleeves, pipes
with caps. The boxes of this folder are written by
`crates/mesh-step/tests/step_file.rs`; these are written by a CAD kernel,
as an export from a CAD system is.

    python3 make.py OUT_DIR

Needs the Python package gmsh (written with 5.0.0, which uses Open CASCADE
8.0). It is run as a separate program to make these files only; no code of
either is part of KoflCraft. Prints the volume of every part and of every
fluid in cubic millimetres, as the CAD kernel has them.
"""
import re
import sys

import gmsh

occ = gmsh.model.occ
out = sys.argv[1]


def save(name, build):
    gmsh.initialize(["-v", "1"])
    gmsh.model.add(name)
    parts, caps, fluids = build()
    lines = []
    for part, dims in parts.items():
        lines.append(f"{name} part {part} {sum(occ.getMass(d, t) for d, t in dims):.6f}")
    for what, dims in fluids.items():
        lines.append(f"{name} fluid {what} {sum(occ.getMass(d, t) for d, t in dims):.6f}")
        occ.remove(dims, recursive=True)
    occ.synchronize()
    solids = occ.getEntities(3)
    assert solids == [d for p in parts.values() for d in p], (name, solids, parts)
    assert all(len(p) == 1 for p in parts.values()), (name, parts)
    walls = {t for _, t in gmsh.model.getBoundary(solids, oriented=False)}
    free = [d for d in occ.getEntities(2) if d[1] not in walls]
    assert free == list(caps.values()), (name, free, caps)
    path = f"{out}/{name}.step"
    gmsh.write(path)
    gmsh.finalize()
    # after the kernel's own messages
    print("\n".join(lines), flush=True)
    text = open(path).read()
    # the time of writing and the path are no part of the shape
    text = re.sub(r"FILE_NAME\('[^']*','[^']*'", f"FILE_NAME('{name}','2026-12-24T00:00:00'", text)
    # the bodies get their names; the CAD kernel numbers them from 1, the
    # solids first and the caps (faces of no solid) after them
    for k, body in enumerate([*parts, *caps], 1):
        text = re.sub(rf"'Open CASCADE STEP translator [0-9.]+ \d+\.{k}'", f"'{body}'", text)
    text = re.sub(r"Open CASCADE STEP translator [0-9. ]*", name, text)
    open(path, "w").write(text)


def cyl(x, y, z, dx, dy, dz, r):
    return (3, occ.addCylinder(x, y, z, dx, dy, dz, r))


def box(x, y, z, dx, dy, dz):
    return (3, occ.addBox(x, y, z, dx, dy, dz))


def disc(x, y, z, r):
    """A flat cap across a bore along z."""
    return (2, occ.addDisk(x, y, z, r, r))


def less(a, *b):
    return occ.cut([a], list(b))[0]


def tube(z0, length, outer, inner, x=0.0, y=0.0):
    """A tube along z."""
    return less(cyl(x, y, z0, 0, 0, length, outer), cyl(x, y, z0, 0, 0, length, inner))


def shaft_in_sleeve():
    """A shaft that fills its sleeve: a contact on a whole cylinder, no
    fluid."""
    parts = {"sleeve": tube(0, 40, 10, 6), "shaft": [cyl(0, 0, 0, 0, 0, 40, 6)]}
    return parts, {}, {}


def collar_on_shaft():
    """A short collar round the middle of a longer shaft: the two rims of
    the contact lie inside the shaft's cylinder."""
    parts = {"shaft": [cyl(0, 0, 0, 0, 0, 40, 6)], "collar": tube(12, 16, 10, 6)}
    return parts, {}, {}


def l_bracket():
    """A block in the corner of an L-shaped bracket: a contact on two
    planes that meet in an edge."""
    bracket = less(box(0, 0, 0, 30, 30, 20), box(10, 10, 0, 20, 20, 20))
    parts = {"bracket": bracket, "block": [box(10, 10, 0, 20, 20, 20)]}
    return parts, {}, {}


def pipe():
    """A pipe with a cap on each end: one fluid in a round bore."""
    parts = {"pipe": tube(0, 60, 10, 8)}
    caps = {"water_inlet": disc(0, 0, 0, 8), "water_outlet": disc(0, 0, 60, 8)}
    return parts, caps, {"water": [cyl(0, 0, 0, 0, 0, 60, 8)]}


def two_pipes():
    """Two pipes end to end with one fluid through both: a contact on a
    ring, and a fluid that wets two solids along one cylinder."""
    parts = {"pipe_a": tube(0, 30, 10, 8), "pipe_b": tube(30, 30, 10, 8)}
    caps = {"water_inlet": disc(0, 0, 0, 8), "water_outlet": disc(0, 0, 60, 8)}
    return parts, caps, {"water": [cyl(0, 0, 0, 0, 0, 60, 8)]}


def tube_in_block():
    """A tube in the bore of a block, water inside: solid, tube wall and
    fluid nested on two cylinders."""
    block = less(box(-20, -20, 0, 40, 40, 50), cyl(0, 0, 0, 0, 0, 50, 10))
    parts = {"block": block, "tube": tube(0, 50, 10, 8)}
    caps = {"water_inlet": disc(0, 0, 0, 8), "water_outlet": disc(0, 0, 50, 8)}
    return parts, caps, {"water": [cyl(0, 0, 0, 0, 0, 50, 8)]}


def tube_through_plate():
    """A thin-walled tube through a thin plate, as a tube in a baffle: the
    tube stands out on both sides, and both parts can be swept."""
    plate = less(box(-20, -20, 18, 40, 40, 4), cyl(0, 0, 18, 0, 0, 4, 8))
    parts = {"plate": plate, "tube": tube(0, 40, 8, 7)}
    caps = {"water_inlet": disc(0, 0, 0, 7), "water_outlet": disc(0, 0, 40, 7)}
    return parts, caps, {"water": [cyl(0, 0, 0, 0, 0, 40, 7)]}


def two_tubes_in_block():
    """Two tubes with their own fluids through one block: two fluids that
    never meet, as the two sides of a heat exchanger."""
    block = less(
        box(-30, -15, 0, 60, 30, 40),
        cyl(-14, 0, 0, 0, 0, 40, 8),
        cyl(14, 0, 0, 0, 0, 40, 8),
    )
    parts = {
        "block": block,
        "tube_hot": tube(0, 40, 8, 6, x=-14),
        "tube_cold": tube(0, 40, 8, 6, x=14),
    }
    caps = {
        "hot_inlet": disc(-14, 0, 0, 6),
        "hot_outlet": disc(-14, 0, 40, 6),
        "cold_inlet": disc(14, 0, 0, 6),
        "cold_outlet": disc(14, 0, 40, 6),
    }
    fluids = {"hot": [cyl(-14, 0, 0, 0, 0, 40, 6)], "cold": [cyl(14, 0, 0, 0, 0, 40, 6)]}
    return parts, caps, fluids


for f in (
    shaft_in_sleeve,
    collar_on_shaft,
    l_bracket,
    pipe,
    two_pipes,
    tube_in_block,
    tube_through_plate,
    two_tubes_in_block,
):
    save(f.__name__, f)
