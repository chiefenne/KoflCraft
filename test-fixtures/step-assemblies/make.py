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
out = sys.argv[1] if __name__ == "__main__" else "."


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


def join(*a):
    """Several solids as one."""
    return occ.fuse(list(a[0]), [d for x in a[1:] for d in x])[0]


def quad(*corners):
    """A flat cap with four corners."""
    points = [occ.addPoint(*c) for c in corners]
    lines = [occ.addLine(points[i], points[(i + 1) % 4]) for i in range(4)]
    return (2, occ.addPlaneSurface([occ.addCurveLoop(lines)]))


def flanges_with_gasket():
    """Two pipes with flanges and a thin gasket between them: three solids
    stacked on ring faces, and one fluid that wets all three along one
    cylinder."""
    parts = {
        "pipe_a": join(tube(0, 30, 10, 8), tube(25, 5, 20, 10)),
        "gasket": tube(30, 2, 20, 8),
        "pipe_b": join(tube(32, 30, 10, 8), tube(32, 5, 20, 10)),
    }
    caps = {"water_inlet": disc(0, 0, 0, 8), "water_outlet": disc(0, 0, 62, 8)}
    return parts, caps, {"water": [cyl(0, 0, 0, 0, 0, 62, 8)]}


def finned_tube():
    """A tube with three thin fins across a duct of air, water inside the
    tube: two fluids, a tube through two walls, and fins that touch the
    tube on its cylinder and the air on both sides."""
    duct = less(
        box(-30, -20, 0, 60, 40, 50),
        box(-30, -17, 3, 60, 34, 44),
        cyl(0, 0, 0, 0, 0, 50, 8),
    )
    parts = {"duct": duct, "tube": tube(-5, 60, 8, 6)}
    for k, z in enumerate((14, 24, 34), 1):
        parts[f"fin_{k}"] = tube(z, 1.5, 15, 8)
    caps = {
        "air_inlet": quad((-30, -17, 3), (-30, 17, 3), (-30, 17, 47), (-30, -17, 47)),
        "air_outlet": quad((30, -17, 3), (30, 17, 3), (30, 17, 47), (30, -17, 47)),
        "water_inlet": disc(0, 0, -5, 6),
        "water_outlet": disc(0, 0, 55, 6),
    }
    air = less(
        box(-30, -17, 3, 60, 34, 44),
        cyl(0, 0, 3, 0, 0, 44, 8),
        *[cyl(0, 0, z, 0, 0, 1.5, 15) for z in (14, 24, 34)],
    )
    return parts, caps, {"air": air, "water": [cyl(0, 0, -5, 0, 0, 60, 6)]}


def valve(seated=False):
    """A lifted plug over a conical seat in a valve body, the outlet
    through a side bore: cones, a bore that meets a chamber from the side,
    a stem in its guide, and a fluid that wets body and plug. `seated`:
    the plug lies on the seat (the seat is the cone r = z - 14)."""

    def bore():
        return join(
            [cyl(0, 0, 0, 0, 0, 20, 6)],
            [(3, occ.addCone(0, 0, 20, 0, 0, 6, 6, 12))],
            [cyl(0, 0, 26, 0, 0, 19, 12)],
            [cyl(0, 0, 36, 20, 0, 0, 5)],
        )

    def plug(top):
        z, low, high = (21, 7, 10) if seated else (23, 4, 9)
        end = z + high - low
        return join(
            [(3, occ.addCone(0, 0, z, 0, 0, end - z, low, high))],
            [cyl(0, 0, end, 0, 0, top - end, 3)],
        )

    body = less(box(-20, -20, 0, 40, 40, 60), *bore(), cyl(0, 0, 45, 0, 0, 15, 3))
    parts = {"body": body, "plug": plug(60)}
    caps = {
        "water_inlet": disc(0, 0, 0, 6),
        "water_outlet": (2, occ.addDisk(20, 0, 36, 5, 5, zAxis=[1, 0, 0])),
    }
    return parts, caps, {"water": less(bore()[0], *plug(45))}


def valve_closed():
    """The valve with its plug on the seat: the contact is a band of a
    cone, and the water is two spaces (`water` below the plug, `water_2`
    above it) that end in wedges of 45 degrees between plug and seat."""
    return valve(seated=True)


def tee():
    """A main pipe with a branch: two bores that cross, two solids that
    touch on a saddle-shaped band of a cylinder, and one fluid with three
    openings."""
    main = less(
        cyl(-30, 0, 0, 60, 0, 0, 10), cyl(-30, 0, 0, 60, 0, 0, 8), cyl(0, 0, 0, 0, 0, 30, 6)
    )
    branch = less(
        cyl(0, 0, 0, 0, 0, 30, 8), cyl(0, 0, 0, 0, 0, 30, 6), cyl(-30, 0, 0, 60, 0, 0, 10)
    )
    caps = {
        "water_inlet": (2, occ.addDisk(-30, 0, 0, 8, 8, zAxis=[1, 0, 0])),
        "water_outlet_a": (2, occ.addDisk(30, 0, 0, 8, 8, zAxis=[1, 0, 0])),
        "water_outlet_b": disc(0, 0, 30, 6),
    }
    water = join([cyl(-30, 0, 0, 60, 0, 0, 8)], [cyl(0, 0, 0, 0, 0, 30, 6)])
    return {"main": main, "branch": branch}, caps, {"water": water}


def ball_in_socket():
    """A ball half in a round socket of a block: a contact on a sphere
    that the ball's own face covers all round (the kernel writes a whole
    sphere as a face without an edge)."""
    block = less(box(-15, -15, 0, 30, 30, 12), (3, occ.addSphere(0, 0, 12, 8)))
    return {"block": block, "ball": [(3, occ.addSphere(0, 0, 12, 8))]}, {}, {}


def ball(x=0.0, y=0.0, z=0.0, r=8.0):
    return (3, occ.addSphere(x, y, z, r))


def ball_valve(across=False):
    """A ball with a bore in the round seat of a valve body, its bore in
    line with the body's: body and ball touch on the whole sphere less the
    two ends of the bore, and the water runs through both. The bore meets
    the seam of the ball's sphere, which ends at the two poles inside the
    face. `across`: the ball is turned by a quarter, its bore is shut by
    the body."""
    body = less(box(-15, -12, -12, 30, 24, 24), ball(), cyl(-15, 0, 0, 30, 0, 0, 3))
    bore = cyl(0, -10, 0, 0, 20, 0, 3) if across else cyl(-10, 0, 0, 20, 0, 0, 3)
    caps = {
        "water_inlet": (2, occ.addDisk(-15, 0, 0, 3, 3, zAxis=[1, 0, 0])),
        "water_outlet": (2, occ.addDisk(15, 0, 0, 3, 3, zAxis=[1, 0, 0])),
    }
    water = cyl(-15, 0, 0, 30, 0, 0, 3)
    water = less(water, ball()) if across else [water]
    return {"body": body, "ball": less(ball(), bore)}, caps, {"water": water}


def ball_valve_closed():
    """The ball valve shut: the water is two spaces that end at the ball
    (`water`, `water_2`), and the bore of the ball is a closed space of
    its own between ball and body (`space_3`)."""
    return ball_valve(across=True)


def ball_between_sockets():
    """A ball held between two blocks with round sockets, 4 mm apart: two
    contacts on one sphere and a bare band between them."""
    low = less(box(-12, -12, -10, 24, 24, 8), ball())
    high = less(box(-12, -12, 2, 24, 24, 8), ball())
    return {"low": low, "high": high, "ball": [ball()]}, {}, {}


def round_pin_in_hole():
    """A pin with a round end in a blind hole with a round bottom: a
    contact on a cylinder that runs on into a contact on half a sphere."""

    def pin(top):
        return join([cyl(0, 0, 0, 0, 0, top, 5)], [ball(0, 0, 0, 5)])

    block = less(box(-12, -12, -10, 24, 24, 20), *pin(10))
    return {"block": block, "pin": pin(16)}, {}, {}


new = (
    flanges_with_gasket,
    finned_tube,
    valve,
    valve_closed,
    tee,
    ball_in_socket,
    ball_valve,
    ball_valve_closed,
    ball_between_sockets,
    round_pin_in_hole,
)
for f in () if __name__ != "__main__" else (
    shaft_in_sleeve,
    collar_on_shaft,
    l_bracket,
    pipe,
    two_pipes,
    tube_in_block,
    tube_through_plate,
    two_tubes_in_block,
    *new,
):
    save(f.__name__, f)
