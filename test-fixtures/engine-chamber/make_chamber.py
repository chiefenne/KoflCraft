#!/usr/bin/env python3
"""A closed chamber with a piston and an offset valve as an ASCII STL with
its patch map: the generated test geometry of stage KE2 (node weights and
epochs for any geometry).

    python3 make_chamber.py OUT.stl [--height H] [--lift L] [--cylinder] [--flat]

Lengths in metres. The x axis is the axis of the cylinder: the flat head
lies in x = 0, the piston in x = H. A port (a short pipe) leaves the head
towards -x, off the cylinder axis; a valve stem runs along the port axis
and carries the valve head. The port ends in a 45 degree seat cut into
the head; the valve carries the same cone, L lower (L = 0 would close it).
With --flat the valve is a flat disc L below the head and there is no
seat.
The top of the port is closed by the wall `port_roof` (the ring around
the stem is not an opening `kofl mesh` takes). Round walls are prisms:
every facet is a plane, parallel or normal to x, so a node that slides
along x stays in its facet. With --cylinder the port and the valve are
left out.

Patches: head, liner, piston, and with the valve valve_seat (not with
--flat), port_wall, port_roof, valve_stem, valve_head.
"""
import argparse
import hashlib
import json
import math

BORE = 0.086
VALVE_Y = 0.014          # the valve axis, off the cylinder axis
PORT_R, VALVE_R, STEM_R = 0.014, 0.017, 0.004
PORT_LENGTH, HEAD_THICKNESS = 0.030, 0.004
SEAT = VALVE_R - PORT_R  # the width of the 45 degree seat, along x and across
MARGIN = 0.0015          # the cylindrical edge of the valve below the seat
FILLET, N_FILLET = 0.003, 4  # the rounds where the stem meets the valve and the port roof
N_CYLINDER, N_VALVE, N_STEM = 64, 32, 32
N_STEM_FLAT = 16  # the stem of the flat valve of the first benchmark


def ring(radius, n, x, y0=0.0):
    """n points of a circle about (y0, 0) in the plane x, counter-clockwise seen from +x."""
    return [(x, y0 + radius * math.cos(2 * math.pi * k / n), radius * math.sin(2 * math.pi * k / n))
            for k in range(n)]


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def facing(tri, normal):
    """The triangle wound so that its normal points along `normal`."""
    a, b, c = tri
    return tri if dot(cross(sub(b, a), sub(c, a)), normal) > 0 else (a, c, b)


def disc(loop, normal):
    x = loop[0][0]
    centre = (x, sum(p[1] for p in loop) / len(loop), sum(p[2] for p in loop) / len(loop))
    return [facing((centre, loop[k], loop[(k + 1) % len(loop)]), normal) for k in range(len(loop))]


def between(outer, inner, normal):
    """The plane region between two convex loops, the inner one inside the outer one."""
    cy = sum(p[1] for p in inner) / len(inner)
    cz = sum(p[2] for p in inner) / len(inner)

    def order(loop):
        angles = [math.atan2(p[2] - cz, p[1] - cy) % (2 * math.pi) for p in loop]
        first = min(range(len(loop)), key=lambda k: angles[k])
        idx = [(first + k) % len(loop) for k in range(len(loop))]
        ang = [angles[k] for k in idx]
        for k in range(1, len(ang)):
            while ang[k] < ang[k - 1]:
                ang[k] += 2 * math.pi
        return [loop[k] for k in idx], ang

    o, oa = order(outer)
    i, ia = order(inner)
    n, m = len(o), len(i)
    oa.append(oa[0] + 2 * math.pi)
    ia.append(ia[0] + 2 * math.pi)
    tris, a, b = [], 0, 0
    while a < n or b < m:
        if b == m or (a < n and oa[a + 1] <= ia[b + 1]):
            tris.append(facing((o[a % n], o[(a + 1) % n], i[b % m]), normal))
            a += 1
        else:
            tris.append(facing((o[a % n], i[(b + 1) % m], i[b % m]), normal))
            b += 1
    return tris


def tube(lower, upper, outward):
    """The wall between two rings of the same count; outward: +1 away from the ring axis, -1 towards it."""
    n = len(lower)
    cy = sum(p[1] for p in lower) / n
    cz = sum(p[2] for p in lower) / n
    tris = []
    for k in range(n):
        a, b, c, d = lower[k], lower[(k + 1) % n], upper[(k + 1) % n], upper[k]
        mid = ((a[1] + b[1]) / 2 - cy, (a[2] + b[2]) / 2 - cz)
        normal = (0.0, outward * mid[0], outward * mid[1])
        tris.append(facing((a, b, c), normal))
        tris.append(facing((a, c, d), normal))
    return tris


def column(radius, n, x0, x1, y0, step=0.002):
    """The wall of a prism from x0 to x1 in rings about `step` apart (short
    facets: the wall remesh starts from triangles of about its size)."""
    count = max(1, round(abs(x1 - x0) / step))
    rings = [ring(radius, n, x0 + (x1 - x0) * k / count, y0) for k in range(count)]
    rings.append(ring(radius, n, x1, y0))
    return rings


def stack(rings, outward):
    return [t for k in range(len(rings) - 1) for t in tube(rings[k], rings[k + 1], outward)]


def chamber(height, lift, valve=True, seat=True):
    r = BORE / 2
    patches = {}
    top, bottom = ring(r, N_CYLINDER, 0.0), ring(r, N_CYLINDER, height)
    patches["liner"] = tube(top, bottom, +1)
    patches["piston"] = disc(bottom, (1.0, 0.0, 0.0))
    if not valve:
        patches["head"] = disc(top, (-1.0, 0.0, 0.0))
        return patches
    if not seat:
        port_exit, port_top = ring(PORT_R, N_VALVE, 0.0, VALVE_Y), ring(PORT_R, N_VALVE, -PORT_LENGTH, VALVE_Y)
        stem_top, stem_foot = ring(STEM_R, N_STEM_FLAT, -PORT_LENGTH, VALVE_Y), ring(STEM_R, N_STEM_FLAT, lift, VALVE_Y)
        rim_upper = ring(VALVE_R, N_VALVE, lift, VALVE_Y)
        rim_lower = ring(VALVE_R, N_VALVE, lift + HEAD_THICKNESS, VALVE_Y)
        patches["head"] = between(top, port_exit, (-1.0, 0.0, 0.0))
        patches["port_wall"] = tube(port_top, port_exit, +1)
        patches["port_roof"] = between(port_top, stem_top, (-1.0, 0.0, 0.0))
        patches["valve_stem"] = tube(stem_top, stem_foot, -1)
        patches["valve_head"] = (between(rim_upper, stem_foot, (1.0, 0.0, 0.0)) + tube(rim_upper, rim_lower, -1)
                                 + disc(rim_lower, (-1.0, 0.0, 0.0)))
        return patches
    # the seat: a 45 degree cone from the port (radius PORT_R, x = -SEAT)
    # to the head (radius VALVE_R, x = 0); the valve carries the same cone,
    # `lift` lower, so it closes on the seat at lift 0
    if lift <= 0.0:
        raise SystemExit("the lift must be positive (a closed valve splits the domain)")
    seat_top, seat_head = ring(PORT_R, N_VALVE, -SEAT, VALVE_Y), ring(VALVE_R, N_VALVE, 0.0, VALVE_Y)
    port_top = ring(PORT_R, N_VALVE, -PORT_LENGTH, VALVE_Y)
    face = lift - SEAT  # the flat top of the valve
    if face - FILLET <= -PORT_LENGTH + FILLET:
        raise SystemExit("the lift is too small for the stem between its two rounds")

    def round_(x_wall, sign):
        """The rings of a quarter round of radius FILLET between the stem
        and the wall x = x_wall (sign +1: the wall lies at larger x than the
        round), from the stem to the wall; a facet of the round is planar
        (two rings of the same count)."""
        rings = []
        for k in range(N_FILLET + 1):
            phi = 0.5 * math.pi * k / N_FILLET
            r = STEM_R + FILLET * (1.0 - math.cos(phi))
            x = x_wall - sign * FILLET * (1.0 - math.sin(phi))
            rings.append(ring(r, N_STEM, x, VALVE_Y))
        return rings

    valve_round = round_(face, +1)
    roof_round = round_(-PORT_LENGTH, -1)
    stem = column(STEM_R, N_STEM, -PORT_LENGTH + FILLET, face - FILLET, VALVE_Y)
    stem[0], stem[-1] = roof_round[0], valve_round[0]
    face_inner = ring(PORT_R, N_VALVE, face, VALVE_Y)
    face_outer = ring(VALVE_R, N_VALVE, lift, VALVE_Y)
    rim_lower = ring(VALVE_R, N_VALVE, lift + MARGIN, VALVE_Y)
    patches["head"] = between(top, seat_head, (-1.0, 0.0, 0.0))
    patches["valve_seat"] = tube(seat_top, seat_head, +1)
    patches["port_wall"] = stack(column(PORT_R, N_VALVE, -PORT_LENGTH, -SEAT, VALVE_Y), +1)
    patches["port_roof"] = between(port_top, roof_round[-1], (-1.0, 0.0, 0.0)) + stack(roof_round[::-1], -1)
    patches["valve_stem"] = stack(stem, -1)
    patches["valve_head"] = (stack(valve_round, -1) + between(face_inner, valve_round[-1], (1.0, 0.0, 0.0))
                             + tube(face_inner, face_outer, -1) + tube(face_outer, rim_lower, -1)
                             + disc(rim_lower, (-1.0, 0.0, 0.0)))
    return patches


def volume(patches):
    return sum(dot(a, cross(b, c)) for tris in patches.values() for a, b, c in tris) / 6.0


def write(path, patches, roles):
    lines = ["solid chamber"]
    facet_patch = []
    for index, (name, tris) in enumerate(patches.items()):
        for a, b, c in tris:
            n = cross(sub(b, a), sub(c, a))
            length = math.sqrt(dot(n, n))
            lines.append(f" facet normal {n[0] / length!r} {n[1] / length!r} {n[2] / length!r}")
            lines.append("  outer loop")
            for p in (a, b, c):
                lines.append(f"   vertex {p[0]!r} {p[1]!r} {p[2]!r}")
            lines.append("  endloop")
            lines.append(" endfacet")
            facet_patch.append(index)
    lines.append("endsolid chamber")
    data = ("\n".join(lines) + "\n").encode()
    with open(path, "wb") as out:
        out.write(data)
    patch_map = {
        "format": "koflcraft.patch-map",
        "format_version": "1.0",
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "facet_count": len(facet_patch),
        "patches": [{"name": name, "role": roles.get(name, "wall")} for name in patches],
        "facet_patch": facet_patch,
    }
    stem = path[:-4] if path.endswith(".stl") else path
    with open(stem + ".patches.json", "w") as out:
        json.dump(patch_map, out)
        out.write("\n")
    return len(facet_patch)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out")
    parser.add_argument("--height", type=float, default=0.040, help="head to piston")
    parser.add_argument("--lift", type=float, default=0.008, help="head to valve head")
    parser.add_argument("--cylinder", action="store_true", help="no port and no valve")
    parser.add_argument("--flat", action="store_true", help="a flat valve without seat (the first benchmark)")
    args = parser.parse_args()
    patches = chamber(args.height, args.lift, not args.cylinder, not args.flat)
    facets = write(args.out, patches, {})
    print(f"{args.out}: {facets} facets, volume {volume(patches):.6e} m3, patches {', '.join(patches)}")


if __name__ == "__main__":
    main()
