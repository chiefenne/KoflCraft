"""Block topologies of the B0/B1 smoother benchmark that no template makes.

Writes four `koflcraft.block-topology` files next to this script:

- `cylinder_duct.json`: a cylinder of diameter 1 between two duct walls
  (2D, one cell in span), an O-ring of four blocks around the cylinder
  inside an H-grid of eight blocks.
- `square_to_round.json`: a square duct of side 1 that turns into a round
  pipe of diameter 1 (O-grid of five blocks per section, four sections).
- `tee.json`: a round T-junction, main pipe of radius 0.5 along x, branch
  of radius 0.35 along +y. The skeleton of square core boxes (main and
  branch) is wrapped by ring blocks out to the walls; the rings of the
  main pipe and of the branch meet on the intersection curve of the two
  cylinders (29 blocks).
- `pent_roof.json` + `pent_roof.stl`: a chamber under a pent roof whose
  ridge (a crease inside the one roof patch of the STL) bows 0.08 above
  the straight block edge between its ends (2 blocks).

Run: python3 test-fixtures/block-bench/make_cases.py
Provenance (LIC-10): written for KoflCraft by its contributors, MIT like
the repository; analytic geometry, no tool, no third-party data.
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


class Topology:
    def __init__(self):
        self.vertices = []
        self.names = {}
        self.edges = []
        self.blocks = []
        self.patches = {}
        self.surfaces = {}

    def v(self, name, p=None):
        if p is None:
            return self.names[name]
        if name in self.names:
            raise ValueError(f"vertex {name} twice")
        self.names[name] = len(self.vertices)
        self.vertices.append([round(c, 12) for c in p])
        return self.names[name]

    def p(self, name):
        return self.vertices[self.names[name]]

    def edge(self, a, b, curve=None, dist=None):
        e = {"vertices": [self.v(a), self.v(b)]}
        if curve is not None:
            e["curve"] = curve
        if dist is not None:
            e["distribution"] = dist
        self.edges.append(e)

    def block(self, bottom, top, count):
        """bottom and top: four names each, top[i] above bottom[i].
        count(a, b) gives the cells of the edge between two names."""
        ids = [self.v(n) for n in bottom + top]
        p = [self.vertices[i] for i in ids]
        sub = lambda a, b: [a[k] - b[k] for k in range(3)]
        cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
        dot = lambda a, b: sum(a[k] * b[k] for k in range(3))
        ei, ej, ek = sub(p[1], p[0]), sub(p[3], p[0]), sub(p[4], p[0])
        names = bottom + top
        if dot(cross(ei, ej), ek) < 0:
            names = [bottom[0], bottom[3], bottom[2], bottom[1], top[0], top[3], top[2], top[1]]
            ids = [self.v(n) for n in names]
        cells = [count(names[0], names[1]), count(names[0], names[3]), count(names[0], names[4])]
        self.blocks.append({"vertices": ids, "cells": cells})

    def face(self, patch, names):
        self.patches.setdefault(patch, []).append([self.v(n) for n in names])

    def surface_face(self, surface, names):
        self.surfaces[surface][1].append([self.v(n) for n in names])

    def write(self, path, roles):
        out = {
            "format": "koflcraft.block-topology",
            "format_version": "1.0",
            "vertices": self.vertices,
            "edges": self.edges,
            "blocks": self.blocks,
            "patches": [
                dict({"name": n, "faces": f}, **({"role": roles[n]} if n in roles else {}))
                for n, f in self.patches.items()
            ],
        }
        if self.surfaces:
            out["surfaces"] = [
                {"name": n, "shape": s, "faces": f} for n, (s, f) in self.surfaces.items()
            ]
        with open(path, "w") as f:
            json.dump(out, f, indent=1)
            f.write("\n")


def spline(points):
    return {"kind": "spline", "through": [[round(c, 12) for c in q] for q in points]}


def arc(q):
    return {"kind": "arc", "through": [round(c, 12) for c in q]}


# ---------------------------------------------------------------- cylinder
def cylinder_duct():
    t = Topology()
    R, box, H, x0, x1, span = 0.5, 1.5, 2.0, -4.0, 10.0, 0.1
    h_cyl, h_duct = 0.004, 0.004
    NC, NR, NUP, NDN, NROW = 20, 24, 20, 50, 12
    xs = [x0, -box, box, x1]
    ys = [-H, -box, box, H]
    for z, zn in [(0.0, "a"), (span, "b")]:
        for i, x in enumerate(xs):
            for j, y in enumerate(ys):
                t.v(f"g{i}{j}{zn}", [x, y, z])
        for k, ang in enumerate([225, 315, 45, 135]):
            a = math.radians(ang)
            t.v(f"c{k}{zn}", [R * math.cos(a), R * math.sin(a), z])
    corner = {0: "g11", 1: "g21", 2: "g22", 3: "g12"}

    def count(a, b):
        if a[-1] != b[-1]:
            return 1
        a, b = a[:-1], b[:-1]
        if (a[0] == "c") != (b[0] == "c"):
            return NR
        if a[0] == "c" and b[0] == "c":
            return NC
        i, j = sorted([int(a[1]), int(b[1])]), sorted([int(a[2]), int(b[2])])
        if i[0] != i[1]:
            return {0: NUP, 1: NC, 2: NDN}[i[0]]
        return {0: NROW, 1: NC, 2: NROW}[j[0]]

    for i in range(3):
        for j in range(3):
            if i == 1 and j == 1:
                continue
            q = [f"g{i}{j}", f"g{i+1}{j}", f"g{i+1}{j+1}", f"g{i}{j+1}"]
            t.block([n + "a" for n in q], [n + "b" for n in q], count)
    t.surfaces["cylinder"] = ({"kind": "cylinder", "point": [0, 0, 0], "axis": [0, 0, 1], "radius": R}, [])
    for k in range(4):
        q = [f"c{k}", f"c{(k+1)%4}", corner[(k + 1) % 4], corner[k]]
        t.block([n + "a" for n in q], [n + "b" for n in q], count)
        t.face("cylinder_wall", [f"c{k}a", f"c{(k+1)%4}a", f"c{(k+1)%4}b", f"c{k}b"])
        t.surface_face("cylinder", [f"c{k}a", f"c{(k+1)%4}a", f"c{(k+1)%4}b", f"c{k}b"])
    for zn in "ab":
        for k in range(4):
            a0 = math.radians([225, 315, 45, 135][k] + 45)
            t.edge(f"c{k}{zn}", f"c{(k+1)%4}{zn}", arc([R * math.cos(a0), R * math.sin(a0), 0.0 if zn == "a" else span]))
            t.edge(f"c{k}{zn}", f"{corner[k]}{zn}", dist={"law": "geometric", "first": h_cyl})
        for i in range(4):
            t.edge(f"g{i}0{zn}", f"g{i}1{zn}", dist={"law": "geometric", "first": h_duct})
            t.edge(f"g{i}3{zn}", f"g{i}2{zn}", dist={"law": "geometric", "first": h_duct})
    for i in range(3):
        for j, name in [(0, "duct_wall"), (3, "duct_wall")]:
            t.face(name, [f"g{i}{j}a", f"g{i+1}{j}a", f"g{i+1}{j}b", f"g{i}{j}b"])
    for j in range(3):
        t.face("inlet", [f"g0{j}a", f"g0{j+1}a", f"g0{j+1}b", f"g0{j}b"])
        t.face("outlet", [f"g3{j}a", f"g3{j+1}a", f"g3{j+1}b", f"g3{j}b"])
    for zn, name in [("a", "symmetry_front"), ("b", "symmetry_back")]:
        for i in range(3):
            for j in range(3):
                if i == 1 and j == 1:
                    continue
                t.face(name, [f"g{i}{j}{zn}", f"g{i+1}{j}{zn}", f"g{i+1}{j+1}{zn}", f"g{i}{j+1}{zn}"])
        for k in range(4):
            t.face(name, [f"c{k}{zn}", f"c{(k+1)%4}{zn}", f"{corner[(k+1)%4]}{zn}", f"{corner[k]}{zn}"])
    t.write(os.path.join(HERE, "cylinder_duct.json"), {})


# ---------------------------------------------------------- square to round
def rounded_square(a, rho, theta):
    c, s = math.cos(theta), math.sin(theta)
    ca, sa = abs(c), abs(s)
    big, small = (ca, sa) if ca >= sa else (sa, ca)
    t_side = a / big
    if t_side * small <= a - rho:
        r = t_side
    else:
        k = a - rho
        b = k * (ca + sa)
        r = b + math.sqrt(max(b * b - 2 * k * k + rho * rho, 0.0))
    return r * c, r * s


def square_to_round():
    t = Topology()
    a, c, h = 0.5, 0.2, 0.003
    stations = [0.0, 2.0, 3.0, 4.0, 6.0]
    NX = [16, 10, 10, 16]
    NC, NR = 12, 16
    corners = [45, 135, 225, 315]

    def rho(x):
        u = min(max((x - 2.0) / 2.0, 0.0), 1.0)
        return a * u * u * (3 - 2 * u)

    def wall(x, deg):
        y, z = rounded_square(a, rho(x), math.radians(deg))
        return [x, y, z]

    for s, x in enumerate(stations):
        for k, deg in enumerate(corners):
            th = math.radians(deg)
            t.v(f"s{s}{k}", [x, c * math.sqrt(2) * math.cos(th), c * math.sqrt(2) * math.sin(th)])
            t.v(f"w{s}{k}", wall(x, deg))

    def count(p, q):
        if p[1] != q[1]:
            return NX[min(int(p[1]), int(q[1]))]
        if p[0] != q[0]:
            return NR
        return NC

    for s in range(4):
        core = [f"s{s}{k}" for k in range(4)]
        t.block(core, [n.replace(f"s{s}", f"s{s+1}") for n in core], count)
        for k in range(4):
            q = [f"s{s}{k}", f"w{s}{k}", f"w{s}{(k+1)%4}", f"s{s}{(k+1)%4}"]
            t.block(q, [n[0] + str(s + 1) + n[2] for n in q], count)
            t.face("wall", [f"w{s}{k}", f"w{s}{(k+1)%4}", f"w{s+1}{(k+1)%4}", f"w{s+1}{k}"])
    for s in [0, 4]:
        name = "inlet" if s == 0 else "outlet"
        t.face(name, [f"s{s}{k}" for k in range(4)])
        for k in range(4):
            t.face(name, [f"s{s}{k}", f"w{s}{k}", f"w{s}{(k+1)%4}", f"s{s}{(k+1)%4}"])
    for s, x in enumerate(stations):
        for k in range(4):
            t.edge(f"s{s}{k}", f"w{s}{k}", dist={"law": "geometric", "last": h})
            d0 = corners[k]
            if rho(x) > 0:
                pts = [wall(x, d0 + 90 * f / 8) for f in range(1, 8)]
                t.edge(f"w{s}{k}", f"w{s}{(k+1)%4}", spline(pts))
    for s in [1, 2]:
        for k in range(4):
            x0, x1 = stations[s], stations[s + 1]
            pts = [wall(x0 + (x1 - x0) * f / 8, corners[k]) for f in range(1, 8)]
            t.edge(f"w{s}{k}", f"w{s+1}{k}", spline(pts))
    t.surfaces["pipe"] = ({"kind": "cylinder", "point": [0, 0, 0], "axis": [1, 0, 0], "radius": a}, [])
    for k in range(4):
        t.surface_face("pipe", [f"w3{k}", f"w3{(k+1)%4}", f"w4{(k+1)%4}", f"w4{k}"])
    t.write(os.path.join(HERE, "square_to_round.json"), {})


# --------------------------------------------------------------------- tee
def tee():
    t = Topology()
    R, r, c, h = 0.5, 0.35, 0.15, 0.003
    L, Lt, Lb = 2.0, 0.8, 1.5
    NR, NC, NIN, NTR, NB = 14, 12, 14, 10, 18
    # corner k of a main cross-section at angle th about x (y = R cos th, z = R sin th)
    mth = [45, 135, 225, 315]  # degrees, k = 0..3: (+y+z), (-y+z), (-y-z), (+y-z)

    def mwall(x, deg):
        a = math.radians(deg)
        return [x, R * math.cos(a), R * math.sin(a)]

    def mskel(x, k):
        a = math.radians(mth[k])
        return [x, c * math.sqrt(2) * math.cos(a), c * math.sqrt(2) * math.sin(a)]

    def inter(phi):
        """Intersection of the two cylinders at branch angle phi (deg):
        x = r cos phi, z = r sin phi."""
        a = math.radians(phi)
        x, z = r * math.cos(a), r * math.sin(a)
        return [x, math.sqrt(R * R - z * z), z]

    # stations: 0 x=-L, 1 x=-Lt, 2 x=-c (junction -), 3 x=+c, 4 x=Lt, 5 x=L
    xs = {0: -L, 1: -Lt, 2: -c, 3: c, 4: Lt, 5: L}
    for s in [0, 1, 4, 5]:
        for k in range(4):
            t.v(f"S{s}{k}", mskel(xs[s], k))
            t.v(f"W{s}{k}", mwall(xs[s], mth[k]))
    # junction: skeleton cube corners; wall corners: top ones are the
    # intersection points, bottom ones on the main wall at x = -/+c
    for s in [2, 3]:
        sx = -1 if s == 2 else 1
        for k in range(4):
            t.v(f"S{s}{k}", mskel(xs[s], k))
        # k = 0 (+y+z), 3 (+y-z): intersection at phi with x sign sx, z sign
        t.v(f"W{s}0", inter(45 if sx > 0 else 135))
        t.v(f"W{s}3", inter(-45 if sx > 0 else 225))
        t.v(f"W{s}1", mwall(xs[s], 135))
        t.v(f"W{s}2", mwall(xs[s], 225))
    # branch top (y = Lb): skeleton and wall above the junction corners
    for s in [2, 3]:
        for k in [0, 3]:
            p = t.p(f"S{s}{k}")
            t.v(f"T{s}{k}", [p[0], Lb, p[2]])
            q = t.p(f"W{s}{k}")
            t.v(f"U{s}{k}", [q[0], Lb, q[2]])

    sections = {(0, 1): NIN, (1, 2): NTR, (2, 3): NC, (3, 4): NTR, (4, 5): NIN}

    def station(n):
        return int(n[1])

    def count(a, b):
        fa, fb = a[0], b[0]
        if fa in "TU" or fb in "TU":
            if (fa in "TU") != (fb in "TU"):
                return NB
            return NC if a[0] == b[0] else NR
        if (fa == "S") != (fb == "S"):
            return NR
        sa, sb = sorted([station(a), station(b)])
        if sa == sb:
            return NC
        return sections[(sa, sb)]

    for s in range(5):
        S = [f"S{s}{k}" for k in range(4)]
        S2 = [f"S{s+1}{k}" for k in range(4)]
        t.block(S, S2, count)
        for k in range(4):
            if s == 2 and k == 3:
                continue  # the top of the junction cube is the branch
            q = [f"S{s}{k}", f"W{s}{k}", f"W{s}{(k+1)%4}", f"S{s}{(k+1)%4}"]
            q2 = [n[0] + str(s + 1) + n[2] for n in q]
            t.block(q, q2, count)
    # branch: core and four rings from the junction (y = c / intersection) up
    core = ["S20", "S30", "S33", "S23"]
    t.block(core, ["T20", "T30", "T33", "T23"], count)
    ring = [("S20", "W20", "W30", "S30"), ("S30", "W30", "W33", "S33"),
            ("S33", "W33", "W23", "S23"), ("S23", "W23", "W20", "S20")]
    up = {"S": "T", "W": "U"}
    for q in ring:
        t.block(list(q), [up[n[0]] + n[1:] for n in q], count)

    # patches
    t.face("inlet", ["S00", "S01", "S02", "S03"])
    t.face("outlet", ["S50", "S51", "S52", "S53"])
    for k in range(4):
        t.face("inlet", [f"S0{k}", f"W0{k}", f"W0{(k+1)%4}", f"S0{(k+1)%4}"])
        t.face("outlet", [f"S5{k}", f"W5{k}", f"W5{(k+1)%4}", f"S5{(k+1)%4}"])
    t.face("branch_outlet", ["T20", "T30", "T33", "T23"])
    for q in ring:
        t.face("branch_outlet", [up[n[0]] + n[1:] for n in q])
    t.surfaces["main"] = ({"kind": "cylinder", "point": [0, 0, 0], "axis": [1, 0, 0], "radius": R}, [])
    t.surfaces["branch"] = ({"kind": "cylinder", "point": [0, 0, 0], "axis": [0, 1, 0], "radius": r}, [])
    for s in range(5):
        for k in range(4):
            if s == 2 and k == 3:
                continue
            f = [f"W{s}{k}", f"W{s}{(k+1)%4}", f"W{s+1}{(k+1)%4}", f"W{s+1}{k}"]
            t.face("wall", f)
            t.surface_face("main", f)
    for q in ring:
        f = [q[1], q[2], up["W"] + q[2][1:], up["W"] + q[1][1:]]
        t.face("wall", f)
        t.surface_face("branch", f)

    # edges: radial (skeleton to wall) with the wall spacing
    for n in list(t.names):
        if n[0] == "S":
            t.edge(n, "W" + n[1:], dist={"law": "geometric", "last": h})
        if n[0] == "T":
            t.edge(n, "U" + n[1:], dist={"law": "geometric", "last": h})
    # circumferential wall arcs of the plain main stations
    for s in [0, 1, 4, 5]:
        for k in range(4):
            t.edge(f"W{s}{k}", f"W{s}{(k+1)%4}", arc(mwall(xs[s], mth[k] + 45)))
    # junction stations: bottom arc, and the curves from bottom to the
    # intersection points (on the main cylinder, x from -/+c to the point)
    for s in [2, 3]:
        t.edge(f"W{s}1", f"W{s}2", arc(mwall(xs[s], 180)))
        for top, bot in [(0, 1), (3, 2)]:
            P = t.p(f"W{s}{top}")
            B = t.p(f"W{s}{bot}")
            th0 = math.degrees(math.atan2(B[2], B[1]))
            th1 = math.degrees(math.atan2(P[2], P[1]))
            pts = []
            for f in range(1, 8):
                u = f / 8
                th = th0 + (th1 - th0) * u
                x = B[0] + (P[0] - B[0]) * u * u
                pts.append(mwall(x, th))
            t.edge(f"W{s}{bot}", f"W{s}{top}", spline(pts))
    # intersection arcs: +z side (W20 -> W30, phi 135 -> 45), -z side,
    # and the x sides (W23 -> W20 phi 225 -> 135; W30 -> W33 phi 45 -> -45)
    for a, b, p0, p1 in [("W20", "W30", 135, 45), ("W23", "W33", 225, 315),
                         ("W23", "W20", 225, 135), ("W30", "W33", 45, -45)]:
        t.edge(a, b, spline([inter(p0 + (p1 - p0) * f / 8) for f in range(1, 8)]))
    # main wall lines through the transition sections: from the plain
    # 45-degree lines to the junction corners, angle and x blended
    for s0, s1 in [(1, 2), (3, 4)]:
        for k in range(4):
            A, B = t.p(f"W{s0}{k}"), t.p(f"W{s1}{k}")
            th0 = math.degrees(math.atan2(A[2], A[1]))
            th1 = math.degrees(math.atan2(B[2], B[1]))
            if abs(th0 - th1) < 1e-9:
                continue
            pts = []
            for f in range(1, 8):
                u = f / 8
                w = u * u * (3 - 2 * u)
                pts.append(mwall(A[0] + (B[0] - A[0]) * u, th0 + (th1 - th0) * w))
            t.edge(f"W{s0}{k}", f"W{s1}{k}", spline(pts))
    # junction: the bottom wall lines x=-c..c stay at constant angle (line
    # on the cylinder at fixed angle is straight)
    # branch top arcs
    for a, b in [("U20", "U30"), ("U30", "U33"), ("U33", "U23"), ("U23", "U20")]:
        pa, pb = t.p(a), t.p(b)
        ang = math.atan2(pa[2] + pb[2], pa[0] + pb[0])
        t.edge(a, b, arc([r * math.cos(ang), Lb, r * math.sin(ang)]))
    t.write(os.path.join(HERE, "tee.json"), {"branch_outlet": "outlet"})


# ---------------------------------------------------------------- pent roof
def pent_roof():
    """A chamber under a pent roof whose ridge bows up: the roof
    z = h + (1 - |x - 1|)(s + a sin(pi y)) over [0, 2] x [0, 1] is an STL
    (pent_roof.stl, binary, all facets); the ridge along x = 1 is a crease
    inside that one patch, 0.08 above the straight block edge between the
    ridge's end vertices in the middle. Two blocks, x = 0..1 and 1..2."""
    import struct

    h, s, a = 0.6, 0.5, 0.08
    nx, ny = 16, 48

    def z(x, y):
        return h + (1.0 - abs(x - 1.0)) * (s + a * math.sin(math.pi * y))

    tris = []
    p = lambda i, j: (i / nx, j / ny, z(i / nx, j / ny))
    for j in range(ny):
        for i in range(2 * nx):
            tris.append((p(i, j), p(i + 1, j), p(i + 1, j + 1)))
            tris.append((p(i, j), p(i + 1, j + 1), p(i, j + 1)))
    with open(os.path.join(HERE, "pent_roof.stl"), "wb") as f:
        f.write(b"roof".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for t3 in tris:
            f.write(struct.pack("<3f", 0.0, 0.0, 0.0))
            for v in t3:
                f.write(struct.pack("<3f", *v))
            f.write(struct.pack("<H", 0))

    t = Topology()
    for name, q in [("a0", [0, 0, 0]), ("a1", [1, 0, 0]), ("a2", [1, 1, 0]), ("a3", [0, 1, 0]),
                    ("b0", [0, 0, h]), ("b1", [1, 0, h + s]), ("b2", [1, 1, h + s]),
                    ("b3", [0, 1, h]), ("a4", [2, 0, 0]), ("a5", [2, 1, 0]),
                    ("b4", [2, 0, h]), ("b5", [2, 1, h])]:
        t.v(name, q)
    NX, NY, NZ = 20, 24, 16

    def count(u, w):
        if u[0] != w[0]:
            return NZ
        k = sorted([int(u[1]), int(w[1])])
        return NY if k in ([0, 3], [1, 2], [4, 5]) else NX

    t.block(["a0", "a1", "a2", "a3"], ["b0", "b1", "b2", "b3"], count)
    t.block(["a1", "a4", "a5", "a2"], ["b1", "b4", "b5", "b2"], count)
    for lo, hi in [("a0", "b0"), ("a1", "b1"), ("a2", "b2"), ("a3", "b3"),
                   ("a4", "b4"), ("a5", "b5")]:
        t.edge(lo, hi, dist={"law": "geometric", "last": 0.008})
    t.surfaces["roof"] = ({"kind": "stl", "file": "pent_roof.stl", "patches": []}, [])
    for f in [["b0", "b1", "b2", "b3"], ["b1", "b4", "b5", "b2"]]:
        t.face("wall_roof", f)
        t.surface_face("roof", f)
    for f in [["a0", "a1", "a2", "a3"], ["a1", "a4", "a5", "a2"], ["a0", "a3", "b3", "b0"],
              ["a4", "a5", "b5", "b4"], ["a0", "a1", "b1", "b0"], ["a1", "a4", "b4", "b1"],
              ["a3", "a2", "b2", "b3"], ["a2", "a5", "b5", "b2"]]:
        t.face("walls", f)
    t.write(os.path.join(HERE, "pent_roof.json"), {})


if __name__ == "__main__":
    cylinder_duct()
    square_to_round()
    tee()
    pent_roof()
