"""Write the hand-made block template of the 4-valve head (B3): the
chamber, the plug pocket and the four valve stacks up to a cut in each
throat (the ports follow in a later step).

Reads head.landmarks.json and head.step (beside this script) and writes
head-template.json (koflcraft.block-topology 1.0, metres). Every wall face
lies on the exact STEP faces of its patch, chosen by the face names that
make_head.py wrote, so the template is tied to patch names, not to face
numbers.

Layout (research/engine-head-template.md):
- Plan: the plug O-grid in the middle (core, a ring to the pocket circle,
  a ring to a diamond whose corners lie on the ridge and on y = 0; the
  diamond's sides bend toward the plug, halfway to the valve rings). From
  the diamond's corners gap edges run to the liner along the ridge (with
  a split point at 24 mm) and along y = 0. Each valve owns the region
  between two gap edges: six corners (two on the diamond, two gap points,
  a liner corner and a liner split point).
- Each valve is an O-grid about its own axis with six sectors whose spokes
  run straight (in the valve frame) to its region's corners, so no spoke
  is slanted and the sectors have their own angles. The core (a Y-split
  into three quads) and rings at the head radius r, at r + 0.5 and at the
  recess radius have the same meridian lattice in every sector (the
  symmetric part); a transition ring 0.8 mm wide and an outer ring to the
  region's corners take the asymmetry.
- Levels below the roof: piston (0), 2.5 mm below the valve face (1), the
  valve face (2), the top of the valve margin (3), the roof plane (4). The
  plug pocket adds level 5. Below the roof the valves hang along their
  tilted axes, so the ridge points off the liner move toward the exhaust
  side, level by level, halfway between the outer rings of both sides.
- Above the roof plane every valve has its channel (curtain, seat and
  throat between valve and seat, four meridian quads) and the recess
  ring; the throat is cut 12 mm above the roof plane.
- revolutions: each valve's bands, recess and channel from level 1 up hold
  their nodes on meridian planes (the layer down to the piston does not:
  the piston plane is not normal to the valve axis).
- Cell counts: every chain of opposite block edges gets its longest edge
  over --size (at least 2 cells).

Run: python3 make_template.py [--size MM] [--output FILE]
Standard library only.
"""

import argparse
import json
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
MM = 1e-3
SYMMETRIC_PARTS = ("band0", "band1", "recess", "recess ring", "channel")
MG = 0.8                        # transition ring width, mm
RIDGE_SPLIT = 24.0              # vertex on the ridge between the plug and the liner, mm


def add(a, b):
    return [a[i] + b[i] for i in range(3)]


def sub(a, b):
    return [a[i] - b[i] for i in range(3)]


def mul(a, s):
    return [a[i] * s for i in range(3)]


def dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    return mul(a, 1.0 / norm(a))


def wrap(a):
    return (a + math.pi) % (2.0 * math.pi) - math.pi


# ---------------------------------------------------------------- STEP names

def step_faces(path):
    """Faces of the STEP file in the reader's order (the CLOSED_SHELL list):
    (name, kind, semi-angle in degrees for cones)."""
    text = open(path).read()
    ent = {}
    for m in re.finditer(r"(#\d+)\s*=\s*(.*?);\s*\n", text, re.S):
        body = m.group(2)
        k = re.match(r"\(?\s*([A-Z_0-9]+)\s*\((.*)\)\s*\)?$", body, re.S)
        ent[m.group(1)] = (k.group(1), k.group(2)) if k else ("", body)
    shell = re.search(r"CLOSED_SHELL\('',\(([^)]*)\)\)", text, re.S)
    out = []
    for ref in [x.strip() for x in shell.group(1).split(",")]:
        kind, args = ent[ref]
        assert kind == "ADVANCED_FACE", kind
        name = re.match(r"\s*'([^']*)'", args).group(1)
        surf = re.findall(r"#\d+", args)[-1]
        skind, sargs = ent[surf]
        angle = None
        if skind == "CONICAL_SURFACE":
            angle = math.degrees(float(sargs.split(",")[-1]))
        out.append((name, skind, angle))
    return out


# ---------------------------------------------------------------- topology

class Topology:
    def __init__(self):
        self.keys = {}
        self.points = []
        self.blocks = []
        self.edges = {}
        self.patches = {}
        self.roles = {}
        self.surfaces = {}

    def v(self, key, p):
        if key in self.keys:
            q = self.points[self.keys[key]]
            if norm(sub(p, q)) > 1e-9:
                raise SystemExit(f"vertex {key} placed twice: {q} and {p}")
            return self.keys[key]
        self.keys[key] = len(self.points)
        self.points.append(list(p))
        return self.keys[key]

    def i(self, key):
        return self.keys[key]

    def edge(self, a, b, through):
        """A curved edge between vertex keys a and b through points."""
        ia, ib = self.i(a), self.i(b)
        if ia > ib:
            ia, ib = ib, ia
            through = list(reversed(through))
        self.edges[(ia, ib)] = through

    def block(self, corners, tag):
        """corners: 8 vertex keys in the local order (0,0,0) (1,0,0) (1,1,0)
        (0,1,0) then the same at k = 1. Flips i when left-handed."""
        idx = [self.i(k) for k in corners]
        p = [self.points[i] for i in idx]
        det = dot(cross(sub(p[1], p[0]), sub(p[3], p[0])), sub(p[4], p[0]))
        if det < 0:
            idx = [idx[1], idx[0], idx[3], idx[2], idx[5], idx[4], idx[7], idx[6]]
        self.blocks.append((idx, tag))
        return len(self.blocks) - 1

    def face(self, patch, keys, role="wall", surface=None):
        f = [self.i(k) for k in keys]
        self.patches.setdefault(patch, []).append(f)
        self.roles[patch] = role
        if surface is not None:
            self.surfaces.setdefault(surface, []).append(f)


# ---------------------------------------------------------------- the head

def build(lm, faces, n):
    t = Topology()
    R = lm["bore"]["radius"] / MM
    zp = lm["piston_z"] / MM
    ridge = lm["roof"]["ridge_z"] / MM
    tr = math.tan(math.radians(lm["roof"]["angle_deg"]))
    plug_r = lm["plug"]["radius"] / MM
    plug_top = ridge + lm["plug"]["depth"] / MM

    def roof(x):
        return ridge - abs(x) * tr

    D = 12.0                    # plug diamond corners
    core_p = 2.5                # plug core corners
    # quarter corners in plan: name -> (x, y)
    Q = {"N": (0.0, D), "S": (0.0, -D), "W": (-D, 0.0), "E": (D, 0.0),
         "PN": (0.0, RIDGE_SPLIT), "PS": (0.0, -RIDGE_SPLIT),
         "LN": (0.0, R), "LS": (0.0, -R), "LW": (-R, 0.0), "LE": (R, 0.0)}
    # every valve's region (counter-clockwise seen from above) and the
    # liner point that splits its liner side where the spoke halfway
    # between the liner corners (seen from the valve) meets the liner
    regions = {"in2": ["N", "PN", "LN", "Lin2", "LW", "W"],
               "in1": ["S", "W", "LW", "Lin1", "LS", "PS"],
               "ex2": ["E", "LE", "Lex2", "LN", "PN", "N"],
               "ex1": ["PS", "LS", "Lex1", "LE", "E", "S"]}
    for v in lm["valves"]:
        reg = regions[v["name"]]
        k = reg.index("L" + v["name"])
        Q["L" + v["name"]] = liner_split(v, Q[reg[k - 1]], Q[reg[k + 1]], R, roof)
    # depth below the roof of the shared vertices at levels 1..4
    depth = {1: 5.0, 2: 2.5, 3: 1.5, 4: 0.0}

    # Below the roof the valves hang along their tilted axes, the intake
    # valves toward the exhaust side: their outer rings reach past the ridge
    # plane x = 0 (the intake recess stops 0.7 mm short of the ridge at the
    # roof). The ridge-line points off the liner (N, S, PN, PS) move, level
    # by level, to the middle between the outer rings of the two sides.
    shift = {4: 0.0}
    for k in (1, 2, 3):
        hi_in, lo_ex = -1e9, 1e9
        for v in lm["valves"]:
            c, a, e1, e2 = valve_frame(v)
            L = v["lift"] / MM
            s = {1: -1.5 - L, 2: 1.0 - L, 3: 2.0 - L}[k]
            rho = v["recess_radius"] / MM + MG
            reach = rho * math.sqrt(max(0.0, 1.0 - a[0] ** 2))
            x = c[0] + a[0] * s
            if v["side"] == "intake":
                hi_in = max(hi_in, x + reach)
            else:
                lo_ex = min(lo_ex, x - reach)
        if hi_in >= lo_ex:
            raise SystemExit(f"level {k}: intake and exhaust outer rings overlap")
        shift[k] = 0.5 * (hi_in + lo_ex)
    shift[0] = shift[1]
    on_ridge = ("N", "S", "PN", "PS")

    def qpoint(name, k):
        x, y = Q[name]
        if name in on_ridge:
            x += shift[k]
        if k == 0:
            return [x, y, zp]
        return [x, y, roof(x) - depth[k]]

    def lift(xy, k):
        """A plan point at level k of the shared sheets."""
        x, y = xy
        return [x, y, zp] if k == 0 else [x, y, roof(x) - depth[k]]

    for name in Q:
        for k in range(5):
            t.v(("q", name, k), qpoint(name, k))

    # ---- plug: core diamond, ring to the pocket circle, ring to the diamond
    dirs = {"E": 0.0, "N": 90.0, "W": 180.0, "S": 270.0}
    order = ["E", "N", "W", "S"]
    for d, ang in dirs.items():
        c, s = math.cos(math.radians(ang)), math.sin(math.radians(ang))
        for k in range(5):
            t.v(("pc", d, k), lift((plug_r * c, plug_r * s), k))
            t.v(("pk", d, k), lift((core_p * c, core_p * s), k))
        t.v(("pc", d, 5), [plug_r * c, plug_r * s, plug_top])
        t.v(("pk", d, 5), [core_p * c, core_p * s, plug_top])

    def plug_arc(d0, d1, k, radius):
        a0, a1 = math.radians(dirs[d0]), math.radians(dirs[d1])
        if a1 < a0:
            a1 += 2 * math.pi
        pts = []
        for f in (0.25, 0.5, 0.75):
            a = a0 + f * (a1 - a0)
            xy = (radius * math.cos(a), radius * math.sin(a))
            pts.append([xy[0], xy[1], plug_top] if k == 5 else lift(xy, k))
        return pts

    for j in range(4):
        d0, d1 = order[j], order[(j + 1) % 4]
        for k in range(6):
            t.edge(("pc", d0, k), ("pc", d1, k), plug_arc(d0, d1, k, plug_r))
    for k in range(4):
        lo, hi = k, k + 1
        t.block([("pk", "E", lo), ("pk", "N", lo), ("pk", "W", lo), ("pk", "S", lo),
                 ("pk", "E", hi), ("pk", "N", hi), ("pk", "W", hi), ("pk", "S", hi)], "plug core")
        for j in range(4):
            d0, d1 = order[j], order[(j + 1) % 4]
            t.block([("pk", d0, lo), ("pk", d1, lo), ("pc", d1, lo), ("pc", d0, lo),
                     ("pk", d0, hi), ("pk", d1, hi), ("pc", d1, hi), ("pc", d0, hi)], "plug ring")
            t.block([("pc", d0, lo), ("pc", d1, lo), ("q", d1, lo), ("q", d0, lo),
                     ("pc", d0, hi), ("pc", d1, hi), ("q", d1, hi), ("q", d0, hi)], "plug outer")
            t.face("piston", [("pc", d0, 0), ("pc", d1, 0), ("q", d1, 0), ("q", d0, 0)]) if k == 0 else None
            if k == 0:
                t.face("piston", [("pk", d0, 0), ("pk", d1, 0), ("pc", d1, 0), ("pc", d0, 0)])
            if k == 3:
                side = "roof_exhaust" if j in (0, 3) else "roof_intake"
                t.face(side, [("pc", d0, 4), ("pc", d1, 4), ("q", d1, 4), ("q", d0, 4)], surface=side)
        if k == 0:
            t.face("piston", [("pk", "E", 0), ("pk", "N", 0), ("pk", "W", 0), ("pk", "S", 0)])
    # pocket layer
    t.block([("pk", "E", 4), ("pk", "N", 4), ("pk", "W", 4), ("pk", "S", 4),
             ("pk", "E", 5), ("pk", "N", 5), ("pk", "W", 5), ("pk", "S", 5)], "pocket core")
    t.face("plug", [("pk", "E", 5), ("pk", "N", 5), ("pk", "W", 5), ("pk", "S", 5)], surface="plug")
    for j in range(4):
        d0, d1 = order[j], order[(j + 1) % 4]
        t.block([("pk", d0, 4), ("pk", d1, 4), ("pc", d1, 4), ("pc", d0, 4),
                 ("pk", d0, 5), ("pk", d1, 5), ("pc", d1, 5), ("pc", d0, 5)], "pocket ring")
        t.face("plug", [("pc", d0, 4), ("pc", d1, 4), ("pc", d1, 5), ("pc", d0, 5)], surface="plug")
        t.face("plug", [("pk", d0, 5), ("pk", d1, 5), ("pc", d1, 5), ("pc", d0, 5)], surface="plug")

    # liner arcs and roof-plane edges of the quarters
    def liner_arc(a, b, k):
        pa, pb = Q[a], Q[b]
        a0, a1 = math.atan2(pa[1], pa[0]), math.atan2(pb[1], pb[0])
        d = wrap(a1 - a0)
        pts = []
        for f in (1 / 6, 2 / 6, 3 / 6, 4 / 6, 5 / 6):
            ang = a0 + f * d
            pts.append(lift((R * math.cos(ang), R * math.sin(ang)), k))
        return pts

    for a, b in (("LE", "Lex2"), ("Lex2", "LN"), ("LN", "Lin2"), ("Lin2", "LW"),
                 ("LW", "Lin1"), ("Lin1", "LS"), ("LS", "Lex1"), ("Lex1", "LE")):
        for k in range(5):
            t.edge(("q", a, k), ("q", b, k), liner_arc(a, b, k))

    # ---- valves
    s_cut = 12.0
    for v in lm["valves"]:
        build_valve(t, v, lm, Q, regions[v["name"]], roof, s_cut)

    # ---- the diamond side that faces a valve bends toward the plug: a
    # straight side would cut the valve's outer ring (the valve ring comes
    # within 0.5 mm of it). Its middle goes halfway between the pocket
    # circle and the middle of the valve's outer-ring arc, at every level.
    for v in lm["valves"]:
        name, reg = v["name"], regions[v["name"]]
        nS = len(reg)
        for j in range(nS):
            a, b = reg[j], reg[(j + 1) % nS]
            if a not in dirs or b not in dirs:
                continue
            for k in range(5):
                ia, ib = t.i(("v", name, ("M", k), j)), t.i(("v", name, ("M", k), (j + 1) % nS))
                through = t.edges.get((min(ia, ib), max(ia, ib)))
                if through:
                    m = through[len(through) // 2]
                else:
                    m = [0.5 * (t.points[ia][c] + t.points[ib][c]) for c in range(3)]
                rho = math.hypot(m[0], m[1])
                mid = 0.5 * (rho + plug_r)
                t.edge(("q", a, k), ("q", b, k), [lift((m[0] * mid / rho, m[1] * mid / rho), k)])

    return t, {"D": D}


def valve_frame(v):
    c = mul(v["centre"], 1 / MM)
    a = v["axis"]
    e2 = [0.0, 1.0, 0.0]
    e1 = cross(e2, a)
    return c, a, e1, e2


def plan_angle(v, xy, roof):
    """Azimuth about the valve axis of a plan point lifted onto the roof."""
    c, a, e1, e2 = valve_frame(v)
    d = sub([xy[0], xy[1], roof(xy[0])], c)
    return math.atan2(dot(d, e2), dot(d, e1))


def liner_split(v, qa, qb, R, roof):
    """Where the spoke halfway between the liner corners qa and qb, seen from
    the valve, meets the liner (in plan)."""
    c, a, e1, e2 = valve_frame(v)
    fa, fb = plan_angle(v, qa, roof), plan_angle(v, qb, roof)
    mid = fa + 0.5 * wrap(fb - fa)
    if abs(wrap(mid - fa)) < 1e-9:
        raise SystemExit("degenerate liner side")
    # march along the spoke in the roof plane until the plan radius is R
    d = add(mul(e1, math.cos(mid)), mul(e2, math.sin(mid)))
    lo, hi = 0.0, 3 * R
    for _ in range(200):
        m = 0.5 * (lo + hi)
        p = add(c, mul(d, m))
        if math.hypot(p[0], p[1]) < R:
            lo = m
        else:
            hi = m
    p = add(c, mul(d, lo))
    ang = math.atan2(p[1], p[0])
    return (R * math.cos(ang), R * math.sin(ang))


def build_valve(t, v, lm, Q, region, roof, s_cut):
    """One valve: an O-grid about its axis whose spokes run straight (in
    the valve frame) to the corners of its region, so every ring sector
    has its own angle and no spoke is slanted; the symmetric part (core,
    rings at r, r + 0.5, the recess) has the same meridian lattice in every
    sector."""
    name = v["name"]
    c, a, e1, e2 = valve_frame(v)
    r = v["head_radius"] / MM
    rs = r + 0.5
    rr = v["recess_radius"] / MM
    rt = v["throat_radius"] / MM
    stem = v["stem_radius"] / MM
    L = v["lift"] / MM
    s_f, s_m = 1.0 - L, 2.0 - L
    s_b = s_f - 2.5
    rf = r - 2.0 - stem                      # radius of the back's quarter round
    s_back = 4.0 - L                         # seat face top / back start
    tor_c = (r - 2.0, s_back + rf)
    s_ch = 3.5 + math.tan(math.radians(60.0))
    zp = lm["piston_z"] / MM
    nS = len(region)

    def P(rho, phi, s):
        return add(add(c, mul(a, s)), add(mul(e1, rho * math.cos(phi)), mul(e2, rho * math.sin(phi))))

    def tor(deg):
        return (tor_c[0] + rf * math.cos(math.radians(deg)), tor_c[1] + rf * math.sin(math.radians(deg)))

    phis = [plan_angle(v, Q[q], roof) for q in region]
    for j in range(1, nS):
        while phis[j] <= phis[j - 1]:
            phis[j] += 2 * math.pi
    if phis[-1] - phis[0] >= 2 * math.pi:
        raise SystemExit(f"{name}: region corners are not counter-clockwise")
    spans = [math.degrees((phis[(j + 1) % nS] + (2 * math.pi if j == nS - 1 else 0.0)) - phis[j])
             for j in range(nS)]
    t.slant = getattr(t, "slant", {})
    t.slant[name] = [round(x, 1) for x in spans]

    def mid_phi(j):
        return 0.5 * (phis[j] + phis[(j + 1) % nS] + (2 * math.pi if j == nS - 1 else 0.0))

    rc = 0.5 * r                               # core corners
    mer = {
        ("c", 1): (rc, s_b), ("c", 2): (rc, s_f),
        ("r", 1): (r, s_b), ("r", 2): (r, s_f), ("r", 3): (r, s_m), ("r", 4): (r - 1.0, s_back - 1.0),
        ("V3",): (r - 2.0, s_back),
        ("S", 1): (rs, s_b), ("S", 2): (rs, s_f), ("S", 3): (rs, s_m), ("S", 4): (rs, 0.0),
        ("R", 1): (rr, s_b), ("R", 2): (rr, s_f), ("R", 3): (rr, s_m), ("R", 4): (rr, 0.0),
        ("M", 1): (rr + MG, s_b), ("M", 2): (rr + MG, s_f), ("M", 3): (rr + MG, s_m), ("M", 4): (rr + MG, 0.0),
        ("S15",): (rs, 1.5), ("R15",): (rr, 1.5),
        ("cone",): (r - 1.5, 3.5), ("T225",): tor(225.0),
        ("ch",): (rt, s_ch), ("T180",): tor(180.0), ("to",): (rt, s_cut), ("ti",): (stem, s_cut),
    }
    for key, (rho, s) in mer.items():
        for j in range(nS):
            t.v(("v", name, key, j), P(rho, phis[j], s))
    for k, s in ((1, s_b), (2, s_f)):
        t.v(("v", name, ("o", k)), P(0.0, 0.0, s))
    p = t.points[t.i(("v", name, ("o", 1)))]
    t.v(("v", name, ("o", 0)), [p[0], p[1], zp])
    # piston level below the rings: straight down
    for ring_ in ("c", "r", "S", "R", "M"):
        for j in range(nS):
            p = t.points[t.i(("v", name, (ring_, 1), j))]
            t.v(("v", name, (ring_, 0), j), [p[0], p[1], zp])

    # arcs about the valve axis between sector corners
    for key, (rho, s) in mer.items():
        if key[0] == "c":
            continue
        for j in range(nS):
            t.edge(("v", name, key, j), ("v", name, key, (j + 1) % nS), [P(rho, mid_phi(j), s)])
    for ring_ in ("r", "S", "R", "M"):
        rho, s = mer[(ring_, 1)]
        for j in range(nS):
            p = P(rho, mid_phi(j), s)
            t.edge(("v", name, (ring_, 0), j), ("v", name, (ring_, 0), (j + 1) % nS), [[p[0], p[1], zp]])
    # meridian arcs along the valve back
    for j in range(nS):
        for k0, k1, d in ((("T180",), ("T225",), 202.5), (("T225",), ("V3",), 247.5)):
            rho, s = tor(d)
            t.edge(("v", name, k0, j), ("v", name, k1, j), [P(rho, phis[j], s)])

    def V(key, j):
        return ("v", name, key, j % nS)

    def ring(inner, outer, k0, k1, tag):
        for j in range(nS):
            t.block([V((inner, k0), j), V((inner, k0), j + 1), V((outer, k0), j + 1), V((outer, k0), j),
                     V((inner, k1), j), V((inner, k1), j + 1), V((outer, k1), j + 1), V((outer, k1), j)],
                    f"{name} {tag}")

    if nS % 2:
        raise SystemExit(f"{name}: the core needs an even number of sectors")
    core_quads = [(2 * m, 2 * m + 1, (2 * m + 2) % nS) for m in range(nS // 2 - 1)] if nS == 4 else \
        [(2 * m, 2 * m + 1, (2 * m + 2) % nS) for m in range(nS // 2)]

    def core(k0, k1):
        if nS == 4:
            t.block([V(("c", k0), 0), V(("c", k0), 1), V(("c", k0), 2), V(("c", k0), 3),
                     V(("c", k1), 0), V(("c", k1), 1), V(("c", k1), 2), V(("c", k1), 3)], f"{name} core")
            return
        for j0, j1, j2 in core_quads:
            t.block([("v", name, ("o", k0)), V(("c", k0), j0), V(("c", k0), j1), V(("c", k0), j2),
                     ("v", name, ("o", k1)), V(("c", k1), j0), V(("c", k1), j1), V(("c", k1), j2)],
                    f"{name} core")

    # columns from the piston to the valve face
    for k0, k1 in ((0, 1), (1, 2)):
        core(k0, k1)
        ring("c", "r", k0, k1, "band0")
    for k0, k1 in ((0, 1), (1, 2), (2, 3), (3, 4)):
        ring("r", "S", k0, k1, "band1")
        ring("S", "R", k0, k1, "recess ring")
        ring("R", "M", k0, k1, "transition")
        for j in range(nS):
            t.block([V(("M", k0), j), V(("M", k0), j + 1), ("q", region[(j + 1) % nS], k0), ("q", region[j], k0),
                     V(("M", k1), j), V(("M", k1), j + 1), ("q", region[(j + 1) % nS], k1), ("q", region[j], k1)],
                    f"{name} outer")
    # stack above the roof plane: channel quads and the recess ring
    chan = [(("r", 4), ("S", 4), ("S15",), ("V3",)),
            (("V3",), ("S15",), ("cone",), ("T225",)),
            (("T225",), ("cone",), ("ch",), ("T180",)),
            (("T180",), ("ch",), ("to",), ("ti",))]
    for q0, q1, q2, q3 in chan:
        for j in range(nS):
            t.block([V(q0, j), V(q0, j + 1), V(q1, j + 1), V(q1, j),
                     V(q3, j), V(q3, j + 1), V(q2, j + 1), V(q2, j)], f"{name} channel")
    for j in range(nS):
        t.block([V(("S", 4), j), V(("S", 4), j + 1), V(("R", 4), j + 1), V(("R", 4), j),
                 V(("S15",), j), V(("S15",), j + 1), V(("R15",), j + 1), V(("R15",), j)], f"{name} recess")

    # walls
    roof_patch = "roof_" + v["side"]
    throat_role = "inlet" if v["side"] == "intake" else "outlet"
    for k in (0, 2):
        patch = "piston" if k == 0 else f"valve_{name}"
        surf = None if k == 0 else f"valve_{name}"
        if nS == 4:
            t.face(patch, [V(("c", k), 0), V(("c", k), 1), V(("c", k), 2), V(("c", k), 3)], surface=surf)
        else:
            for j0, j1, j2 in core_quads:
                t.face(patch, [("v", name, ("o", k)), V(("c", k), j0), V(("c", k), j1), V(("c", k), j2)],
                       surface=surf)
    for j in range(nS):
        jj = j + 1
        for inner, outer in (("c", "r"), ("r", "S"), ("S", "R"), ("R", "M")):
            t.face("piston", [V((inner, 0), j), V((inner, 0), jj), V((outer, 0), jj), V((outer, 0), j)])
        t.face("piston", [V(("M", 0), j), V(("M", 0), jj), ("q", region[jj % nS], 0), ("q", region[j], 0)])
        # valve: face, margin, seat face, back; stem
        t.face(f"valve_{name}", [V(("c", 2), j), V(("c", 2), jj), V(("r", 2), jj), V(("r", 2), j)],
               surface=f"valve_{name}")
        for k0, k1 in ((2, 3), (3, 4)):
            t.face(f"valve_{name}", [V(("r", k0), j), V(("r", k0), jj), V(("r", k1), jj), V(("r", k1), j)],
                   surface=f"valve_{name}")
        for q0, q1 in ((("r", 4), ("V3",)), (("V3",), ("T225",)), (("T225",), ("T180",))):
            t.face(f"valve_{name}", [V(q0, j), V(q0, jj), V(q1, jj), V(q1, j)], surface=f"valve_{name}")
        t.face(f"stem_{name}", [V(("T180",), j), V(("T180",), jj), V(("ti",), jj), V(("ti",), j)],
               surface=f"stem_{name}")
        # seat: cone, chamfer; throat; the cut
        t.face(f"seat_{name}", [V(("S15",), j), V(("S15",), jj), V(("cone",), jj), V(("cone",), j)],
               surface=f"seat_cone_{name}")
        t.face(f"seat_{name}", [V(("cone",), j), V(("cone",), jj), V(("ch",), jj), V(("ch",), j)],
               surface=f"seat_chamfer_{name}")
        t.face(f"throat_wall_{name}", [V(("ch",), j), V(("ch",), jj), V(("to",), jj), V(("to",), j)],
               surface=f"throat_{name}")
        t.face(f"throat_{name}", [V(("ti",), j), V(("ti",), jj), V(("to",), jj), V(("to",), j)],
               role=throat_role)
        # recess: step and wall
        t.face(f"recess_{name}", [V(("S15",), j), V(("S15",), jj), V(("R15",), jj), V(("R15",), j)],
               surface=f"recess_{name}")
        t.face(f"recess_{name}", [V(("R", 4), j), V(("R", 4), jj), V(("R15",), jj), V(("R15",), j)],
               surface=f"recess_{name}")
        # roof: transition and outer ring tops
        t.face(roof_patch, [V(("R", 4), j), V(("R", 4), jj), V(("M", 4), jj), V(("M", 4), j)],
               surface=roof_patch)
        t.face(roof_patch, [V(("M", 4), j), V(("M", 4), jj), ("q", region[jj % nS], 4), ("q", region[j], 4)],
               surface=roof_patch)
        # liner: outer ring faces between two liner corners
        q0, q1 = region[j], region[jj % nS]
        if q0.startswith("L") and q1.startswith("L"):
            for k in range(4):
                t.face("liner", [("q", q0, k), ("q", q1, k), ("q", q1, k + 1), ("q", q0, k + 1)],
                       surface="liner")
    t.valves = getattr(t, "valves", {})
    t.valves[name] = {"phis": phis, "region": region}


SURFACE_FACES = {
    # surface name -> (patch name, kinds, cone semi-angle)
}


def surface_selection(surface, names):
    """STEP faces of a template surface, by patch name and kind."""
    m = re.match(r"(valve|stem|seat_cone|seat_chamfer|throat|recess)_(\w+)$", surface)
    if surface in ("liner", "plug", "roof_intake", "roof_exhaust"):
        return [i for i, f in enumerate(names) if f[0] == surface]
    kind, v = m.group(1), m.group(2)
    side = "intake" if v.startswith("in") else "exhaust"
    if kind in ("valve", "stem", "recess"):
        return [i for i, f in enumerate(names) if f[0] == f"{kind}_{v}"]
    if kind == "seat_cone":
        return [i for i, f in enumerate(names) if f[0] == f"seat_{v}" and abs(f[2] - 45.0) < 1.0]
    if kind == "seat_chamfer":
        return [i for i, f in enumerate(names) if f[0] == f"seat_{v}" and abs(f[2] - 30.0) < 1.0]
    if kind == "throat":
        return [i for i, f in enumerate(names) if f[0] == f"port_{side}"]
    raise SystemExit(surface)


def counts(t, n):
    """Cells of every block from its edge classes, made consistent by
    propagating equal counts through opposite edges."""
    # union-find over block edges: opposite edges of a block share a count
    parent = {}

    def find(e):
        parent.setdefault(e, e)
        while parent[e] != e:
            parent[e] = parent[parent[e]]
            e = parent[e]
        return e

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    def key(a, b):
        return (min(a, b), max(a, b))

    axes = [[(0, 1), (3, 2), (4, 5), (7, 6)], [(0, 3), (1, 2), (4, 7), (5, 6)], [(0, 4), (1, 5), (2, 6), (3, 7)]]
    for idx, _ in t.blocks:
        for ax in axes:
            e0 = key(idx[ax[0][0]], idx[ax[0][1]])
            for p, q in ax[1:]:
                union(e0, key(idx[p], idx[q]))
    # chain length: the largest edge length in the chain, in mm
    longest = {}
    for idx, _ in t.blocks:
        for ax in axes:
            for p, q in ax:
                e = key(idx[p], idx[q])
                ln = norm(sub(t.points[e[0]], t.points[e[1]]))
                r = find(e)
                longest[r] = max(longest.get(r, 0.0), ln)
    return find, longest, axes, key


def write(t, lm, names, n, path, size):
    find, longest, axes, key = counts(t, n)
    chain_cells = {}
    for r, ln in longest.items():
        chain_cells[r] = max(2, int(math.ceil(ln / size)))
    blocks = []
    for idx, tag in t.blocks:
        cells = [chain_cells[find(key(idx[ax[0][0]], idx[ax[0][1]]))] for ax in axes]
        blocks.append({"vertices": idx, "cells": cells})
    edges = []
    for (ia, ib), through in sorted(t.edges.items()):
        pts = [[x * MM for x in p] for p in through]
        curve = {"kind": "arc", "through": pts[0]} if len(pts) == 1 else {"kind": "spline", "through": pts}
        edges.append({"vertices": [ia, ib], "curve": curve})
    step = "head.step"
    surfaces = []
    for sname, fl in t.surfaces.items():
        sel = surface_selection(sname, names)
        if not sel:
            raise SystemExit(f"surface {sname} has no STEP face")
        surfaces.append({"name": sname, "shape": {"kind": "step", "file": step, "faces": sel},
                         "faces": fl})
    patches = [{"name": p, "role": t.roles[p], "faces": fl} for p, fl in t.patches.items()]
    # the symmetric part of every valve's grid (same meridian lattice at
    # every azimuth) keeps its nodes on meridian planes; the core (a
    # Y-split) and the transition and outer rings take the asymmetry
    # (not the layer down to the piston: the piston plane is not normal to
    # the valve axis)
    inv = {i: k for k, i in t.keys.items()}

    def on_piston(idx):
        return any(isinstance(inv[i][2], tuple) and len(inv[i][2]) == 2 and inv[i][2][1] == 0
                   for i in idx if inv[i][0] == "v")

    revolutions = []
    for v in lm["valves"]:
        held = [f"{v['name']} {part}" for part in SYMMETRIC_PARTS]
        revolutions.append({
            "name": f"valve_{v['name']}",
            "point": v["centre"],
            "axis": v["axis"],
            "blocks": [b for b, (idx, tag) in enumerate(t.blocks) if tag in held and not on_piston(idx)],
        })
    topo = {
        "format": "koflcraft.block-topology",
        "format_version": "1.0",
        "vertices": [[x * MM for x in p] for p in t.points],
        "edges": edges,
        "blocks": blocks,
        "patches": patches,
        "surfaces": surfaces,
        "revolutions": revolutions,
    }
    with open(path, "w", newline="\n") as fh:
        json.dump(topo, fh, indent=None, separators=(",", ":"))
        fh.write("\n")
    total = sum(b["cells"][0] * b["cells"][1] * b["cells"][2] for b in blocks)
    return len(blocks), total


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--size", type=float, default=3.0, help="target cell size, mm")
    ap.add_argument("--output", default=os.path.join(HERE, "head-template.json"))
    args = ap.parse_args()
    lm = json.load(open(os.path.join(HERE, "head.landmarks.json")))
    names = step_faces(os.path.join(HERE, "head.step"))
    t, _ = build(lm, names, 8)
    nb, cells = write(t, lm, names, 8, args.output, args.size)
    print(json.dumps({"blocks": nb, "cells": cells, "vertices": len(t.points),
                      "sector_spans_deg": t.slant}))


if __name__ == "__main__":
    main()
