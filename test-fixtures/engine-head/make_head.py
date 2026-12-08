"""Write the 4-valve pent-roof engine head fixture (B3, block template).

The fluid of one cylinder of a four-valve head with two siamese ports, made
from round numbers; it belongs to no real engine (LIC-10). Lengths are in
millimetres while building; head.step stays in millimetres (the reader
converts), head.stl is written in metres.

Frame: z is the bore axis (up), x points from the intake side (x < 0) to the
exhaust side (x > 0), y is the crank axis direction.

- Liner: bore 86 mm (radius 43), from the flat piston at z = -10 up to the
  roof. Pent roof: two planes at 20 degrees that meet the liner 4 mm above
  the deck (z = 0) at x = -43 and x = 43 and the ridge (x = 0) at
  z = 4 + 43 tan 20.
- Valves: axes normal to their roof plane (20 degrees from the bore axis).
  Intake heads radius 14 at x = -19, y = +-21 in plan (where the axis
  meets the roof), exhaust heads radius 13 at x = 19, y = +-17. Each valve
  sits in a seat stack revolved about its axis: a recess (counterbore) of
  radius r + 2, 1.5 deep, cut into the roof, a 1.5 mm flat step, the 45 degree seat cone, a 60 degree throat
  chamfer, then the throat (port radius r - 2.5). The valve: face disc, a
  1 mm margin, the 45 degree seat face on the seat's cone, a quarter-round
  back (tulip) to the stem of radius 3.5. Valves are open: intake lift
  4 mm, exhaust 3 mm.
- Notches: the recess solid starts 2 mm below the roof plane (NOTCH). The
  intake recesses reach past the bore, so each cuts a notch into the top
  of the liner: 0.91 mm deep at the roof, 0.47 mm at its floor, a
  crescent 2 mm below the roof plane with two sharp tips. The exhaust
  recesses stay 3 mm inside the bore.
- Ports: each valve's branch leaves the throat along the valve axis (straight
  to 14 mm above the roof plane), bends outward (cubic Bezier) and rises
  25 degrees above the horizontal; its trunk starts at x = +-58, z = 48.
  The Bezier's arms (0.45 and 0.35 of its chord) keep the bend radius above
  1.6 port radii, so the inner wall of the bend never folds. Past 0.6 of the bend its section turns
  from round to D-shaped (flat side toward the other branch, square
  corners), and the D runs straight for 5 mm to the plane where the port's
  trunk starts. There the two branch ends lie 2 mm apart; with the flat
  2 mm nose between them they fill the trunk's section (two D's and the
  nose, a stadium with square corners at the nose), extruded 40 mm to the
  inlet or outlet. Each branch is one loft (a circle every millimetre along
  the throat, so the throat stays within 1 um of its cylinder) cut where
  the Bezier ends, its D end an extrusion of the cut face (straight; as
  the loft's last section it bulged 0.4 mm), and the trunk is built on the
  branch ends' own edges.
- Stem bosses: the stem leaves the branch through the port roof; a boss of
  radius 7 around it ends 2 mm below the lowest point where its cylinder
  meets the port wall, so its flat end is a full ring inside the port.
- Spark plug: a pocket of radius 6 at the ridge, 3 mm above it.

Patches (STL solids and STEP face names): piston, liner, roof_intake,
roof_exhaust, plug, and per valve v in in1, in2, ex1, ex2: recess_v
(counterbore wall and step), seat_v (45 degree cone and throat chamfer),
valve_v (face, margin, seat face, back), stem_v, boss_v; then port_intake,
port_exhaust (branches, trunk, divider), intake (inlet), exhaust (outlet).

landmarks.json gives the frames a block template maps by: bore axis and
radius, piston and deck heights, roof angle and ridge height, and per valve
its centre on the roof plane, axis, head radius, throat radius and lift.

Run: python3 make_head.py [--lift-in MM] [--lift-ex MM] [--prefix NAME]
Needs the gmsh Python module (pip install gmsh), run as a separate process
for fixture preparation only (never linked, AGENTS.md).
"""

import argparse
import hashlib
import json
import math
import os
import re
import struct
import sys

import gmsh

HERE = os.path.dirname(os.path.abspath(__file__))

BORE_R = 43.0
PISTON_Z = -10.0
EDGE_Z = 4.0                    # roof height where it meets the liner at x = +-43
ROOF_DEG = 20.0
T = math.tan(math.radians(ROOF_DEG))
RIDGE_Z = EDGE_Z + BORE_R * T
STEM_R = 3.5
BOSS_R = 7.0
BOSS_CLEAR = 2.0                # boss end face below the lowest port wall point at BOSS_R
PLUG_R = 6.0
RECESS = 2.0                    # recess radius over the valve head radius
NOTCH = 2.0                     # the recess solid starts this far below the roof plane
STRAIGHT = 14.0                 # straight branch along the valve axis, to s = 14
PLUG_DEPTH = 3.0
PORT_RISE_DEG = 25.0
TRUNK_LEN = 40.0
DIVIDER = 2.0
D_LEN = 5.0                     # straight D-shaped end of a branch before the trunk
TRUNK_X = 58.0                  # trunk start: plan distance from the bore axis
TRUNK_Z = 48.0                  # trunk start: height
ARMS = (0.45, 0.35)             # Bezier arms at the throat and at the D end, shares of the chord
MORPH_FROM = 0.6                # Bezier parameter where the branch starts to turn D-shaped
SECTIONS = 13                   # loft sections along the Bezier

VALVES = {
    # name: side (-1 intake, +1 exhaust), plan x, plan y, head radius
    "in1": (-1, -19.0, -21.0, 14.0),
    "in2": (-1, -19.0, 21.0, 14.0),
    "ex1": (1, 19.0, -17.0, 13.0),
    "ex2": (1, 19.0, 17.0, 13.0),
}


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


def roof_z(x):
    """Height of the pent roof above plan x."""
    return RIDGE_Z - abs(x) * T


def valve_frame(name, lift):
    side, x, y, r = VALVES[name]
    s, c = math.sin(math.radians(ROOF_DEG)), math.cos(math.radians(ROOF_DEG))
    axis = [side * s, 0.0, c]
    centre = [x, y, roof_z(x)]
    return {
        "name": name,
        "side": "intake" if side < 0 else "exhaust",
        "centre": centre,
        "axis": axis,
        "head_radius": r,
        "recess_radius": r + RECESS,
        "throat_radius": r - 2.5,
        "lift": lift,
    }


# Seat stack and valve profiles in the valve frame: (rho, s), s along the axis
# from the roof plane into the head.
def seat_profile(r):
    rt = r - 2.5
    s4 = 3.5 + (r - 1.5 - rt) * math.tan(math.radians(60.0))
    return [(0.0, -NOTCH), (r + RECESS, -NOTCH), (r + RECESS, 1.5), (r + 0.5, 1.5),
            (r - 1.5, 3.5), (rt, s4), (0.0, s4)], s4


def valve_profile(r, lift, top):
    """Closed valve: face at s = 1, margin to s = 2, seat face on the cone
    rho + s = r + 2 down to rho = r - 2, quarter-round back of radius
    r - 5.5 to the stem; then opened by `lift` (moved down the axis)."""
    rf = r - 2.0 - STEM_R
    s_back = 4.0
    s_stem = s_back + rf
    pts = [(0.0, 1.0), (r, 1.0), (r, 2.0), (r - 2.0, s_back)]
    arc = ((r - 2.0, s_stem), (STEM_R, s_stem))   # centre, end
    return [(p, q - lift) for p, q in pts], (arc[0][0], arc[0][1] - lift), \
        (arc[1][0], arc[1][1] - lift), top - lift


def to_world(f, rho_dir, rho, s):
    return add(add(f["centre"], mul(f["axis"], s)), mul(rho_dir, rho))


def revolve_profile(occ, f, poly, arc=None, top=None):
    """Revolve a profile (closed polygon in (rho, s), first and last point on
    the axis) about the valve axis; with `arc` = (centre, end) a quarter round
    from the last polygon point to `end`, then up the stem to `top`."""
    e = [0.0, 1.0, 0.0]                     # rho direction in the y = const plane
    rho_dir = unit(cross(e, f["axis"]))     # normal to y and to the axis
    tags = []
    pts = list(poly)
    for p in pts:
        tags.append(occ.addPoint(*to_world(f, rho_dir, p[0], p[1])))
    curves = []
    if arc is None:
        for i in range(len(tags)):
            curves.append(occ.addLine(tags[i], tags[(i + 1) % len(tags)]))
    else:
        centre, end = arc
        c = occ.addPoint(*to_world(f, rho_dir, centre[0], centre[1]))
        e1 = occ.addPoint(*to_world(f, rho_dir, end[0], end[1]))
        e2 = occ.addPoint(*to_world(f, rho_dir, end[0], top))
        e3 = occ.addPoint(*to_world(f, rho_dir, 0.0, top))
        for i in range(len(tags) - 1):
            curves.append(occ.addLine(tags[i], tags[i + 1]))
        curves.append(occ.addCircleArc(tags[-1], c, e1))
        curves.append(occ.addLine(e1, e2))
        curves.append(occ.addLine(e2, e3))
        curves.append(occ.addLine(e3, tags[0]))
    loop = occ.addCurveLoop(curves)
    surf = occ.addPlaneSurface([loop])
    out = occ.revolve([(2, surf)], *f["centre"], *f["axis"], 2.0 * math.pi)
    return [t for t in out if t[0] == 3]


def bezier_point(p, t):
    u = 1.0 - t
    return add(add(mul(p[0], u ** 3), mul(p[1], 3 * u * u * t)),
               add(mul(p[2], 3 * u * t * t), mul(p[3], t ** 3)))


def branch_path(f, side, y_end, s0=3.0, s1=STRAIGHT):
    """Centre line of a branch: straight along the valve axis from s0 to s1,
    then a cubic Bezier that ends D_LEN before the trunk plane along the
    trunk axis, then straight (the D-shaped end) to the trunk plane."""
    rise = math.radians(PORT_RISE_DEG)
    trunk_dir = [side * math.cos(rise), 0.0, math.sin(rise)]
    a = f["axis"]
    p0 = add(f["centre"], mul(a, s0))
    p1 = add(f["centre"], mul(a, s1))
    end = sub([side * TRUNK_X, y_end, TRUNK_Z], mul(trunk_dir, D_LEN))
    chord = norm(sub(end, p1))
    ctrl = [p1, add(p1, mul(a, ARMS[0] * chord)), sub(end, mul(trunk_dir, ARMS[1] * chord)), end]
    return p0, p1, ctrl, trunk_dir


def bezier_tangent(p, t):
    u = 1.0 - t
    d = add(add(mul(sub(p[1], p[0]), 3 * u * u), mul(sub(p[2], p[1]), 6 * u * t)),
            mul(sub(p[3], p[2]), 3 * t * t))
    return unit(d)


def section_frame(ctrl, t):
    """Centre, normal (n, the projection of +y) and binormal of the branch
    section at Bezier parameter t."""
    c = bezier_point(ctrl, t)
    tan = bezier_tangent(ctrl, t)
    yv = [0.0, 1.0, 0.0]
    n = unit(sub(yv, mul(tan, dot(yv, tan))))
    return c, n, cross(tan, n)


# Section corners (angles about the branch centre from +n, which points to
# +y): the D-shaped end has its flat divider side toward the other branch.
# The wire runs through six points; the D's divider corners are at 135 and
# 225 degrees (toward -n) for a branch at y > 0, mirrored for y < 0.
SECTION_DEG = (-45.0, 45.0, 90.0, 135.0, 225.0, 270.0)


def d_point(rt, deg):
    """The D section (divider toward -n) at the angle `deg`, matched to the
    circle: the half circle n >= 0, the top and bottom sides and the flat
    divider side at n = -rt."""
    d = deg % 360.0
    if d <= 90.0 or d >= 270.0:
        return (rt * math.cos(math.radians(d)), rt * math.sin(math.radians(d)))
    if d <= 135.0:
        return (-rt * (d - 90.0) / 45.0, rt)
    if d <= 225.0:
        return (-rt, rt - 2.0 * rt * (d - 135.0) / 90.0)
    return (-rt + rt * (d - 225.0) / 45.0, -rt)


def morph(t):
    """Share of the D shape at Bezier parameter t (smooth step)."""
    x = min(1.0, max(0.0, (t - MORPH_FROM) / (1.0 - MORPH_FROM)))
    return x * x * (3.0 - 2.0 * x)


def section_point(rt, deg, w, flip):
    cx, cy = rt * math.cos(math.radians(deg)), rt * math.sin(math.radians(deg))
    dx, dy = d_point(rt, deg)
    n, b = cx + w * (dx - cx), cy + w * (dy - cy)
    return (-n if flip else n), b


def section_wire(occ, ctrl, t, rt, flip, at=None, along=None):
    """Closed wire of six curves of the branch section at t: exact arcs while
    the section is round, arcs and lines at the D-shaped end (w = 1), B-splines
    in between. `at`/`along`: the frame of a section moved off the Bezier."""
    c, n, b = section_frame(ctrl, t)
    if at is not None:
        c = at
    w = morph(t) if along is None else 1.0

    def X(pn, pb):
        return add(c, add(mul(n, pn), mul(b, pb)))

    degs = list(SECTION_DEG)
    pts = [occ.addPoint(*X(*section_point(rt, d, w, flip))) for d in degs]
    centre = occ.addPoint(*c)
    curves = []
    for k in range(6):
        d0, d1 = degs[k], degs[(k + 1) % 6] + (360.0 if k == 5 else 0.0)
        a, z = pts[k], pts[(k + 1) % 6]
        straight = w == 1.0 and 90.0 <= d0 % 360.0 < 270.0
        if w == 0.0 or (w == 1.0 and not straight):
            curves.append(occ.addCircleArc(a, centre, z))
        elif straight:
            curves.append(occ.addLine(a, z))
        else:
            mid = [occ.addPoint(*X(*section_point(rt, d0 + (d1 - d0) * i / 12.0, w, flip)))
                   for i in range(1, 12)]
            curves.append(occ.addBSpline([a] + mid + [z]))
    return occ.addWire(curves), curves


def axis_exit(f, ctrl, p1, radius):
    """Smallest s at which the valve axis leaves the branch (distance to the
    centre line reaches the branch radius)."""
    curve = [p1] + [bezier_point(ctrl, i / 400.0) for i in range(401)]
    s = STRAIGHT
    while s < 120.0:
        q = add(f["centre"], mul(f["axis"], s))
        if min(norm(sub(q, c)) for c in curve) >= radius:
            return s
        s += 0.05
    raise SystemExit("valve axis never leaves its branch")


def in_branch(q, inf, rt):
    """Whether q lies inside the round part of a branch (closer than rt to
    its centre line: the straight part, the Bezier before MORPH_FROM)."""
    p0, p1 = inf["p0"], inf["p1"]
    d = sub(p1, p0)
    u = max(0.0, min(1.0, dot(sub(q, p0), d) / dot(d, d)))
    if norm(sub(q, add(p0, mul(d, u)))) < rt:
        return True
    return any(norm(sub(q, c)) < rt for c in inf["curve"])


def boss_level(f, inf):
    """Height s of the boss end face: BOSS_CLEAR below the lowest point where
    the cylinder of radius BOSS_R about the valve axis meets the port wall
    (so the end face is a full ring inside the port)."""
    rt = f["throat_radius"]
    inf["curve"] = [bezier_point(inf["ctrl"], i / 1000.0) for i in range(1001)
                    if i / 1000.0 <= MORPH_FROM]
    a = f["axis"]
    e2 = [0.0, 1.0, 0.0]
    e1 = cross(e2, a)
    low, where = 1e9, None
    for k in range(144):
        phi = 2.0 * math.pi * k / 144
        d = add(mul(e1, math.cos(phi) * BOSS_R), mul(e2, math.sin(phi) * BOSS_R))
        lo, hi = STRAIGHT, 120.0                    # inside at lo, outside at hi
        s = STRAIGHT
        while in_branch(add(add(f["centre"], mul(a, s)), d), inf, rt):
            s += 0.25
        lo, hi = s - 0.25, s
        for _ in range(40):
            m = 0.5 * (lo + hi)
            if in_branch(add(add(f["centre"], mul(a, m)), d), inf, rt):
                lo = m
            else:
                hi = m
        if lo < low:
            low, where = lo, add(add(f["centre"], mul(a, lo)), d)
    # the lowest wall point must lie on the round part of the branch, well
    # before the section turns D-shaped
    t_near = min(range(len(inf["curve"])), key=lambda i: norm(sub(where, inf["curve"][i]))) / 1000.0
    if t_near > MORPH_FROM - 0.1:
        raise SystemExit(f"boss meets the wall at t = {t_near:.2f}, too close to the D-shaped part")
    return low - BOSS_CLEAR


def build(lifts):
    occ = gmsh.model.occ
    frames = {v: valve_frame(v, lifts["intake" if VALVES[v][0] < 0 else "exhaust"]) for v in VALVES}
    top = RIDGE_Z + 60.0

    # Chamber: liner cylinder cut by the two roof half-spaces.
    cyl = occ.addCylinder(0, 0, PISTON_Z, 0, 0, RIDGE_Z + 20.0 - PISTON_Z, BORE_R)
    cutters = []
    for side in (-1, 1):
        # A big box above the roof plane of this side, rotated about the ridge.
        b = occ.addBox(-200.0, -100, RIDGE_Z, 400.0, 200, 100)
        occ.rotate([(3, b)], 0, 0, RIDGE_Z, 0, 1, 0, side * math.radians(ROOF_DEG))
        cutters.append((3, b))
    chamber, _ = occ.cut([(3, cyl)], cutters)

    pieces = list(chamber)
    # Spark plug pocket.
    pieces.append((3, occ.addCylinder(0, 0, RIDGE_Z - 3.0, 0, 0, 3.0 + PLUG_DEPTH, PLUG_R)))

    info = {}
    for v, f in frames.items():
        r = f["head_radius"]
        poly, s4 = seat_profile(r)
        pieces += revolve_profile(occ, f, poly)
        side = VALVES[v][0]
        y_plan = VALVES[v][2]
        rt = f["throat_radius"]
        y_end = math.copysign(rt + DIVIDER / 2.0, y_plan)
        p0, p1, ctrl, trunk_dir = branch_path(f, side, y_end, s0=s4 - 1.0)
        trunk_start = add(ctrl[3], mul(trunk_dir, D_LEN))
        # One loft per branch: round along the valve axis from s4 - 1 (inside
        # the seat stack) to STRAIGHT, round along the Bezier up to
        # MORPH_FROM, then turning D-shaped (divider side toward y = 0), and
        # the same D moved D_LEN along the trunk axis to the trunk plane.
        # A circle every millimetre along the axis keeps the throat within
        # 1 um of its cylinder (with two circles the loft bulged 0.27 mm);
        # none at s4, where the chamfer meets the throat (the union fails).
        # Over the straight D end the B-spline through the sections
        # overshoots the bend's turn by 0.4 mm, so the loft is cut at the
        # Bezier's end and its D end face extruded instead (straight). A
        # loft without the last section changes the throat enough that the
        # union with the seat stack fails.
        flip = y_plan < 0.0
        wires = []
        circles = [s4 - 1.0, s4 - 0.5] + [s4 + 0.5 + i for i in range(int(STRAIGHT - s4 - 0.5))]
        for s_ in circles:
            wires.append(section_wire(occ, ctrl, 0.0, rt, flip, at=add(f["centre"], mul(f["axis"], s_)))[0])
        wires += [section_wire(occ, ctrl, i / (SECTIONS - 1), rt, flip)[0] for i in range(SECTIONS)]
        wires.append(section_wire(occ, ctrl, 1.0, rt, flip, at=trunk_start, along=True)[0])
        loft = [t for t in occ.addThruSections(wires, makeSolid=True, makeRuled=False) if t[0] == 3]
        beyond = occ.addCylinder(*ctrl[3], *mul(trunk_dir, 2.0 * D_LEN), 2.0 * rt)
        loft, _ = occ.cut(loft, [(3, beyond)])
        occ.synchronize()
        ends = [t for _, t in gmsh.model.getBoundary(loft, oriented=False)
                if norm(sub(list(occ.getCenterOfMass(2, t)), ctrl[3])) < 0.5 * rt]
        if len(loft) != 1 or len(ends) != 1:
            raise SystemExit(f"{v}: the loft's cut gave {len(loft)} solids and {len(ends)} D-shaped ends")
        d_end = [t for t in occ.extrude([(2, ends[0])], *mul(trunk_dir, D_LEN)) if t[0] == 3]
        pieces += loft + d_end
        info[v] = {"s4": s4, "ctrl": ctrl, "p0": p0, "p1": p1, "trunk_dir": trunk_dir, "y_end": y_end,
                   "trunk_start": trunk_start, "loft": d_end[0][1], "flip": flip, "circles": circles}
    occ.synchronize()

    # Trunks: the two D-shaped branch ends and the flat nose between them
    # (built on the branch ends' own edges, so the faces match exactly),
    # extruded TRUNK_LEN along the trunk axis: a stadium section.
    trunks = {}
    for side, name, vs in ((-1, "intake", ("in1", "in2")), (1, "exhaust", ("ex1", "ex2"))):
        rt = frames[vs[0]]["throat_radius"]
        yc = rt + DIVIDER / 2.0
        d = info[vs[0]]["trunk_dir"]
        end = info[vs[0]]["trunk_start"]
        centre = [end[0], 0.0, end[2]]
        caps, dividers = [], []
        for v in vs:
            inf = info[v]
            cap = None
            for _, ft in gmsh.model.getBoundary([(3, inf["loft"])], oriented=False):
                if norm(sub(list(occ.getCenterOfMass(2, ft)), inf["trunk_start"])) < 0.5 * rt:
                    cap = ft
            if cap is None:
                raise SystemExit(f"{v}: no D-shaped end face")
            caps.append(cap)
            # the divider edge: the cap edge through the point at -rt (or +rt) along y
            target = add(inf["trunk_start"], [0.0, (rt if inf["flip"] else -rt), 0.0])
            div = min((e for _, e in gmsh.model.getBoundary([(2, cap)], oriented=False)),
                      key=lambda e: norm(sub(list(occ.getCenterOfMass(1, e)), target)))
            dividers.append(div)
        ends = [[t for _, t in gmsh.model.getBoundary([(1, e)], oriented=False)] for e in dividers]

        def z_of(pt):
            return gmsh.model.getValue(0, pt, [])[2]

        (a0, a1), (b0, b1) = [sorted(pts, key=z_of) for pts in ends]
        nose_loop = occ.addCurveLoop([dividers[0], occ.addLine(a1, b1), dividers[1], occ.addLine(b0, a0)],
                                     )
        nose = occ.addPlaneSurface([nose_loop])
        ext = occ.extrude([(2, caps[0]), (2, nose), (2, caps[1])], *mul(d, TRUNK_LEN))
        pieces += [t for t in ext if t[0] == 3]
        occ.synchronize()
        trunks[name] = {"centre": centre, "dir": d, "half_width": yc + rt, "radius": rt,
                        "inlet_centre": add(centre, mul(d, TRUNK_LEN)), "y_centres": [-yc, yc]}

    fluid, _ = occ.fuse([pieces[0]], pieces[1:])

    # Valves, stems and bosses.
    tools = []
    for v, f in frames.items():
        r = f["head_radius"]
        poly, c, end, topv = valve_profile(r, f["lift"], top)
        tools += revolve_profile(occ, f, poly, arc=(c, end), top=topv + f["lift"])
        s_exit = axis_exit(f, info[v]["ctrl"], info[v]["p1"], f["throat_radius"])
        s_boss = boss_level(f, info[v])
        base = add(f["centre"], mul(f["axis"], s_boss))
        tools.append((3, occ.addCylinder(*base, *mul(f["axis"], 80.0), BOSS_R)))
        info[v]["s_exit"] = s_exit
        info[v]["s_boss"] = s_boss
    fluid, _ = occ.cut(fluid, tools)
    occ.synchronize()
    # Drop what the booleans and the lofts left over (sweep profiles,
    # section faces, section wires and their points).
    keep = {t for _, t in gmsh.model.getBoundary(fluid, oriented=False)}
    occ.remove([(2, t) for _, t in gmsh.model.getEntities(2) if t not in keep], recursive=True)
    occ.synchronize()
    faces = [(2, t) for t in keep]
    curves = {t for _, t in gmsh.model.getBoundary(faces, combined=False, oriented=False)}
    points = {t for _, t in gmsh.model.getBoundary([(1, t) for t in curves], combined=False, oriented=False)}
    occ.remove([(1, t) for _, t in gmsh.model.getEntities(1) if t not in curves])
    occ.remove([(0, t) for _, t in gmsh.model.getEntities(0) if t not in points])
    occ.synchronize()
    vols = gmsh.model.getEntities(3)
    if len(vols) != 1:
        raise SystemExit(f"expected one fluid volume, got {len(vols)}")
    return frames, info, trunks


def classify(frames, info, trunks):
    """Patch name of every surface, from points of its mesh."""
    names = {}
    for _, tag in gmsh.model.getEntities(2):
        nodes, coords, _ = gmsh.model.mesh.getNodes(2, tag, includeBoundary=False)
        if len(nodes) == 0:
            nodes, coords, _ = gmsh.model.mesh.getNodes(2, tag, includeBoundary=True)
        pts = [coords[3 * i:3 * i + 3] for i in range(len(nodes))]
        names[tag] = patch_of(pts, frames, info, trunks, tag)
    return names


def patch_of(pts, frames, info, trunks, tag):
    tol = 1e-3

    def all_(pred):
        return all(pred(p) for p in pts)

    if all_(lambda p: abs(p[2] - PISTON_Z) < tol):
        return "piston"
    if all_(lambda p: abs(math.hypot(p[0], p[1]) - BORE_R) < tol):
        return "liner"
    if all_(lambda p: math.hypot(p[0], p[1]) <= PLUG_R + tol and p[2] >= roof_z(p[0]) - tol):
        return "plug"
    for name, t in trunks.items():
        if all_(lambda p: abs(dot(sub(p, t["inlet_centre"]), t["dir"])) < tol):
            return name
    for v, f in frames.items():
        r = f["head_radius"]
        rt = f["throat_radius"]
        s4 = info[v]["s4"]

        def local(p):
            d = sub(p, f["centre"])
            s = dot(d, f["axis"])
            rho = norm(sub(d, mul(f["axis"], s)))
            return rho, s

        loc = [local(p) for p in pts]
        if all(abs(rho - STEM_R) < tol for rho, s in loc):
            return "stem_" + v
        if all(abs(rho - BOSS_R) < tol or (abs(s - info[v]["s_boss"]) < tol and rho <= BOSS_R + tol)
               for rho, s in loc):
            return "boss_" + v
        lift = f["lift"]
        # Valve: below its stem start, inside the head radius, around the closed valve's s range.
        s_stem = 4.0 + (r - 2.0 - STEM_R) - lift
        if all(rho <= r + tol and 1.0 - lift - tol <= s <= s_stem + tol for rho, s in loc):
            # The valve's surfaces lie on its profile; the seat cone is outside it.
            if all(on_valve(rho, s, r, lift, tol) for rho, s in loc):
                return "valve_" + v
        if all((abs(rho - (r + RECESS)) < tol and -NOTCH - tol <= s <= 1.5 + tol)
               or (abs(s + NOTCH) < tol and rho <= r + RECESS + tol)
               or (abs(s - 1.5) < tol and r + 0.5 - tol <= rho <= r + RECESS + tol)
               for rho, s in loc):
            return "recess_" + v
        if all(1.5 - tol <= s <= s4 + tol and rt - tol <= rho <= r + 0.5 + tol for rho, s in loc):
            return "seat_" + v
    for side, name in ((-1, "roof_intake"), (1, "roof_exhaust")):
        if all_(lambda p: abs(p[2] - roof_z(p[0])) < tol and side * p[0] >= -tol):
            return name
    xs = [p[0] for p in pts]
    if max(xs) <= 1.0:
        return "port_intake"
    if min(xs) >= -1.0:
        return "port_exhaust"
    raise SystemExit(f"surface {tag} matches no patch")


def on_valve(rho, s, r, lift, tol):
    s = s + lift
    if abs(s - 1.0) < tol:
        return True                                   # face
    if abs(rho - r) < tol and 1.0 - tol <= s <= 2.0 + tol:
        return True                                   # margin
    if abs(rho + s - (r + 2.0)) < tol and 2.0 - tol <= s <= 4.0 + tol:
        return True                                   # seat face
    cx, cs, rf = r - 2.0, 4.0 + (r - 2.0 - STEM_R), r - 2.0 - STEM_R
    return abs(math.hypot(rho - cx, s - cs) - rf) < tol   # back


PATCH_ORDER = ["piston", "liner", "roof_intake", "roof_exhaust", "plug"]
for _v in VALVES:
    PATCH_ORDER += [f"recess_{_v}", f"seat_{_v}", f"valve_{_v}", f"stem_{_v}", f"boss_{_v}"]
PATCH_ORDER += ["port_intake", "port_exhaust", "intake", "exhaust"]


ROLES = {"intake": "inlet", "exhaust": "outlet"}


def boss_rim(f, names):
    """Where the boss cylinder leaves the port wall: the height s (m) of the
    rim at every whole degree of azimuth phi about the valve axis (phi from
    e1 = y x axis toward +y, as the block template measures it), sampled
    from the CAD edges the boss's cylinder face shares with the port."""
    v = f["name"]
    cyl = [t for t, n in names.items() if n == "boss_" + v and gmsh.model.getType(2, t) == "Cylinder"]
    port = [t for t, n in names.items() if n == "port_" + f["side"]]

    def curves(tags):
        return {c for _, c in gmsh.model.getBoundary([(2, t) for t in tags], combined=False, oriented=False)}

    rim = curves(cyl) & curves(port)
    if not rim:
        raise SystemExit(f"{v}: the boss meets no port face")
    a = f["axis"]
    e2 = [0.0, 1.0, 0.0]
    e1 = cross(e2, a)
    samples = []
    for c in rim:
        lo, hi = gmsh.model.getParametrizationBounds(1, c)
        us = [lo[0] + (hi[0] - lo[0]) * i / 400 for i in range(401)]
        xyz = gmsh.model.getValue(1, c, us)
        for i in range(len(us)):
            d = sub(xyz[3 * i:3 * i + 3], f["centre"])
            samples.append((math.degrees(math.atan2(dot(d, e2), dot(d, e1))) % 360.0, dot(d, a)))
    samples.sort()
    if max(b[0] - a_[0] for a_, b in zip(samples, samples[1:] + [(samples[0][0] + 360.0, 0.0)])) > 1.0:
        raise SystemExit(f"{v}: the boss rim has a gap in azimuth")
    out = []
    for deg in range(360):
        # linear between the samples on either side (cyclic)
        j = next((i for i, p in enumerate(samples) if p[0] >= deg), len(samples))
        p0 = samples[j - 1] if j > 0 else (samples[-1][0] - 360.0, samples[-1][1])
        p1 = samples[j] if j < len(samples) else (samples[0][0] + 360.0, samples[0][1])
        w = 0.0 if p1[0] == p0[0] else (deg - p0[0]) / (p1[0] - p0[0])
        out.append(round((p0[1] + w * (p1[1] - p0[1])) * 1e-3, 12))
    return out


def write_stl(path, names):
    """Binary STL in metres, facets grouped by patch in PATCH_ORDER, and its
    patch map (koflcraft.patch-map) beside it."""
    by_patch = {p: [] for p in PATCH_ORDER}
    for _, tag in gmsh.model.getEntities(2):
        by_patch[names[tag]].append(tag)
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    xyz = {int(t): coords[3 * i:3 * i + 3] for i, t in enumerate(node_tags)}
    facets = []
    facet_patch = []
    for k, patch in enumerate(PATCH_ORDER):
        for tag in sorted(by_patch[patch]):
            types, _, conn = gmsh.model.mesh.getElements(2, tag)
            for et, c in zip(types, conn):
                if et != 2:
                    raise SystemExit("expected triangles")
                for i in range(0, len(c), 3):
                    tri = [[1e-3 * q for q in xyz[int(c[i + m])]] for m in range(3)]
                    n = cross(sub(tri[1], tri[0]), sub(tri[2], tri[0]))
                    if norm(n) == 0.0:
                        raise SystemExit("degenerate facet")
                    facets.append((unit(n), tri))
                    facet_patch.append(k)
    data = bytearray(b"KoflCraft engine-head fixture, binary STL, metres".ljust(80, b" "))
    data += struct.pack("<I", len(facets))
    for n, tri in facets:
        data += struct.pack("<12fH", *n, *tri[0], *tri[1], *tri[2], 0)
    with open(path, "wb") as fh:
        fh.write(data)
    pmap = {
        "format": "koflcraft.patch-map",
        "format_version": "1.0",
        "source_sha256": hashlib.sha256(bytes(data)).hexdigest(),
        "facet_count": len(facets),
        "patches": [{"name": p, "role": ROLES.get(p, "wall")} for p in PATCH_ORDER],
        "facet_patch": facet_patch,
    }
    with open(path[:-4] + ".patches.json", "w", newline="\n") as fh:
        json.dump(pmap, fh, separators=(",", ":"))
        fh.write("\n")
    return len(facets)


def name_step_faces(path, names_in_shell_order):
    """Give every ADVANCED_FACE its patch name; names come in the order of
    the CLOSED_SHELL's face list (the order readers number the faces in)."""
    with open(path) as fh:
        text = fh.read()
    m = re.search(r"CLOSED_SHELL\('',\(([^)]*)\)\)", text)
    if m is None:
        raise SystemExit("no CLOSED_SHELL in the STEP file")
    ids = [x.strip() for x in m.group(1).split(",")]
    if len(ids) != len(names_in_shell_order):
        raise SystemExit(f"{len(ids)} faces in the shell, {len(names_in_shell_order)} names")
    for ref, name in zip(ids, names_in_shell_order):
        pat = re.compile(re.escape(ref) + r" = ADVANCED_FACE\(''")
        text, n = pat.subn(f"{ref} = ADVANCED_FACE('{name}'", text)
        if n != 1:
            raise SystemExit(f"face {ref} not found once")
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


def face_signature(tag):
    """Kind, centre of mass and area of a face (exact, unlike its box)."""
    occ = gmsh.model.occ
    return gmsh.model.getType(2, tag), list(occ.getCenterOfMass(2, tag)) + [occ.getMass(2, tag)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lift-in", type=float, default=4.0, help="intake valve lift, mm")
    ap.add_argument("--lift-ex", type=float, default=3.0, help="exhaust valve lift, mm")
    ap.add_argument("--prefix", default="head", help="output name (in this folder)")
    ap.add_argument("--size", type=float, default=2.5, help="largest STL facet edge, mm")
    args = ap.parse_args()

    gmsh.initialize(["-noenv"])
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("head")
    frames, info, trunks = build({"intake": args.lift_in, "exhaust": args.lift_ex})

    surfaces = [t for _, t in gmsh.model.getEntities(2)]
    signatures = [face_signature(t) for t in surfaces]

    gmsh.option.setNumber("Mesh.MeshSizeMax", args.size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.1)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)
    names = classify(frames, info, trunks)
    missing = [p for p in PATCH_ORDER if p not in names.values()]
    if missing:
        raise SystemExit(f"patches without a face: {missing}")

    rims = {v: boss_rim(f, names) for v, f in frames.items()}

    step = os.path.join(HERE, args.prefix + ".step")
    stl = os.path.join(HERE, args.prefix + ".stl")
    gmsh.write(step)
    facets = write_stl(stl, names)
    gmsh.finalize()

    # Re-import the STEP file: OpenCASCADE numbers its faces in the shell's
    # order; match each to a face of the model by type and box.
    gmsh.initialize(["-noenv"])
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.importShapes(step)
    gmsh.model.occ.synchronize()
    back = [face_signature(t) for _, t in gmsh.model.getEntities(2)]
    gmsh.finalize()
    # Take the face of the same kind with the closest centre and area, one
    # to one.
    shell_names = []
    used = set()
    for kind, box in back:
        def gap(i):
            return max(abs(a - b) for a, b in zip(signatures[i][1], box))
        cands = [i for i in range(len(surfaces)) if signatures[i][0] == kind]
        best = min(cands, key=gap) if cands else None
        if best is None or gap(best) > 1e-3 or best in used:
            raise SystemExit(f"STEP face {kind} {box} matches no face of the model")
        used.add(best)
        shell_names.append(names[surfaces[best]])
    name_step_faces(step, shell_names)

    def r6(v):
        return [round(x * 1e-3, 9) for x in v]

    landmarks = {
        "format": "koflcraft.engine-landmarks",
        "format_version": "1.0",
        "units": "m",
        "bore": {"axis": [0.0, 0.0, 1.0], "centre": [0.0, 0.0, 0.0], "radius": BORE_R * 1e-3},
        "piston_z": PISTON_Z * 1e-3,
        "deck_z": 0.0,
        "roof": {"angle_deg": ROOF_DEG, "ridge_z": round(RIDGE_Z * 1e-3, 12),
                 "edge_z": EDGE_Z * 1e-3, "ridge_direction": [0.0, 1.0, 0.0]},
        "plug": {"centre": [0.0, 0.0, round(RIDGE_Z * 1e-3, 12)], "radius": PLUG_R * 1e-3,
                 "depth": PLUG_DEPTH * 1e-3},
        "valves": [
            {"name": v, "side": f["side"], "centre": r6(f["centre"]), "axis": f["axis"],
             "head_radius": f["head_radius"] * 1e-3, "recess_radius": f["recess_radius"] * 1e-3,
             "throat_radius": f["throat_radius"] * 1e-3, "stem_radius": STEM_R * 1e-3,
             "notch_depth": NOTCH * 1e-3,
             "lift": f["lift"] * 1e-3, "boss_s": round(info[v]["s_boss"] * 1e-3, 9),
             "boss_radius": BOSS_R * 1e-3,
             "boss_rim": rims[v],
             "branch": {"bezier": [r6(p) for p in info[v]["ctrl"]], "straight_from": round((info[v]["s4"] - 1.0) * 1e-3, 12),
                        "circles_s": [round(s_ * 1e-3, 12) for s_ in info[v]["circles"]],
                        "bezier_sections": SECTIONS, "d_from": MORPH_FROM, "d_length": D_LEN * 1e-3,
                        "d_flat_toward_minus_n": not info[v]["flip"],
                        "section_corners_deg": list(SECTION_DEG)}}
            for v, f in frames.items()],
        "ports": [
            {"name": n, "trunk_start": r6(t["centre"]), "direction": t["dir"],
             "opening_centre": r6(t["inlet_centre"]), "half_width": t["half_width"] * 1e-3,
             "radius": t["radius"] * 1e-3}
            for n, t in trunks.items()],
    }
    with open(os.path.join(HERE, args.prefix + ".landmarks.json"), "w", newline="\n") as fh:
        json.dump(landmarks, fh, indent=1)
        fh.write("\n")
    counts = {}
    for t in surfaces:
        counts[names[t]] = counts.get(names[t], 0) + 1
    print(json.dumps({"faces": len(surfaces), "facets": facets, "patches": counts}))


if __name__ == "__main__":
    sys.exit(main())
