"""Port blocks of the engine head template (B3, part 2), imported by
make_template.py.

Each branch is a swept O-grid from the throat cut to the trunk start: a
tensor core and a ring of blocks round it whose spokes (ring block sides)
end on the section corners of the branch loft (-45, 45, 90, 135, 225 and
270 degrees in the section frame, and halfway between them on the intake
side). The core has 4 x 2 blocks on the intake (12 ring blocks), 2 x 1 on
the exhaust (6). At the D-shaped end 135 and 225 are the D's square
corners. The trunk takes both D ends and a strip of blocks over the
divider's flat nose between them, swept straight to the inlet or outlet.

Stations along a branch: the throat cut (where the valve stack's channel
ends), the loft's sections at t = 0, 1/6, 3/4 and 1 along the Bezier, and
the trunk start. Wall vertices lie on loft sections, so they are on the
exact faces; wall edges between stations run through the sections in
between. At the cut the spokes are the throat's sectors (the valve's
region corners); they turn onto the section corners from t = 1/6 to 3/4.

The valve stem crosses the branch, and from the boss end on the boss
(radius 7) round it, until the boss leaves the port wall at its rim. So
the branch's core from the cut to 3/4 and the ring blocks over the boss
hole between 1/6 and 3/4 give way to an O-grid insert: every face of
their union but the cut and the port wall over the hole gets a ring
block between it and its copy on the stem collar or the boss. The stem
collar is a column of blocks from the stem (3.5) to the boss radius,
from the cut to t = 0 to the boss end, held on the valve's meridian
planes with its channel; the copies lie on the collar's outer face, the
boss end ring, the boss cylinder (laid out by a Tutte embedding on the
unrolled boss) and the rim (sampled from the CAD edges, landmark
boss_rim). A pattern search then moves the free corners (the core's at
1/6 and 3/4, the copies on the boss and along the rim) to the lowest
condition numbers of the blocks round them; a block with a curved edge
is measured on its 20-node hexahedron, on the boss in the valve's
cylinder coordinates, and held above a scaled Jacobian of 0.2, so the
transfinite grid folds no cell.

Section frame (as make_head.py builds the loft): centre on the branch's
centre line, n the part of +y normal to the tangent, b = tangent x n; the
angle from +n toward +b, mirrored in n for a branch whose flat side faces
+n (y < 0).

Standard library only.
"""

import math

CORE = 0.55                            # core corners at this share of the way to the wall corners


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


def lerp(a, b, f):
    return add(a, mul(sub(b, a), f))


def bezier_point(p, t):
    u = 1.0 - t
    return add(add(mul(p[0], u ** 3), mul(p[1], 3 * u * u * t)),
               add(mul(p[2], 3 * u * t * t), mul(p[3], t ** 3)))


def bezier_tangent(p, t):
    u = 1.0 - t
    d = add(add(mul(sub(p[1], p[0]), 3 * u * u), mul(sub(p[2], p[1]), 6 * u * t)),
            mul(sub(p[3], p[2]), 3 * t * t))
    return unit(d)


def section_frame(ctrl, t):
    c = bezier_point(ctrl, t)
    tan = bezier_tangent(ctrl, t)
    yv = [0.0, 1.0, 0.0]
    n = unit(sub(yv, mul(tan, dot(yv, tan))))
    return c, n, cross(tan, n)


def d_point(rt, deg):
    """The D section (flat side at n = -rt) at the angle deg."""
    d = deg % 360.0
    if d <= 90.0 or d >= 270.0:
        return (rt * math.cos(math.radians(d)), rt * math.sin(math.radians(d)))
    if d <= 135.0:
        return (-rt * (d - 90.0) / 45.0, rt)
    if d <= 225.0:
        return (-rt, rt - 2.0 * rt * (d - 135.0) / 90.0)
    return (-rt + rt * (d - 225.0) / 45.0, -rt)


def section_point(rt, deg, w, flip):
    cx, cy = rt * math.cos(math.radians(deg)), rt * math.sin(math.radians(deg))
    dx, dy = d_point(rt, deg)
    n, b = cx + w * (dx - cx), cy + w * (dy - cy)
    return (-n if flip else n), b


def bspline(ctrl, u, degree=3):
    """Point at u in [0, 1] of the clamped uniform B-spline with control
    points ctrl (2D), by de Boor's algorithm."""
    m = len(ctrl) - 1
    spans = m - degree + 1
    knots = [0.0] * (degree + 1) + [i / spans for i in range(1, spans)] + [1.0] * (degree + 1)
    u = min(max(u, 0.0), 1.0)
    k = degree
    while k < m and knots[k + 1] <= u:
        k += 1
    dpts = [list(ctrl[j]) for j in range(k - degree, k + 1)]
    for r in range(1, degree + 1):
        for j in range(degree, r - 1, -1):
            i = j + k - degree
            den = knots[i + degree - r + 1] - knots[i]
            a = 0.0 if den == 0.0 else (u - knots[i]) / den
            dpts[j] = [(1.0 - a) * dpts[j - 1][q] + a * dpts[j][q] for q in range(2)]
    return dpts[degree][0], dpts[degree][1]


def morph(t, t0):
    x = min(1.0, max(0.0, (t - t0) / (1.0 - t0)))
    return x * x * (3.0 - 2.0 * x)


# spokes in the section frame (degrees) and the core's tensor grid: the
# right side (-45..45) and the flat side (135..225) get R segments, the top
# (45..135) and bottom (225..315) T segments
SPOKES = {
    "intake": ([-45.0, 0.0, 45.0, 67.5, 90.0, 112.5, 135.0, 180.0, 225.0, 247.5, 270.0, 292.5], 2, 4),
    "exhaust": ([-45.0, 45.0, 90.0, 135.0, 225.0, 270.0], 1, 2),
}


def grid_of_spokes(R, T):
    """(u, v) of each spoke's core node on the boundary of the T x R core
    grid, in spoke order (from -45 counter-clockwise)."""
    out = []
    for i in range(R):                 # right side: A (T, 0) up to B (T, R)
        out.append((T, i))
    for i in range(T):                 # top: B (T, R) to C (0, R)
        out.append((T - i, R))
    for i in range(R):                 # flat side: C (0, R) down to D (0, 0)
        out.append((0, R - i))
    for i in range(T):                 # bottom: D (0, 0) to A (T, 0)
        out.append((i, 0))
    return out


class Branch:
    """Geometry of one branch from the landmarks (mm)."""

    def __init__(self, v, port):
        mm = 1e3
        br = v["branch"]
        self.name = v["name"]
        self.side = v["side"]
        self.ctrl = [mul(p, mm) for p in br["bezier"]]
        self.rt = v["throat_radius"] * mm
        self.flip = not br["d_flat_toward_minus_n"]
        self.d_from = br["d_from"]
        self.sections = br["bezier_sections"]
        self.centre = mul(v["centre"], mm)
        self.axis = v["axis"]
        self.trunk_dir = port["direction"]
        self.trunk_start = add(self.ctrl[3], mul(self.trunk_dir, br["d_length"] * mm))
        self.spokes, self.R, self.T = SPOKES[self.side]
        self.corners_deg = br["section_corners_deg"]

    def frame(self, where):
        """(centre, n, b, w) of a station: ('cut', s), ('t', t) or ('d',)."""
        if where[0] == "cut":
            _, n, b = section_frame(self.ctrl, 0.0)
            return add(self.centre, mul(self.axis, where[1])), n, b, 0.0
        if where[0] == "t":
            c, n, b = section_frame(self.ctrl, where[1])
            return c, n, b, morph(where[1], self.d_from)
        _, n, b = section_frame(self.ctrl, 1.0)
        return self.trunk_start, n, b, 1.0

    def wall(self, where, deg):
        """The loft's wall point at the section angle deg. Between round and
        D-shaped the loft's section curves are cubic B-splines whose 13
        control points lie on the blended outline (as make_head.py builds
        them): the point there is the curve's at the share of its angle
        range, not the outline's."""
        c, n, b, w = self.frame(where)
        if 0.0 < w < 1.0:
            pn, pb = self.spline_point(deg, w)
        else:
            pn, pb = section_point(self.rt, deg, w, self.flip)
        return add(c, add(mul(n, pn), mul(b, pb)))

    def spline_point(self, deg, w):
        d = deg % 360.0
        corners = sorted(x % 360.0 for x in self.corners_deg)
        for i, a0 in enumerate(corners):
            a1 = corners[(i + 1) % len(corners)] + (360.0 if i == len(corners) - 1 else 0.0)
            dd = d if d >= a0 else d + 360.0
            if a0 - 1e-9 <= dd <= a1 + 1e-9:
                ctrl = [section_point(self.rt, a0 + (a1 - a0) * k / 12.0, w, self.flip) for k in range(13)]
                return bspline(ctrl, (dd - a0) / (a1 - a0))
        raise SystemExit(f"{self.name}: angle {deg} on no section curve")

    def theta_of_phi(self, phi):
        """Section angle (deg) at the cut of the valve azimuth phi (rad)."""
        d = math.degrees(phi)
        return (270.0 - d) if self.flip else (d - 90.0)


def wrap_deg(a):
    return (a + 180.0) % 360.0 - 180.0


def match_spokes(br, phis):
    """Throat sector j of every section spoke k: the cyclic match (in the
    same turning sense) with the least squared angle between them."""
    n = len(br.spokes)
    if len(phis) != n:
        raise SystemExit(f"{br.name}: {len(phis)} throat sectors for {n} port spokes")
    th = [br.theta_of_phi(p) for p in phis]
    step = -1 if br.flip else 1
    best = None
    for m in range(n):
        js = [(m + step * k) % n for k in range(n)]
        cost = sum(wrap_deg(br.spokes[k] - th[js[k]]) ** 2 for k in range(n))
        if best is None or cost < best[0]:
            best = (cost, js)
    return best[1], th


def build_ports(t, lm, s_cut):
    """Add the port blocks to Topology t, joined at the throat cut to the
    valve stacks that build_valve made (with ports=True)."""
    ports = {p["name"]: p for p in lm["ports"]}
    branches = {}
    for v in lm["valves"]:
        br = Branch(v, ports[v["side"]])
        branches[br.name] = br
        build_branch(t, br, v, t.valves[br.name]["phis"], s_cut)
    for side, (a, b) in (("intake", ("in1", "in2")), ("exhaust", ("ex1", "ex2"))):
        build_trunk(t, branches[a], branches[b], ports[side])
    return branches


# stations along a branch: the throat cut, the loft's sections at these t,
# the trunk start. The stem collar's O-grid takes the core from the cut up
# to 3/4 and the ring blocks over the boss hole between 1/6 and 3/4.
T_STATIONS = [0.0, 1.0 / 6.0, 0.75, 1.0]
BLEND = {0: 0.0, 1: 0.0, 2: 0.2}       # share of the spokes' turn from the throat sectors to the section corners
EXIT = (2, 3)                           # stations of the boss hole's open face
LIFT = 3.0                              # mm: the core corners at 1/6 rise toward this far below the boss end
LIFT_SHARE = (0.0, 0.5, 1.0)            # share of that rise: under the hole, at its sides, elsewhere
RADIAL = 0.5                            # core corners at 1/6: share of the way from the boss radius to the wall
HOLE_MARGIN = 1.0                       # mm: ring blocks whose wall comes this close to the boss open up
MIN_GAP = 4.0                           # deg: least azimuth between two nodes on the boss rim


def stations(br, s_cut):
    return [("cut", s_cut)] + [("t", x) for x in T_STATIONS] + [("d",)]


def build_branch(t, br, v, phis, s_cut):
    name = br.name
    js, th_cut = match_spokes(br, phis)
    n = len(br.spokes)
    sts = stations(br, s_cut)
    uv = grid_of_spokes(br.R, br.T)
    corners = [k for k, d in enumerate(br.spokes) if d in (-45.0, 45.0, 135.0, 225.0)]
    br.js, br.uv, br.n_stations = js, uv, len(sts)
    vf = ValveFrame(v)
    rb = v["boss_radius"] * 1e3
    rt = br.rt
    rm = 0.5 * (rb + rt)
    s_boss = v["boss_s"] * 1e3

    def theta(i, k):
        k %= n
        f = BLEND.get(i, 1.0)
        a = th_cut[js[k]]
        return a + f * wrap_deg(br.spokes[k] - a)

    def W(i, k):
        return ("port", name, "W", i, k % n)

    def G(i, u, w):
        return ("port", name, "G", i, u, w)

    br.W, br.G, br.theta = W, G, theta

    def bend_point(i, pa, pb):
        """The middle of a ring edge of the core at station i (None for a
        straight one): at t = 0 arcs about the valve axis (the section is
        normal to it); at 1/6 an edge bends only where its chord would come
        closer to the boss cylinder than halfway from its ends."""
        ra, fa, sa = vf.local(pa)
        rb_, fb, sb = vf.local(pb)
        fm = fa + 0.5 * wrap_rad(fb - fa)
        if i == 1:
            return vf.P(0.5 * (ra + rb_), fm, 0.5 * (sa + sb))
        need = rb + 0.5 * (min(ra, rb_) - rb)
        if vf.local(lerp(pa, pb, 0.5))[0] >= need:
            return None
        return vf.P(need, fm, 0.5 * (sa + sb))

    def bend_pairs(i):
        return {frozenset((t.i(G(i, *uv[k])), t.i(G(i, *uv[(k + 1) % n])))) for k in range(n)}

    def bend_edges(i):
        for k in range(n):
            a, b = G(i, *uv[k]), G(i, *uv[(k + 1) % n])
            m = bend_point(i, t.points[t.i(a)], t.points[t.i(b)])
            if m is None:
                t.edges.pop((min(t.i(a), t.i(b)), max(t.i(a), t.i(b))), None)
            else:
                t.edge(a, b, [m])

    br.bend_point, br.bend_pairs = bend_point, bend_pairs
    br.bend_edges = bend_edges
    # the ring blocks over the boss hole
    exits = hole_blocks(br, vf, theta, sts, rb, s_boss)
    br.exits = exits
    ex_spokes = exits + [(exits[-1] + 1) % n]
    for i, where in enumerate(sts):
        c, nv, bv, w = br.frame(where)
        if i == 0:
            # the cut: the valve's nodes (wall and the boundary of the port's core)
            for k in range(n):
                j = js[k]
                t.keys[W(0, k)] = t.i(("v", name, ("to",), j))
                t.keys[G(0, *uv[k])] = t.i(("v", name, ("b", "ti"), j))
                p = br.wall(where, theta(0, k))
                if norm(sub(p, t.points[t.i(W(0, k))])) > 1e-6:
                    raise SystemExit(f"{name}: port wall at the cut misses the throat node {j}")
            pts = [t.points[t.i(W(0, k))] for k in range(n)]
            bnd = {uv[k]: t.points[t.i(G(0, *uv[k]))] for k in range(n)}
        else:
            pts = [br.wall(where, theta(i, k)) for k in range(n)]
            for k in range(n):
                t.v(W(i, k), pts[k])
            bnd = {}
            for k in range(n):
                if i == 1:
                    # t = 0: the section is normal to the valve axis and centred on it
                    bnd[uv[k]] = lerp(c, pts[k], rm / rt)
                elif i == 2:
                    # 1/6: halfway between the boss radius and the wall,
                    # lifted to LIFT below the boss end (the O-grid's
                    # spokes from here to the boss end stay short)
                    rw, fw, sw = vf.local(pts[k])
                    phi = fw + 0.5 * wrap_rad(phis[js[k]] - fw)
                    share = LIFT_SHARE[0] if k in ex_spokes[1:-1] else \
                        LIFT_SHARE[1] if k in ex_spokes else LIFT_SHARE[2]
                    sg = sw + share * max(0.0, s_boss - LIFT - sw)
                    bnd[uv[k]] = vf.P(rb + RADIAL * (rw - rb), phi, sg)
                else:
                    f = BLEND.get(i, 1.0)
                    T_, R_ = br.T, br.R
                    cpos = {uv[kk]: lerp(c, pts[kk], CORE) for kk in corners}
                    A, B, C, D = cpos[(T_, 0)], cpos[(T_, R_)], cpos[(0, R_)], cpos[(0, 0)]
                    u, v_ = uv[k]
                    sq = lerp(lerp(D, A, u / T_), lerp(C, B, u / T_), v_ / R_)
                    bnd[uv[k]] = lerp(lerp(c, pts[k], 0.6), sq, f)
        # the core: its boundary as above, the inside by a Coons patch
        T_, R_ = br.T, br.R
        for u in range(T_ + 1):
            for v_ in range(R_ + 1):
                if (u, v_) in bnd:
                    if i:
                        t.v(G(i, u, v_), bnd[(u, v_)])
                    continue
                x, y = u / T_, v_ / R_
                p = add(add(mul(bnd[(u, 0)], 1 - y), mul(bnd[(u, R_)], y)),
                        add(mul(bnd[(0, v_)], 1 - x), mul(bnd[(T_, v_)], x)))
                p = sub(p, add(add(mul(bnd[(0, 0)], (1 - x) * (1 - y)), mul(bnd[(T_, 0)], x * (1 - y))),
                               add(mul(bnd[(0, R_)], (1 - x) * y), mul(bnd[(T_, R_)], x * y))))
                t.v(G(i, u, v_), p)
        # round the stem (t = 0 and 1/6) the core's boundary edges bend about
        # the valve axis: straight, they would cut into the boss cylinder
        if i in (1, 2):
            bend_edges(i)
        # circumferential wall edges
        if i == 0:
            continue
        for k in range(n):
            a0, a1 = theta(i, k), theta(i, k + 1)
            if k == n - 1:
                a1 += 360.0
            a1 = a0 + ((a1 - a0) % 360.0)
            if w == 1.0 and straight_side(a0, a1):
                continue
            if w == 0.0:
                t.edge(W(i, k), W(i, k + 1), [br.wall(where, 0.5 * (a0 + a1))])
            else:
                t.edge(W(i, k), W(i, k + 1), [br.wall(where, a0 + (a1 - a0) * f) for f in (2 / 6, 3 / 6, 4 / 6)])
    # edges along the branch on the wall: through the loft's sections
    # between two stations
    for i in range(len(sts) - 1):
        a, b = sts[i], sts[i + 1]
        if a[0] != "t" or b[0] != "t":
            continue
        secs = [m / br.sections for m in range(br.sections) if a[1] + 1e-9 < m / br.sections < b[1] - 1e-9]
        for k in range(n):
            ta, tb = theta(i, k), theta(i + 1, k)
            tb = ta + wrap_deg(tb - ta)
            t.edge(W(i, k), W(i + 1, k),
                   [br.wall(("t", x), ta + (tb - ta) * (x - a[1]) / (b[1] - a[1])) for x in secs])
    # blocks
    tag = f"port {name}"
    chain, open_faces = [], []
    for i in range(len(sts) - 1):
        for k in range(n):
            ca, cb = G(i, *uv[k]), G(i, *uv[(k + 1) % n])
            ca1, cb1 = G(i + 1, *uv[k]), G(i + 1, *uv[(k + 1) % n])
            b = t.block([ca, cb, W(i, k + 1), W(i, k), ca1, cb1, W(i + 1, k + 1), W(i + 1, k)], tag + " ring")
            wall = [W(i, k), W(i, k + 1), W(i + 1, k + 1), W(i + 1, k)]
            if i == EXIT[0] and k in exits:
                chain.append(b)
                open_faces.append(("exit", wall))
            else:
                t.face(f"port_{br.side}", wall, surface=f"port_{br.side}")
        for u in range(br.T):
            for v_ in range(br.R):
                b = t.block([G(i, u, v_), G(i, u + 1, v_), G(i, u + 1, v_ + 1), G(i, u, v_ + 1),
                             G(i + 1, u, v_), G(i + 1, u + 1, v_), G(i + 1, u + 1, v_ + 1), G(i + 1, u, v_ + 1)],
                            tag + " core")
                if i < EXIT[1]:
                    chain.append(b)
                if i == 0:
                    open_faces.append(("cut", [G(0, u, v_), G(0, u + 1, v_), G(0, u + 1, v_ + 1), G(0, u, v_ + 1)]))
    build_collar(t, br, v, vf, chain, open_faces, phis, js, th_cut, s_cut, sts)


def wrap_rad(a):
    return (a + math.pi) % (2 * math.pi) - math.pi


class ValveFrame:
    """Valve frame of make_template (mm): centre, axis, e1 = y x axis, e2 = y."""

    def __init__(self, v):
        self.c = mul(v["centre"], 1e3)
        self.a = v["axis"]
        self.e2 = [0.0, 1.0, 0.0]
        self.e1 = cross(self.e2, self.a)

    def P(self, rho, phi, s):
        return add(add(self.c, mul(self.a, s)),
                   add(mul(self.e1, rho * math.cos(phi)), mul(self.e2, rho * math.sin(phi))))

    def local(self, p):
        d = sub(p, self.c)
        s = dot(d, self.a)
        return math.hypot(dot(d, self.e1), dot(d, self.e2)), math.atan2(dot(d, self.e2), dot(d, self.e1)), s


def hole_blocks(br, vf, theta, sts, rb, s_boss):
    """Spokes k whose ring block between the EXIT stations has wall inside
    the boss (plus HOLE_MARGIN): the smallest cyclic run of them."""
    n = len(br.spokes)
    i0, i1 = EXIT
    t0, t1 = sts[i0][1], sts[i1][1]
    hit = set()
    for k in range(n):
        for a in range(21):
            x = t0 + (t1 - t0) * a / 20.0
            th0, th1 = theta(i0, k), theta(i0, k + 1)
            th0b, th1b = theta(i1, k), theta(i1, k + 1)
            for b in range(11):
                f = (t1 - x) / (t1 - t0)
                lo = th0 * f + (th0 + wrap_deg(th0b - th0)) * (1 - f)
                hi = th1 * f + (th1 + wrap_deg(th1b - th1)) * (1 - f)
                span = (hi - lo) % 360.0
                ang = lo + span * b / 10.0
                rho, _, s = vf.local(br.wall(("t", x), ang))
                if rho < rb + HOLE_MARGIN and s > s_boss - HOLE_MARGIN:
                    hit.add(k)
    if not hit:
        raise SystemExit(f"{br.name}: the boss misses the port wall between the exit stations")
    # smallest cyclic run that holds every hit block
    best = None
    for start in hit:
        last = max((m - start) % n for m in hit)
        if best is None or last < best[1]:
            best = (start, last)
    start, last = best
    return [(start + m) % n for m in range(last + 1)]


HEX_FACES = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]


def ogrid(t, chain, open_faces, copy_of, tag):
    """O-grid insert: the chain blocks go; every face of their union that
    is not open gets a ring block between it and its inner copy (copy_of
    gives the copy of a vertex index). Returns the lateral faces (outward),
    their copies, and per open face the ring quads [p, q, q', p'] along its
    edges."""
    chain = set(chain)
    faces = {}
    for b in chain:
        idx, _ = t.blocks[b]
        for f in HEX_FACES:
            q = tuple(idx[i] for i in f)
            key = frozenset(q)
            faces[key] = None if key in faces else q
    boundary = {k: q for k, q in faces.items() if q is not None}
    opened = {}
    for what, q in open_faces:
        key = frozenset(t.i(k) for k in q)
        if key not in boundary:
            raise SystemExit(f"{tag}: open face {q} is not on the chain's boundary")
        opened[key] = what
    lateral = [q for k, q in boundary.items() if k not in opened]
    copy = {}
    for q in lateral:
        for vi in q:
            if vi not in copy:
                copy[vi] = copy_of(vi)
    t.blocks = [b for i, b in enumerate(t.blocks) if i not in chain]
    for q in lateral:
        t.blocks.append(([copy[vi] for vi in q] + list(q), tag))
    lat_edges = {frozenset((q[m], q[(m + 1) % 4])) for q in lateral for m in range(4)}
    rings = []
    for key, what in opened.items():
        q = boundary[key]
        for m in range(4):
            a, b = q[m], q[(m + 1) % 4]
            if frozenset((a, b)) in lat_edges:
                rings.append((what, [a, b, copy[b], copy[a]]))
    return lateral, copy, rings


def build_collar(t, br, v, vf, chain, open_faces, phis, js, th_cut, s_cut, sts):
    """The stem collar: a column of ring blocks round the stem from the cut
    to the boss end (held on meridian planes), and an O-grid round it and
    the boss that the chain of port blocks gives way to; its open faces
    are the cut and the port wall over the boss hole."""
    name = br.name
    n = len(br.spokes)
    rb = v["boss_radius"] * 1e3
    stem = v["stem_radius"] * 1e3
    s_boss = v["boss_s"] * 1e3
    rim = [x * 1e3 for x in v["boss_rim"]]

    def rim_s(phi):
        d = math.degrees(phi) % 360.0
        i = int(d)
        f = d - i
        return rim[i % 360] * (1.0 - f) + rim[(i + 1) % 360] * f

    s_t0 = vf.local(br.frame(("t", 0.0))[0])[2]
    levels = [s_cut, s_t0, s_boss]
    nS = len(phis)
    W, G, uv = br.W, br.G, br.uv

    def C(lev, j, side):
        j %= nS
        if lev == 0:
            return ("v", name, ("ti",) if side == "i" else ("a", "ti"), j)
        return ("collar", name, side, lev, j)

    for lev in (1, 2):
        for j in range(nS):
            for side, rho in (("i", stem), ("o", rb)):
                t.v(C(lev, j, side), vf.P(rho, phis[j], levels[lev]))
    tag = f"{name} collar"
    for lev in (0, 1):
        for j in range(nS):
            t.block([C(lev, j, "i"), C(lev, j + 1, "i"), C(lev, j + 1, "o"), C(lev, j, "o"),
                     C(lev + 1, j, "i"), C(lev + 1, j + 1, "i"), C(lev + 1, j + 1, "o"), C(lev + 1, j, "o")], tag)
            t.face(f"stem_{name}", [C(lev, j, "i"), C(lev, j + 1, "i"), C(lev + 1, j + 1, "i"), C(lev + 1, j, "i")],
                   surface=f"stem_{name}")
    for j in range(nS):
        t.face(f"boss_{name}", [C(2, j, "i"), C(2, j + 1, "i"), C(2, j + 1, "o"), C(2, j, "o")],
               surface=f"boss_{name}")
        mid = phis[j] + 0.5 * wrap_rad(phis[(j + 1) % nS] - phis[j])
        for lev in (1, 2):
            for side, rho in (("i", stem), ("o", rb)):
                t.edge(C(lev, j, side), C(lev, j + 1, side), [vf.P(rho, mid, levels[lev])])

    # the boss hole's rim: every node of the open face's loop goes to the
    # rim where it projects onto the boss (in turn round the boss, at least
    # MIN_GAP apart); the corner optimiser below slides them along the rim
    ex = br.exits
    spokes = ex + [(ex[-1] + 1) % n]
    loop = [("W", EXIT[0], k) for k in spokes] + [("W", EXIT[1], k) for k in reversed(spokes)]
    proj = [vf.local(t.points[t.i(W(r[1], r[2]))])[1] for r in loop]
    sense = 1.0 if wrap_rad(proj[1] - proj[0]) > 0 else -1.0
    rel = [0.0] + [(sense * (f - proj[0])) % (2 * math.pi) for f in proj[1:]]
    gap = math.radians(MIN_GAP)
    for m in range(1, len(rel)):
        if rel[m] < rel[m - 1] + gap:
            rel[m] = rel[m - 1] + gap
    if rel[-1] > 2 * math.pi - gap:
        rel = [x * (2 * math.pi - gap) / rel[-1] for x in rel]
    rim_phi = {r: proj[0] + sense * x for r, x in zip(loop, rel)}
    # the boss is unrolled for the layout below at the middle of the near
    # side of the rim (the open face's edge at EXIT[0])
    seam = proj[0] + 0.5 * sense * rel[len(spokes) - 1]
    # which vertex is which
    role = {}
    for k in range(n):
        for i in range(EXIT[1] + 1):
            role.setdefault(t.i(G(i, *uv[k])), ("G", i, k))
    for u in range(br.T + 1):
        for w_ in range(br.R + 1):
            role.setdefault(t.i(G(EXIT[1], u, w_)), ("Gi", EXIT[1], u, w_))
    for k in spokes:
        for i in EXIT:
            role[t.i(W(i, k))] = ("W", i, k)
    free = []

    def copy_of(vi):
        r = role.get(vi)
        if r is None:
            raise SystemExit(f"{name}: lateral vertex {vi} has no place on the collar")
        if r[0] == "G" and r[1] < EXIT[1]:
            return t.i(C(r[1], js[r[2]], "o"))
        if r[0] == "W":
            f = rim_phi[r]
            return t.v(("collar", name, "rim") + r, vf.P(rb, f, rim_s(f)))
        # on the boss between the boss end and the rim: placed below
        rho, f, s = vf.local(t.points[vi])
        idx = t.v(("collar", name, "band", vi), vf.P(rb, f, min(max(s, s_boss + 1.0), rim_s(f) - 1.0)))
        free.append(idx)
        return idx

    lateral, copy, rings = ogrid(t, chain, open_faces, copy_of, f"port {name} collar")
    # place the free copies: a Tutte layout on the unrolled boss (fixed
    # boundary: the boss end circle and the rim)
    def unroll(p):
        _, f, s = vf.local(p)
        return [rb * ((sense * (f - seam)) % (2 * math.pi)), s]

    xy = {}
    nbr = {}
    for q in lateral:
        cq = [copy[vi] for vi in q]
        for m in range(4):
            a, b = cq[m], cq[(m + 1) % 4]
            nbr.setdefault(a, set()).add(b)
            nbr.setdefault(b, set()).add(a)
    for a in nbr:
        xy[a] = unroll(t.points[a])
    for _ in range(2000):
        delta = 0.0
        for a in free:
            ns = nbr[a]
            x = sum(xy[b][0] for b in ns) / len(ns)
            y = sum(xy[b][1] for b in ns) / len(ns)
            delta = max(delta, abs(x - xy[a][0]), abs(y - xy[a][1]))
            xy[a] = [x, y]
        if delta < 1e-10:
            break
    for a in free:
        x, s = xy[a]
        t.points[a] = vf.P(rb, seam + sense * x / rb, s)
    # then move the free nodes (the core corners at 1/6 and 3/4 in the
    # volume, their copies on the boss, the far rim nodes along the rim)
    # to the best corner Jacobians of the blocks round them
    movers = {}
    for k in range(n):
        movers[t.i(G(EXIT[0], *uv[k]))] = ("xyz",)
    for u in range(br.T + 1):
        for w_ in range(br.R + 1):
            movers[t.i(G(EXIT[1], u, w_))] = ("xyz",)
    for a in free:
        movers[a] = ("cyl", vf, rb, s_boss, rim_s)
    for r in loop:
        movers[t.i(("collar", name, "rim") + r)] = ("rim", vf, rb, rim_s)
    rim_edges = {frozenset(quad[2:]) for what, quad in rings if what == "exit"}
    on_boss = set(copy.values())

    bent = br.bend_pairs(EXIT[0])

    def middle(a, b):
        """The middle of a block edge as it will be: on the boss along the
        rim or the cylinder (half the turn, mean height); a ring edge of the
        core at 1/6 as bend_point makes it; else the middle of the edge's
        curve (of no mover's), or None for a straight edge."""
        key = frozenset((a, b))
        if a in on_boss and b in on_boss:
            _, fa, sa = vf.local(t.points[a])
            _, fb, sb = vf.local(t.points[b])
            f = fa + 0.5 * wrap_rad(fb - fa)
            if key in rim_edges:
                return vf.P(rb, f, rim_s(f))
            return vf.P(rb, f, 0.5 * (sa + sb))
        if key in bent:
            return br.bend_point(EXIT[0], t.points[a], t.points[b])
        th = t.edges.get((min(a, b), max(a, b)))
        if not th:
            return None
        if a in movers or b in movers:
            raise SystemExit(f"{name}: curved edge {a}-{b} moves with the corner optimiser")
        m = len(th) // 2
        return th[m] if len(th) % 2 else lerp(th[m - 1], th[m], 0.5)

    relax_corners(t, movers, middle, on_boss, vf)
    br.bend_edges(EXIT[0])
    # faces and edges
    cnodes = {t.i(C(lev, j, "o")) for lev in range(3) for j in range(nS)}
    for what, quad in rings:
        if what == "exit":
            t.faces_raw(f"port_{br.side}", quad, surface=f"port_{br.side}")
    for q in lateral:
        cq = [copy[vi] for vi in q]
        if not all(c in cnodes for c in cq):
            t.faces_raw(f"boss_{name}", cq, surface=f"boss_{name}")
        for m in range(4):
            a, b = cq[m], cq[(m + 1) % 4]
            if frozenset((a, b)) in rim_edges:
                _, fa, _ = vf.local(t.points[a])
                _, fb, _ = vf.local(t.points[b])
                d = wrap_rad(fb - fa)
                pts = [vf.P(rb, fa + d * x, rim_s(fa + d * x)) for x in (0.25, 0.5, 0.75)]
            else:
                _, fa, sa = vf.local(t.points[a])
                _, fb, sb = vf.local(t.points[b])
                if abs(wrap_rad(fb - fa)) < 1e-9 and a in cnodes and b in cnodes:
                    continue
                pts = [vf.P(rb, fa + 0.5 * wrap_rad(fb - fa), 0.5 * (sa + sb))]
            t.edge_raw(a, b, pts)


def straight_side(a0, a1):
    """Whether the D's boundary between angles a0 < a1 is a straight piece."""
    lo, hi = a0 % 360.0, (a0 % 360.0) + (a1 - a0)
    return 90.0 - 1e-9 <= lo and hi <= 270.0 + 1e-9


def build_trunk(t, b0, b1, port):
    """Trunk: both D ends and the nose strip between them, swept straight
    along the trunk axis to the inlet or outlet."""
    mm = 1e3
    length = norm(sub(mul(port["opening_centre"], mm), mul(port["trunk_start"], mm)))
    d = mul(port["direction"], length)
    side = b0.side
    patch = f"port_{side}"
    end = "intake" if side == "intake" else "exhaust"
    role = "inlet" if side == "intake" else "outlet"
    last = b0.n_stations - 1
    n = len(b0.spokes)
    flat = [k for k, a in enumerate(b0.spokes) if 135.0 <= a <= 225.0]       # spokes on the flat side

    def X(br, key):
        return ("trunk", br.name) + key

    for br in (b0, b1):
        ring_keys = [br.W(last, k) for k in range(n)]
        core_keys = [br.G(last, u, v_) for u in range(br.T + 1) for v_ in range(br.R + 1)]
        for key in ring_keys + core_keys:
            p = t.points[t.i(key)]
            t.v(X(br, key), add(p, d))
        # round wall edges at the outlet: arcs as at the D end
        for k in range(n):
            a0, a1 = br.spokes[k], br.spokes[(k + 1) % n] + (360.0 if k == n - 1 else 0.0)
            if straight_side(a0, a1):
                continue
            mid = br.wall(("d",), 0.5 * (a0 + a1))
            t.edge(X(br, br.W(last, k)), X(br, br.W(last, k + 1)), [add(mid, d)])
        for k in range(n):
            ka, kb = (k, (k + 1) % n)
            ca, cb = br.G(last, *br.uv[ka]), br.G(last, *br.uv[kb])
            wa, wb = br.W(last, ka), br.W(last, kb)
            t.block([ca, cb, wb, wa, X(br, ca), X(br, cb), X(br, wb), X(br, wa)], f"trunk {br.name} ring")
            if k not in flat or (k + 1) % n not in flat:
                t.face(patch, [wa, wb, X(br, wb), X(br, wa)], surface=patch)
            t.face(end, [X(br, ca), X(br, cb), X(br, wb), X(br, wa)], role=role)
        for u in range(br.T):
            for v_ in range(br.R):
                q = [br.G(last, u, v_), br.G(last, u + 1, v_), br.G(last, u + 1, v_ + 1), br.G(last, u, v_ + 1)]
                t.block(q + [X(br, k) for k in q], f"trunk {br.name} core")
                t.face(end, [X(br, k) for k in q], role=role)
    # nose strip: between the flat sides of the two D ends
    for i in range(len(flat) - 1):
        k0, k1 = flat[i], flat[i + 1]
        q = [b0.W(last, k0), b1.W(last, k0), b1.W(last, k1), b0.W(last, k1)]
        x = [X(b0, q[0]), X(b1, q[1]), X(b1, q[2]), X(b0, q[3])]
        t.block(q + x, f"trunk {side} nose")
        t.face(patch, q, surface=patch)            # the nose: the divider's end face
        t.face(end, x, role=role)
    for k in (flat[0], flat[-1]):
        t.face(patch, [b0.W(last, k), b1.W(last, k), X(b1, b1.W(last, k)), X(b0, b0.W(last, k))], surface=patch)


# corner neighbours of a hexahedron in the local order: (i, j, k) edges
CORNER_EDGES = {0: (1, 3, 4), 1: (2, 0, 5), 2: (3, 1, 6), 3: (0, 2, 7),
                4: (7, 5, 0), 5: (4, 6, 1), 6: (5, 7, 2), 7: (6, 4, 3)}


def frame_cost(e0, e1, e2, floor=0.0):
    """The condition number of three edges (or Jacobian columns): 1 for
    three equal, orthogonal ones; it grows with skew and stretch, so a block
    cannot flatten. Where they are not right-handed, a penalty above any
    condition number that falls as the frame turns over; below a scaled
    Jacobian of floor, a penalty that grows with the square of the gap."""
    det = dot(cross(e0, e1), e2)
    ln = norm(e0) * norm(e1) * norm(e2)
    j = det / ln if ln > 0 else -1.0
    if j <= 0.02:
        return 1e4 * (1.0 + 0.02 - j)
    f2 = dot(e0, e0) + dot(e1, e1) + dot(e2, e2)
    a2 = sum(dot(x, x) for x in (cross(e1, e2), cross(e2, e0), cross(e0, e1)))
    out = math.sqrt(f2 * a2) / (3.0 * det)
    if j < floor:
        out += 100.0 * ((floor - j) / floor) ** 2
    return out


def corner_costs(p):
    """Per corner of a block with straight edges: frame_cost of its three
    edges."""
    out = []
    for c in range(8):
        a, b, d = CORNER_EDGES[c]
        out.append(frame_cost(sub(p[a], p[c]), sub(p[b], p[c]), sub(p[d], p[c])))
    return out


# A block with curved edges: the 20-node (serendipity) hexahedron through
# its corners and edge middles, measured by frame_cost of its Jacobian at
# the corners, edge middles, face centres and centre. On a face on the
# boss those come from the same hexahedron in the valve's cylinder
# coordinates (rho, phi, s), where the boss is a plane and arcs about the
# axis and the boss's helices are straight: in x, y, z a face on the boss
# bulges off the cylinder over its 80 to 95 degree turn and hid a corner
# where the block grazes the boss; in cylinder coordinates the block's
# straight edges far from the axis bend. Node order: the 8 corners, then
# the middles of HEX_EDGES.
HEX_EDGES = [(0, 1), (1, 2), (3, 2), (0, 3), (4, 5), (5, 6), (7, 6), (4, 7),
             (0, 4), (1, 5), (2, 6), (3, 7)]
HEX_UVW = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
HEX_FACE_CORNERS = [[0, 3, 7, 4], [1, 2, 6, 5], [0, 1, 5, 4], [3, 2, 6, 7], [0, 1, 2, 3], [4, 5, 6, 7]]
SAMPLES = [(u, v, w) for u in (0, 0.5, 1) for v in (0, 0.5, 1) for w in (0, 0.5, 1)]
# scaled Jacobian that the samples of a curved block are held above: the
# grid's cells take the edges' chords, which a corner that grazes a convex
# face (a first cell on the boss under its end ring) turns over first
CURVED_FLOOR = 0.2
# the samples on each face
FACE_SAMPLES = [[i for i, x in enumerate(SAMPLES) if x[f // 2] == f % 2] for f in range(6)]


def serendipity(vals, x):
    """The 20-node map at x = (u, v, w) in [0, 1]^3 of nodal values: the
    edge-based transfinite map of parabolic edges."""
    out = 0.0
    for e, (a, b) in enumerate(HEX_EDGES):
        d = next(o for o in range(3) if HEX_UVW[a][o] != HEX_UVW[b][o])
        s = x[d]
        q = vals[a] * (1 - s) * (1 - 2 * s) + vals[8 + e] * 4 * s * (1 - s) + vals[b] * s * (2 * s - 1)
        for o in range(3):
            if o != d:
                q *= x[o] if HEX_UVW[a][o] else 1 - x[o]
        out += q
    for c in range(8):
        q = 2.0 * vals[c]
        for o in range(3):
            q *= x[o] if HEX_UVW[c][o] else 1 - x[o]
        out -= q
    return out


def serendipity_table():
    """Per sample: (node, value, d map / d (u, v, w)) of the nodes that
    move the map there (differences of a cubic, exact to rounding)."""
    h = 1e-4
    table = []
    for x in SAMPLES:
        row = []
        for n in range(20):
            e = [0.0] * 20
            e[n] = 1.0
            g = []
            for d in range(3):
                a, b = list(x), list(x)
                a[d] += h
                b[d] -= h
                g.append((serendipity(e, a) - serendipity(e, b)) / (2 * h))
            val = serendipity(e, x)
            if abs(val) > 1e-12 or any(abs(c) > 1e-9 for c in g):
                row.append((n, val, g))
        table.append(row)
    return table


SERENDIPITY_TABLE = serendipity_table()


def curved_costs(p, q=None, face=None):
    """frame_cost of the Jacobian at the 27 samples of the 20-node
    hexahedron p (x, y, z); on face, from its nodes' cylinder coordinates
    q = (rho, phi, s), phi unwrapped, as columns (d rho, rho d phi, d s)."""
    on = set(FACE_SAMPLES[face]) if face is not None else ()
    out = []
    for i, row in enumerate(SERENDIPITY_TABLE):
        cyl = i in on
        x = q if cyl else p
        rho = 0.0
        cols = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        for n, val, g in row:
            y = x[n]
            if cyl:
                rho += val * y[0]
            for d in range(3):
                c, f = cols[d], g[d]
                c[0] += f * y[0]
                c[1] += f * y[1]
                c[2] += f * y[2]
        if cyl:
            for c in cols:
                c[1] *= rho
        out.append(frame_cost(*cols, floor=CURVED_FLOOR))
    return out


def relax_corners(t, movers, middle=None, on_surface=None, frame=None,
                  steps=(0.8, 0.4, 0.2, 0.1, 0.05, 0.025), sweeps=30):
    """Pattern search on the movers (vertex index -> how it may move: in
    space, on a cylinder of the valve frame, or along the boss rim) that
    lowers the corner costs of the blocks round them (the condition number
    of every corner, behind a barrier at corners that are not
    right-handed). middle(a, b) gives the middle of a curved block edge
    from its ends as they are now (None for a straight one); a block with
    a curved edge is measured on its 20-node hexahedron, and on its face
    whose corners all lie on the cylinder (on_surface) in the cylinder
    coordinates of the valve frame."""
    around = {v: [] for v in movers}
    for b, (idx, _) in enumerate(t.blocks):
        for v in set(idx):
            if v in around:
                around[v].append(b)
    curved = {}
    if middle is not None:
        for b in {b for bs in around.values() for b in bs}:
            idx = t.blocks[b][0]
            if any(middle(idx[a], idx[c]) is not None for a, c in HEX_EDGES):
                faces = [f for f, q in enumerate(HEX_FACE_CORNERS)
                         if on_surface is not None and all(idx[i] in on_surface for i in q)]
                curved[b] = faces[0] if faces else None

    def block_cost(b):
        idx = t.blocks[b][0]
        p = [t.points[i] for i in idx]
        if b not in curved:
            return sum(corner_costs(p))
        for a, c in HEX_EDGES:
            m = middle(idx[a], idx[c])
            p.append(m if m is not None else lerp(p[a], p[c], 0.5))
        face, q = curved[b], None
        if face is not None:
            q = [frame.local(x) for x in p]
            f0 = q[0][1]
            q = [(r, f0 + wrap_rad(f - f0), s_) for r, f, s_ in q]
        cc = curved_costs(p, q, face)
        return 8.0 * sum(cc) / len(cc)

    def cost(v):
        return sum(block_cost(b) for b in around[v])

    def params(v):
        kind = movers[v]
        p = t.points[v]
        if kind[0] == "xyz":
            return list(p)
        rho, f, s = kind[1].local(p)
        if kind[0] == "cyl":
            return [f * kind[2], s]
        return [f * kind[2]]

    def place(v, q):
        kind = movers[v]
        if kind[0] == "xyz":
            return list(q)
        vf, rb = kind[1], kind[2]
        f = q[0] / rb
        if kind[0] == "cyl":
            s = max(kind[3] + 0.05, min(q[1], kind[4](f) - 0.05))
            return vf.P(rb, f, s)
        return vf.P(rb, f, kind[3](f))

    for h in steps:
        for _ in range(sweeps):
            moved = False
            for v in movers:
                base = cost(v)
                q0 = params(v)
                p0 = t.points[v]
                best = (base, p0)
                for d in range(len(q0)):
                    for sgn in (1.0, -1.0):
                        q = list(q0)
                        q[d] += sgn * h
                        t.points[v] = place(v, q)
                        c = cost(v)
                        if c < best[0] - 1e-12:
                            best = (c, t.points[v])
                t.points[v] = best[1]
                moved |= best[1] is not p0
            if not moved:
                break
