"""The fluid of the 12 L PIV stirred tank of Lugo-Hinojosa, Martinez-Delgadillo,
Yanez-Varela and Alonzo Garcia, Chem. Eng. Process. Process Intensif. 216
(2025) 110466, doi:10.1016/j.cep.2025.110466 (CC BY 4.0), as a closed STL
with named solids for `kofl mesh`: a flat-bottom cylinder T = H = 0.25 m, a
four-blade 45 degree pitched-blade turbine D = 83.3 mm (blade width 14.3 mm)
at a clearance of T/3, and four flat baffles of width T/10 or 4, 8 or 12
tubular baffles (rows of four 6.3 mm tubes, 5 mm apart, 5 mm from the wall).
The geometry is the same parametric model as FoehnCraft's
examples/applications/stirred_tank_tubular/mesh.py; values the paper does
not give are named and marked ASSUMED there and here.

    pip install gmsh
    python3 make_tank.py --baffles flat  out/tank_flat.stl
    python3 make_tank.py --baffles tubes4 out/tank_tubes4.stl

Solids: impeller_wall (hub and blades), shaft_wall (the shaft inside the
rotor zone, up to its top at C + 22 mm), shaft_upper_wall (the shaft above
it), vessel_wall (wall and bottom), baffles_wall and surface_symmetry (the
liquid level). The shaft is split at the top of the rotor zone so that the
zone's interface meets the shaft along a patch edge (docs/mesh.md, Rotor
and stator zones). Gmsh runs here as a separate
program to make a fixture; KoflCraft never links it. Lengths in m, z up
from the bottom, the axis is z.
"""
import argparse
import math

import gmsh

T = 0.25
H = 0.25
R = 0.5 * T
D = 0.0833
W_BLADE = 0.0143
C = T / 3.0
N_BLADES = 4
W_FLAT = T / 10.0
D_TUBE, GAP_TUBE, GAP_WALL_TUBE, N_TUBES = 0.0063, 0.005, 0.005, 4

# ASSUMED (not in the paper), as in FoehnCraft's script
T_BLADE = 0.0015
R_HUB, L_HUB = 0.010, 0.020
R_SHAFT = 0.005
T_FLAT = 0.003
GAP_WALL_FLAT = 0.0
Z_BAFFLE = 0.0
BAFFLE_ANGLE0 = 0.0
BLADE_PHASE = 0.0

# rotor zone (the settings' zones.rotors[0].profile must match)
R_ZONE = 0.060
Z0_ZONE, Z1_ZONE = C - 0.022, C + 0.022


def blade(occ, angle):
    b = occ.addBox(0.0, -0.5 * W_BLADE, -0.5 * T_BLADE, 0.5 * D, W_BLADE, T_BLADE)
    occ.rotate([(3, b)], 0, 0, 0, 1, 0, 0, math.radians(45.0))
    occ.translate([(3, b)], 0, 0, C)
    occ.rotate([(3, b)], 0, 0, 0, 0, 0, 1, angle)
    return [(3, b)]


def baffles(occ, kind):
    out = []
    if kind == "flat":
        for k in range(4):
            a = math.radians(BAFFLE_ANGLE0) + 2.0 * math.pi * k / 4
            b = occ.addBox(R - GAP_WALL_FLAT - W_FLAT, -0.5 * T_FLAT, Z_BAFFLE,
                           W_FLAT + GAP_WALL_FLAT + 0.002, T_FLAT, H - Z_BAFFLE + 0.01)
            occ.rotate([(3, b)], 0, 0, 0, 0, 0, 1, a)
            out.append((3, b))
        return out
    n = int(kind.removeprefix("tubes"))
    for k in range(n):
        a = math.radians(BAFFLE_ANGLE0) + 2.0 * math.pi * k / n
        for i in range(N_TUBES):
            r = R - GAP_WALL_TUBE - 0.5 * D_TUBE - i * (D_TUBE + GAP_TUBE)
            out.append((3, occ.addCylinder(r * math.cos(a), r * math.sin(a), Z_BAFFLE,
                                           0, 0, H - Z_BAFFLE + 0.01, 0.5 * D_TUBE)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--baffles", default="flat", choices=["flat", "tubes4", "tubes8", "tubes12"])
    ap.add_argument("--size", type=float, default=0.004, help="largest STL edge (m)")
    ap.add_argument("out")
    a = ap.parse_args()
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    tank = [(3, occ.addCylinder(0, 0, 0, 0, 0, H, R))]
    hub = occ.addCylinder(0, 0, C - 0.5 * L_HUB, 0, 0, L_HUB, R_HUB)
    # the shaft in two pieces, split at the zone's top: a patch edge there
    shaft = occ.addCylinder(0, 0, C, 0, 0, Z1_ZONE - C, R_SHAFT)
    upper = occ.addCylinder(0, 0, Z1_ZONE, 0, 0, H - Z1_ZONE + 0.02, R_SHAFT)
    blades = []
    for k in range(N_BLADES):
        blades += blade(occ, math.radians(BLADE_PHASE) + 2.0 * math.pi * k / N_BLADES)
    impeller, _ = occ.fuse([(3, hub)], blades + [(3, shaft)])
    fluid, _ = occ.cut(tank, impeller + [(3, upper)] + baffles(occ, a.baffles))
    occ.synchronize()
    vols = gmsh.model.getEntities(3)
    if len(vols) != 1:
        raise SystemExit(f"expected one fluid volume, found {len(vols)}")
    v = vols[0][1]
    # sizes: the curvature of the tubes, shaft and hub, coarser elsewhere
    gmsh.option.setNumber("Mesh.MeshSizeMax", a.size)
    # 48 elements per circle: the 5 mm shaft crosses the rotor zone's top,
    # and on a coarser polygon (24) its wall layers leave the interface
    # 0.15 % larger than the surface of revolution (over the 0.1 % check)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 48)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.0003)
    gmsh.model.mesh.generate(2)
    nodes, coords, _ = gmsh.model.mesh.getNodes()
    xyz = {int(t): coords[3 * i:3 * i + 3] for i, t in enumerate(nodes)}
    groups = {n: [] for n in ("impeller_wall", "shaft_wall", "shaft_upper_wall", "vessel_wall",
                              "baffles_wall", "surface_symmetry")}
    flip = {}
    for _, s in gmsh.model.getBoundary([(3, v)], oriented=False):
        s = abs(s)
        _, _, conn = gmsh.model.mesh.getElements(2, s)
        tri = [int(k) for k in conn[0][:3]]
        p = [xyz[k] for k in tri]
        pts = [xyz[int(k)] for k in conn[0]]
        rs = [math.hypot(q[0], q[1]) for q in pts]
        zs = [q[2] for q in pts]
        if min(zs) > H - 1e-6:
            name = "surface_symmetry"
        elif max(zs) < 1e-6 or min(rs) > R - 1e-4:
            name = "vessel_wall"
        elif max(rs) < 1.01 * R_SHAFT and min(zs) > C + 0.5 * L_HUB - 1e-6:
            name = "shaft_upper_wall" if min(zs) > Z1_ZONE - 1e-6 else "shaft_wall"
        elif max(rs) < 0.6 * D and max(zs) < C + 0.5 * L_HUB + 0.02:
            name = "impeller_wall"
        else:
            name = "baffles_wall"
        groups[name].append(s)
        # outward from the fluid: a step along the normal must leave it
        u = [p[1][i] - p[0][i] for i in range(3)]
        w = [p[2][i] - p[0][i] for i in range(3)]
        n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
        ln = math.sqrt(sum(x * x for x in n))
        m = [(p[0][i] + p[1][i] + p[2][i]) / 3 for i in range(3)]
        ahead = gmsh.model.isInside(3, v, [m[i] + 2e-4 * n[i] / ln for i in range(3)]) == 1
        behind = gmsh.model.isInside(3, v, [m[i] - 2e-4 * n[i] / ln for i in range(3)]) == 1
        if ahead == behind:
            raise SystemExit(f"surface {s}: cannot tell its fluid side")
        flip[s] = ahead
    for n, tags in groups.items():
        if not tags:
            raise SystemExit(f"no surfaces for {n}")
    volume6 = 0.0
    with open(a.out, "w") as f:
        for name, tags in groups.items():
            f.write(f"solid {name}\n")
            for s in tags:
                types, _, conn = gmsh.model.mesh.getElements(2, s)
                for ty, cn in zip(types, conn):
                    if ty != 2:
                        raise SystemExit("only triangles expected")
                    for i in range(0, len(cn), 3):
                        t = [int(cn[i]), int(cn[i + 1]), int(cn[i + 2])]
                        if flip[s]:
                            t = t[::-1]
                        p = [xyz[k] for k in t]
                        volume6 += (p[0][0] * (p[1][1] * p[2][2] - p[1][2] * p[2][1])
                                    - p[0][1] * (p[1][0] * p[2][2] - p[1][2] * p[2][0])
                                    + p[0][2] * (p[1][0] * p[2][1] - p[1][1] * p[2][0]))
                        f.write("facet normal 0 0 0\n outer loop\n")
                        for q in p:
                            f.write(f"  vertex {q[0]:.9e} {q[1]:.9e} {q[2]:.9e}\n")
                        f.write(" endloop\nendfacet\n")
            f.write(f"endsolid {name}\n")
    gmsh.finalize()
    print(f"{a.out}: fluid volume {volume6 / 6:.6e} m3 (tank {math.pi * R * R * H:.6e})")
    if volume6 <= 0:
        raise SystemExit("the STL faces inward")


if __name__ == "__main__":
    main()
