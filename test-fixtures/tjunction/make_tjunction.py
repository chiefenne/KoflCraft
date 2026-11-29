"""Make the T-junction half model fixture (generic geometry, no customer part).

A main pipe of radius 0.5 along x from -3 to 3 and a branch of radius 0.25
along +y from the main axis to y = 2, cut in half by the symmetry plane
z = 0. Built with manifold3d (Apache-2.0, run as a tool, not linked), then
written as an ASCII STL with one named solid per patch:

  main_inlet   x = -3      (half disc)
  outlet       x = +3      (half disc)
  branch_inlet y = +2      (half disc)
  symmetry     z = 0
  walls        the rest

Usage: python3 make_tjunction.py OUT.stl [--segments N]
"""

import sys

import manifold3d as m3
import numpy as np

R, L, r, H = 0.5, 3.0, 0.25, 2.0


def build(segments):
    main = m3.Manifold.cylinder(2 * L, R, R, segments).rotate([0, 90, 0]).translate([-L, 0, 0])
    branch = m3.Manifold.cylinder(H, r, r, segments).rotate([-90, 0, 0])
    tee = main + branch
    half = tee ^ m3.Manifold.cube([4 * L, 4 * L, 2 * L]).translate([-2 * L, -2 * L, 0])
    mesh = half.to_mesh()
    return np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts)


def patch_of(tri):
    eps = 1e-9
    if np.all(np.abs(tri[:, 2]) < eps):
        return "symmetry"
    if np.all(np.abs(tri[:, 0] + L) < eps):
        return "main_inlet"
    if np.all(np.abs(tri[:, 0] - L) < eps):
        return "outlet"
    if np.all(np.abs(tri[:, 1] - H) < eps):
        return "branch_inlet"
    return "walls"


def main():
    out = sys.argv[1]
    segments = int(sys.argv[sys.argv.index("--segments") + 1]) if "--segments" in sys.argv else 64
    pts, tris = build(segments)
    pts = np.where(np.abs(pts) < 1e-12, 0.0, pts)
    groups = {}
    for t in tris:
        groups.setdefault(patch_of(pts[t]), []).append(t)
    with open(out, "w") as f:
        for name in ["walls", "symmetry", "main_inlet", "outlet", "branch_inlet"]:
            f.write(f"solid {name}\n")
            for t in groups.get(name, []):
                a, b, c = pts[t]
                n = np.cross(b - a, c - a)
                n = n / (np.linalg.norm(n) or 1.0)
                f.write(f"  facet normal {n[0]:.9g} {n[1]:.9g} {n[2]:.9g}\n    outer loop\n")
                for p in (a, b, c):
                    f.write(f"      vertex {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}\n")
                f.write("    endloop\n  endfacet\n")
            f.write(f"endsolid {name}\n")
    print({k: len(v) for k, v in groups.items()})


if __name__ == "__main__":
    main()
