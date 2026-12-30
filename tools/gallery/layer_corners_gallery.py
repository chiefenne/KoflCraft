#!/usr/bin/env python3
"""The picture of gallery entry "Wall layers in the corners of a square tee".

    python3 tools/gallery/layer_corners_gallery.py target/release/kofl target/gallery

Meshes the tee twice (plain and smooth layer directions), cuts both meshes
across the straight duct and draws the cut cells, coloured by the largest
non-orthogonality of a cell's faces. Needs numpy, matplotlib and h5py. The
numbers of the gallery page are printed from the two reports.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

REPO = Path(__file__).resolve().parents[2]
CUT = 2.03  # x of the cut, clear of the junction at x = 4 to 5


def cells(path):
    """Every cell as its list of faces (arrays of points)."""
    with h5py.File(path) as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        n = {k: g[k][:] for k in g if k.startswith("NumberOf")}
        a = {
            k: g[k][:]
            for k in (
                "Points",
                "FaceConnectivity",
                "FaceOffsets",
                "PolyhedronToFaces",
                "PolyhedronOffsets",
                "CellData/vtkGhostType",
            )
        }
    out = []
    at = dict(points=0, conn=0, off=0, to=0, poly=0, cell=0)
    for k in range(len(n["NumberOfCells"])):
        nc, nf = n["NumberOfCells"][k], n["NumberOfFaces"][k]
        points = a["Points"][at["points"] :]
        conn = a["FaceConnectivity"][at["conn"] :]
        off = a["FaceOffsets"][at["off"] : at["off"] + nf + 1]
        to = a["PolyhedronToFaces"][at["to"] :]
        poly = a["PolyhedronOffsets"][at["poly"] : at["poly"] + nc + 1]
        ghost = a["CellData/vtkGhostType"][at["cell"] : at["cell"] + nc]
        for c in range(nc):
            if ghost[c]:
                continue
            faces = to[poly[c] : poly[c + 1]]
            out.append([points[conn[off[i] : off[i + 1]]] for i in faces])
        at["points"] += n["NumberOfPoints"][k]
        at["conn"] += n["NumberOfFaceConnectivityIds"][k]
        at["off"] += nf + 1
        at["to"] += n["NumberOfPolyhedronToFaceIds"][k]
        at["poly"] += nc + 1
        at["cell"] += nc
    return out


def face(p):
    """Area vector and centre of a face, fanned from its vertex mean."""
    m = p.mean(0)
    q = np.roll(p, -1, 0)
    n = np.cross(p - m, q - m) / 2
    w = np.linalg.norm(n, axis=1)
    return n.sum(0), ((p + q + m) / 3 * w[:, None]).sum(0) / w.sum()


def centre(faces):
    """Centre of a cell from the pyramids on its faces."""
    fs = [face(p) for p in faces]
    m = np.mean([c for _, c in fs], 0)
    v = np.array([abs(n @ (c - m)) for n, c in fs])
    x = np.array([m + 0.75 * (c - m) for _, c in fs])
    return (v[:, None] * x).sum(0) / v.sum(), fs


def sections(faces, x):
    """The closed outlines of a cell in the plane at `x`: (y, z) points.
    Each triangle of a face's fan gives one segment; a cell that is not
    convex can have several outlines."""
    ends = []
    for p in faces:
        m = p.mean(0)
        for a, b in zip(p, np.roll(p, -1, 0)):
            t = np.array([a, b, m])
            d = t[:, 0] - x
            hit = [
                t[i, 1:] + (t[j, 1:] - t[i, 1:]) * (d[i] / (d[i] - d[j]))
                for i, j in ((0, 1), (1, 2), (2, 0))
                if (d[i] < 0) != (d[j] < 0)
            ]
            if len(hit) == 2 and np.abs(hit[0] - hit[1]).max() > 1e-9:
                ends.append(hit)
    loops = []
    while ends:
        chain = list(ends.pop())
        while ends:
            gap, i, s = min(
                (np.abs(chain[-1] - e[s]).max(), i, s) for i, e in enumerate(ends) for s in (0, 1)
            )
            if gap > 1e-7:
                break
            chain.append(ends.pop(i)[1 - s])
        if len(chain) > 3:
            loops.append(np.array(chain[:-1]))
    return loops


def cut(path):
    """Outlines of the cells at the cut and the worst face angle of each."""
    near = [c for c in cells(path) if abs(np.concatenate(c)[:, 0].mean() - CUT) < 0.6]
    found = [centre(c) for c in near]
    # a face is found from both sides by its centre
    sides = {}
    for i, (_, fs) in enumerate(found):
        for n, c in fs:
            sides.setdefault(tuple(np.round(c, 7)), []).append((i, n))
    worst = np.zeros(len(near))
    for pair in sides.values():
        if len(pair) == 2:
            (i, n), (j, _) = pair
            d = found[j][0] - found[i][0]
            cos = abs(d @ n) / (np.linalg.norm(d) * np.linalg.norm(n))
            angle = np.degrees(np.arccos(min(cos, 1.0)))
            worst[[i, j]] = np.maximum(worst[[i, j]], angle)
    return [(s, w) for c, w in zip(near, worst) for s in sections(c, CUT)]


def main():
    kofl, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve() / "layer-corners"
    source = REPO / "examples/gallery/polyhedral/layer-corners"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.4), layout="constrained")
    for ax, name, title in (
        (axes[0], "settings-plain", "Along the wall normals (before)"),
        (axes[1], "settings", "Turned towards the corners (now)"),
    ):
        out = work / name
        subprocess.run(
            [kofl, "mesh", REPO / "test-fixtures/tee/tee.stl", out, "--patches",
             REPO / "test-fixtures/tee/tee.patches.json", "--settings", source / f"{name}.json"],
            check=True, capture_output=True,
        )
        report = json.loads((out / "report.json").read_text())
        g = report["layer_growth"]
        print(name, report["polyhedra"], "cells", report["generation_seconds"], "s", json.dumps(g))
        shapes = cut(out / "foehncraft.vtkhdf")
        cells_ = PolyCollection([s for s, _ in shapes], cmap="turbo", edgecolors="black", linewidths=0.4)
        cells_.set_array(np.array([w for _, w in shapes]))
        cells_.set_clim(0, 80)
        ax.add_collection(cells_)
        ax.set_aspect("equal")
        ax.autoscale_view()
        ax.set_axis_off()
        beside = g["non_orthogonality"]["beside"]["above_70"]
        ax.set_title(f"{title}\n{100 * g['mean_share']:.0f} % of the layer height kept, "
                     f"{beside} layer faces above 70°", fontsize=12)
    fig.colorbar(cells_, ax=axes, shrink=0.8, label="largest non-orthogonality of the cell's faces, degrees")
    figure = REPO / "docs/figures/gallery/poly_layer_corners.jpg"
    fig.savefig(figure, dpi=140, pil_kwargs={"quality": 88})
    print(figure)


if __name__ == "__main__":
    main()
