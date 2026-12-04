#!/usr/bin/env python3
"""Pictures of the gallery page "Meshes that move" (docs/gallery/motion.md).

    python3 tools/gallery/motion_gallery.py target/release/kofl target/gallery [entry ...]

For every entry the script copies the inputs from
examples/gallery/motion/<entry>/ into the work folder, runs the commands the
gallery page lists (kofl motion build, kofl motion check), and draws the
bundle from its files alone: the meshes of the epochs are read with h5py,
the nodes are moved by the rule of docs/motion-bundle.md with the motion
laws evaluated here (an implementation of its own, held against the check
values of motion.json), and the cut through the axis is coloured by the
node weight.

Needs Python 3 with numpy, h5py and matplotlib. MurmelCraft is not used:
it shows a mesh as stored, and these pictures show it moved.
"""

import json
import math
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
from matplotlib.patches import Rectangle

REPO = Path(__file__).resolve().parents[2]
INPUTS = REPO / "examples" / "gallery" / "motion"
FIGURES = REPO / "docs" / "figures" / "gallery"

# entry -> (builds, the bundle that is drawn, the angles of the four cuts)
ENTRIES = {
    "cylinder-piston": {
        "builds": [("cylinder.json", "cylinder"), ("cylinder-layers.json", "cylinder-layers")],
        "draw": "cylinder-layers",
        "angles": [0.0, 60.0, 110.0, 180.0],
        "figure": "motion-cylinder-piston.png",
        "title": "Cylinder with a piston: the cell layers follow the piston and are renewed",
    },
    "valve-in-pipe": {
        "builds": [
            ("valve.json", "valve"),
            ("valve-layers.json", "valve-layers"),
            ("valve-lift-table.json", "valve-lift-table"),
        ],
        "draw": "valve-layers",
        "angles": [0.0, 70.0, 120.0, 180.0],
        "figure": "motion-valve-in-pipe.png",
        "title": "Valve in a pipe: the valve opens into the pipe, the gap gains layers",
    },
}

INK = "#1f2933"
MUTED = "#6b7280"
GRID = "#e5e7eb"
SOLID = "#c9ced6"
LINE = "#2563eb"
EVENT = "#9ca3af"


# --- the motion laws of docs/motion-bundle.md, section 5 -------------------


def solve_cyclic(a, b, c, d):
    """a[i] x[i-1] + b[i] x[i] + c[i] x[i+1] = d[i], indices wrap."""
    n = len(d)
    m = np.zeros((n, n))
    for i in range(n):
        m[i, (i - 1) % n] += a[i]
        m[i, i] += b[i]
        m[i, (i + 1) % n] += c[i]
    return np.linalg.solve(m, np.array(d))


class Law:
    def __init__(self, motion, period):
        self.kind = motion["kind"]
        self.period = period
        self.m = motion
        if self.kind == "table":
            theta = list(motion["theta"])
            s = list(motion["s"])
            if len(theta) > 1 and abs(theta[-1] - theta[0] - period) <= 1e-12 * period:
                theta.pop()
                s.pop()
            n = len(theta)
            h = [(theta[(i + 1) % n] - theta[i]) % period or period for i in range(n)]
            sec = [(s[(i + 1) % n] - s[i]) / h[i] for i in range(n)]
            how = motion["interpolation"]
            if how == "cubic_periodic":
                self.c = solve_cyclic(
                    [h[i - 1] for i in range(n)],
                    [2 * (h[i - 1] + h[i]) for i in range(n)],
                    h,
                    [6 * (sec[i] - sec[i - 1]) for i in range(n)],
                )
            elif how == "monotone_cubic":
                self.c = []
                for i in range(n):
                    d0, d1 = sec[i - 1], sec[i]
                    if d0 * d1 <= 0:
                        self.c.append(0.0)
                    else:
                        w1, w2 = 2 * h[i] + h[i - 1], h[i] + 2 * h[i - 1]
                        self.c.append((w1 + w2) / (w1 / d0 + w2 / d1))
            elif how != "linear":
                raise SystemExit(f"unknown table interpolation {how}")
            self.theta, self.s, self.h = theta, s, h

    def __call__(self, theta):
        m = self.m
        if self.kind == "crank_slider":
            r, rod, e = m["stroke"] / 2, m["rod"], m.get("pin_offset", 0.0)
            phi = math.radians(theta - m.get("tdc", 0.0))
            side = r * math.sin(phi) - e
            top = r + math.sqrt(rod * rod - e * e)
            return -(top - r * math.cos(phi) - math.sqrt(rod * rod - side * side))
        if self.kind == "harmonic":
            angle = 2 * math.pi * (theta - m.get("phase", 0.0)) / self.period
            return -0.5 * m["amplitude"] * (1 - math.cos(angle))
        if self.kind != "table":
            raise SystemExit(f"unknown motion law {self.kind}")
        knots, s, n = self.theta, self.s, len(self.theta)
        off = (theta - knots[0]) % self.period
        i = max(k for k in range(n) if knots[k] - knots[0] <= off)
        j = (i + 1) % n
        h, u = self.h[i], off - (knots[i] - knots[0])
        how = m["interpolation"]
        if how == "linear":
            return s[i] + u * (s[j] - s[i]) / h
        c = self.c
        if how == "cubic_periodic":
            return (
                s[i]
                + u * ((s[j] - s[i]) / h - h * (2 * c[i] + c[j]) / 6)
                + u * u * c[i] / 2
                + u**3 * (c[j] - c[i]) / (6 * h)
            )
        t = u / h
        return (
            (2 * t**3 - 3 * t**2 + 1) * s[i]
            + (t**3 - 2 * t**2 + t) * h * c[i]
            + (-2 * t**3 + 3 * t**2) * s[j]
            + (t**3 - t**2) * h * c[j]
        )


# --- reading a bundle -------------------------------------------------------


def read_epoch(path, arrays):
    """Points, faces (lists of point numbers) and the weight arrays of an
    epoch file; the points of the partitions are simply put one after the
    other, which is enough for a picture."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        points = g["Points"][:]
        point_data = g["PointData"]
        missing = [a for a in arrays if a not in point_data]
        if missing:
            have = ", ".join(sorted(point_data.keys()))
            raise SystemExit(f"{path}: no point array {missing[0]}; the file has: {have}")
        weights = [point_data[a][:] for a in arrays]
        n_points = g["NumberOfPoints"][:]
        n_faces = g["NumberOfFaces"][:]
        n_ids = g["NumberOfFaceConnectivityIds"][:]
        offsets = g["FaceOffsets"][:]
        conn = g["FaceConnectivity"][:]
        faces = []
        p0 = o0 = c0 = 0
        for part in range(len(n_points)):
            off = offsets[o0 : o0 + n_faces[part] + 1]
            ids = conn[c0 : c0 + n_ids[part]] + p0
            faces.extend(ids[off[k] : off[k + 1]] for k in range(n_faces[part]))
            p0 += n_points[part]
            o0 += n_faces[part] + 1
            c0 += n_ids[part]
    return points, faces, weights


def cut_faces(points, faces, radius):
    """The faces in the plane z = 0, each once."""
    flat = np.abs(points[:, 2]) < 1e-9 * radius
    seen, out = set(), []
    for face in faces:
        if flat[face].all():
            key = tuple(sorted(int(v) for v in face))
            if key not in seen:
                seen.add(key)
                out.append(np.asarray(face))
    if not out:
        raise SystemExit("no faces in the plane z = 0: core_cells must be even for this picture")
    return out


def draw(entry, spec, bundle):
    index = json.loads((bundle / "motion.json").read_text())
    period = index["parameter"]["period"]
    bodies = index["bodies"]
    laws = [Law(b["motion"], period) for b in bodies]
    for body, law in zip(bodies, laws):
        scale = max(abs(v) for v in body["check"]["s"]) or 1.0
        worst = max(abs(law(t) - v) for t, v in zip(body["check"]["theta"], body["check"]["s"]))
        if worst > 1e-12 * scale:
            raise SystemExit(f"{entry}: the law of {body['name']} differs from its check values by {worst:e}")
    config = index["generator"]["config"]
    case = index["generator"]["case"]
    epochs = index["epochs"]
    radius = config["bore"] / 2 if case == "cylinder_piston" else config["pipe_radius"]

    def epoch_at(theta):
        return next(e for e in epochs if e["start"] <= theta < e["end"] or e is epochs[-1])

    def moved(epoch, theta):
        arrays = [epoch["weights"][b["name"]] for b in bodies]
        points, faces, weights = read_epoch(bundle / epoch["mesh"], arrays)
        x = points.copy()
        for body, law, w in zip(bodies, laws, weights):
            step = (law(theta) - law(epoch["rest"])) * np.array(body["axis"])
            x += w[:, None] * step[None, :]
        return x, faces, weights[0]

    # the extent every cut shares: the largest reach of the body
    reach = max(abs(law(period * k / 720)) for law in laws for k in range(720))
    if case == "cylinder_piston":
        clearance = config["stroke"] / (config["compression_ratio"] - 1)
        length = clearance + reach
    else:
        length = config["pipe_length"]
    mesh_height = 2.95 * 1.1 * length / (2 * radius) + 0.5
    height = mesh_height + 3.6
    fig = plt.figure(figsize=(14, height), dpi=120, facecolor="white")
    grid = fig.add_gridspec(2, 12, height_ratios=[mesh_height, 2.0], hspace=0.32, wspace=1.6,
                            left=0.05, right=0.925, top=1 - 0.95 / height, bottom=0.55 / height)
    fig.text(0.05, 1 - 0.36 / height, spec["title"], ha="left", fontsize=15, color=INK, weight="bold")
    fig.text(0.05, 1 - 0.62 / height,
             "Cut through the axis, the nodes moved by their weights; grey: solid. "
             "Grey lines in the curves: the mesh is renewed there and a hand-over file takes the solution across.",
             ha="left", fontsize=9.5, color=MUTED)
    mesh_axes = []
    for k, theta in enumerate(spec["angles"]):
        ax = fig.add_subplot(grid[0, 3 * k : 3 * k + 3])
        mesh_axes.append(ax)
        epoch = epoch_at(theta)
        x, faces, weight = moved(epoch, theta)
        cut = cut_faces(x, faces, radius)
        polygons = [np.column_stack((x[f, 1], x[f, 0])) * 1e3 for f in cut]
        values = [weight[f].mean() for f in cut]
        s = laws[0](theta)
        if case == "cylinder_piston":
            top = (clearance - s) * 1e3
            ax.add_patch(Rectangle((-radius * 1e3, top), 2e3 * radius, length * 1e3 * 1.04 - top + 6,
                                   color=SOLID, lw=0, zorder=0))
            ax.add_patch(Rectangle((-radius * 1e3, -5), 2e3 * radius, 5, color=SOLID, lw=0, zorder=0))
        else:
            seat, t = config["port_length"], config["head_thickness"]
            rs, rp, rv = config["stem_radius"], config["port_radius"], config["valve_radius"]
            ax.add_patch(Rectangle((-rs * 1e3, -4), 2e3 * rs, (seat + s) * 1e3 + 4, color=SOLID, lw=0, zorder=0))
            ax.add_patch(Rectangle((-rv * 1e3, (seat + s) * 1e3), 2e3 * rv, t * 1e3, color=SOLID, lw=0, zorder=0))
            for side in (-1, 1):
                ax.add_patch(Rectangle((side * rp * 1e3, 0), side * (radius - rp) * 1e3, seat * 1e3,
                                       color=SOLID, lw=0, zorder=0))
        coll = PolyCollection(polygons, array=np.array(values), cmap="viridis", clim=(0, 1),
                              edgecolors="white", linewidths=0.35, zorder=2)
        ax.add_collection(coll)
        ax.set_xlim(-radius * 1e3 * 1.04, radius * 1e3 * 1.04)
        ax.set_ylim(length * 1e3 * 1.04, -length * 1e3 * 0.06)
        ax.set_aspect("equal")
        ax.set_title(f"{theta:g}°  ·  mesh {epoch['index']}  ·  {epoch['cells']:,} cells",
                     fontsize=11, color=INK)
        ax.tick_params(colors=MUTED, labelsize=8, length=2)
        for side in ax.spines.values():
            side.set_visible(False)
        if k == 0:
            ax.set_ylabel("x along the axis, mm", color=MUTED, fontsize=9)
        else:
            ax.set_yticklabels([])
    box = mesh_axes[-1].get_position()
    bar_axis = fig.add_axes([0.945, box.y0, 0.011, box.height])
    bar = fig.colorbar(coll, cax=bar_axis, orientation="vertical")
    bar.set_label(f"weight of the node for the {bodies[0]['name']}", color=INK, fontsize=9)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    bar.outline.set_visible(False)

    # three curves over the cycle, each on its own axis
    angles = np.linspace(0, period, 721)
    events = [e["theta"] for e in index["events"]]
    panels = [fig.add_subplot(grid[1, 0:4]), fig.add_subplot(grid[1, 4:8]), fig.add_subplot(grid[1, 8:12])]
    lift = np.array([laws[0](t) for t in angles]) * 1e3
    panels[0].plot(angles, lift, color=LINE, lw=2)
    panels[0].set_title(f"displacement s of the {bodies[0]['name']}, mm", fontsize=10, color=INK, loc="left")
    steps_x, steps_y = [], []
    for e in epochs:
        steps_x += [e["start"], e["end"]]
        steps_y += [e["cells"], e["cells"]]
    panels[1].plot(steps_x, steps_y, color=LINE, lw=2)
    panels[1].set_ylim(0, max(steps_y) * 1.15)
    panels[1].set_title(f"cells of the mesh in use ({len(epochs)} meshes, {len(events)} hand-overs)",
                        fontsize=10, color=INK, loc="left")
    for rows in index["certificate"]["epochs"]:
        e = epochs[rows["index"]]
        keep = [(t, v) for t, v in zip(rows["theta"], rows["min_volume_ratio"]) if e["start"] <= t <= e["end"]]
        panels[2].plot([t for t, _ in keep], [v for _, v in keep], color=LINE, lw=2)
    limit = index["certificate"]["limits"]["min_volume_ratio"]
    panels[2].axhline(limit, color="#b45309", lw=1.2, ls=(0, (4, 3)))
    panels[2].text(period, limit, f"limit {limit:g} ", color=MUTED, fontsize=8, va="bottom", ha="right")
    panels[2].set_ylim(0, None)
    panels[2].set_title("smallest cell volume against the stored mesh (certificate)", fontsize=10,
                        color=INK, loc="left")
    for ax in panels:
        for t in events:
            ax.axvline(t, color=EVENT, lw=0.8, zorder=0)
        ax.set_xlim(0, period)
        ax.set_xticks(np.arange(0, period + 1, 90 if period <= 360 else 180))
        ax.set_xlabel("crank angle, degrees", color=MUTED, fontsize=9)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.tick_params(colors=MUTED, labelsize=8, length=2)
        for name, side in ax.spines.items():
            side.set_visible(name == "bottom")
            side.set_color(GRID)
    FIGURES.mkdir(parents=True, exist_ok=True)
    out = FIGURES / spec["figure"]
    fig.savefig(out)
    plt.close(fig)
    return out


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    kofl = Path(sys.argv[1]).resolve()
    work = Path(sys.argv[2]).resolve()
    names = sys.argv[3:] or list(ENTRIES)
    for name in names:
        if name not in ENTRIES:
            raise SystemExit(f"no entry {name}; entries: {', '.join(ENTRIES)}")
        spec = ENTRIES[name]
        folder = work / "motion" / name
        if folder.exists():
            shutil.rmtree(folder)
        shutil.copytree(INPUTS / name, folder)
        results = {}
        for config, out in spec["builds"]:
            for command in (["motion", "build", config, out], ["motion", "check", out]):
                run = subprocess.run([kofl, *command], cwd=folder, capture_output=True, text=True)
                if run.returncode != 0:
                    raise SystemExit(f"kofl {' '.join(command)} failed in {folder}:\n{run.stderr}")
                results[" ".join(command)] = json.loads(run.stdout)
        (folder / "results.json").write_text(json.dumps(results, indent=1) + "\n")
        figure = draw(name, spec, folder / spec["draw"])
        print(f"{name}: {figure.relative_to(REPO)}")


if __name__ == "__main__":
    main()
