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

The two hand-over entries (cylinder-alternate, elbow-handover) are drawn by
draw_handover: a smooth field is put on the old mesh and taken to the new
mesh with the formula of docs/motion-bundle.md, section 6, from the transfer
file alone (overlap volumes and centroids), as a solver does it.

The planner entry (engine-planner) is drawn by draw_plan from the index of
the bundle and the plan.json of its work folder: the valve lift, the epochs
with the angle each mesh was made at, and the cut of three of the meshes.

The entry valve-closing is drawn by draw_regions: the cells of the cut are
coloured by the connected part of the mesh they belong to, found here from
the faces the cells share, so a gap that leaks would show as one colour.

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
import matplotlib.ticker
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
    "cylinder-alternate": {
        "builds": [("cylinder-alternate.json", "cylinder-alternate")],
        "handover": {"bundle": "cylinder-alternate", "event": 4},
        "figure": "motion-polyhedral-event.png",
        "title": "Hand-over between two different meshes of the cylinder (event 4 of 10, at 109°)",
    },
    "elbow-handover": {
        "commands": [
            ["mesh", "{repo}/test-fixtures/elbow/elbow.stl", "elbow-coarse", "--level", "coarse"],
            ["mesh", "{repo}/test-fixtures/elbow/elbow.stl", "elbow-medium", "--level", "medium"],
            ["motion", "transfer", "elbow-coarse/foehncraft.vtkhdf", "elbow-medium/foehncraft.vtkhdf",
             "elbow-handover", "--back"],
        ],
        "handover": {"old": "elbow-coarse/foehncraft.vtkhdf", "new": "elbow-medium/foehncraft.vtkhdf",
                     "transfer": "elbow-handover"},
        "figure": "motion-transfer-elbow.png",
        "title": "Hand-over between two polyhedral meshes of an elbow (kofl motion transfer)",
    },
    "engine-chamber-valve": {
        "commands": [
            ["mesh", "{repo}/test-fixtures/engine-chamber/chamber.stl", "chamber",
             "--settings", "{repo}/test-fixtures/engine-chamber/settings.json"],
        ],
        "builds": [("valve-chamber.json", "valve-chamber")],
        "weights": {"bundle": "valve-chamber", "body": "valve", "theta": 180.0},
        "figure": "motion-engine-chamber-weights.png",
        "title": "A valve moves in a mesh of kofl mesh: node weights (RBF) and the certificate",
    },
    "valve-closing": {
        "builds": [("valve-closing.json", "valve-closing")],
        "regions": {"bundle": "valve-closing", "angles": [0.0, 345.0, 450.0]},
        "figure": "motion-valve-closing.png",
        "title": "A valve that closes: the mesh is cut along the edge of the port",
    },
    "engine-planner": {
        "files": [
            "test-fixtures/engine-chamber/flat.stl",
            "test-fixtures/engine-chamber/flat.patches.json",
            "test-fixtures/engine-chamber/settings.json",
        ],
        "builds": [("valve-plan.json", "valve-plan")],
        "plan": {"bundle": "valve-plan", "body": "valve", "lift": 0.008},
        "figure": "motion-engine-planner.png",
        "title": "KoflCraft chooses the meshes of a valve cycle: the STL moved and meshed where a limit breaks",
    },
}

INK = "#1f2933"
MUTED = "#6b7280"
GRID = "#e5e7eb"
SOLID = "#c9ced6"
LINE = "#2563eb"
EVENT = "#9ca3af"
OLD = "#2563eb"
NEW = "#ea580c"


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


# --- hand-over between two meshes ------------------------------------------


def read_cells(path, arrays=()):
    """Points, faces, the faces of every cell under its KoflCraft number
    (OriginalCellIds, the number a transfer file uses; ghost cells left
    out) and the point arrays asked for."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        points = g["Points"][:]
        weights = [g["PointData"][a][:] for a in arrays]
        n_points, n_cells = g["NumberOfPoints"][:], g["NumberOfCells"][:]
        n_faces, n_ids = g["NumberOfFaces"][:], g["NumberOfFaceConnectivityIds"][:]
        n_links = g["NumberOfPolyhedronToFaceIds"][:]
        offsets, conn = g["FaceOffsets"][:], g["FaceConnectivity"][:]
        cell_offsets, cell_faces = g["PolyhedronOffsets"][:], g["PolyhedronToFaces"][:]
        number, ghost = g["CellData/OriginalCellIds"][:], g["CellData/vtkGhostType"][:]
        faces, cells = [], {}
        p0 = o0 = c0 = k0 = q0 = l0 = 0
        for part in range(len(n_points)):
            off = offsets[o0 : o0 + n_faces[part] + 1]
            ids = conn[c0 : c0 + n_ids[part]] + p0
            f0 = len(faces)
            faces.extend(ids[off[k] : off[k + 1]] for k in range(n_faces[part]))
            own = cell_offsets[q0 : q0 + n_cells[part] + 1]
            links = cell_faces[l0 : l0 + n_links[part]] + f0
            for c in range(n_cells[part]):
                if ghost[k0 + c] == 0:
                    cells[int(number[k0 + c])] = links[own[c] : own[c + 1]]
            p0 += n_points[part]
            o0 += n_faces[part] + 1
            c0 += n_ids[part]
            k0 += n_cells[part]
            q0 += n_cells[part] + 1
            l0 += n_links[part]
    return points, faces, cells, weights


def slice_cells(points, faces, cells, axis, value):
    """The cut of every cell with the plane x[axis] = value: cell number ->
    closed polygons in the two other coordinates. A point of the cut lies
    on a mesh edge, so the pieces of a cell are joined by the edges. Columns
    of `points` after the three coordinates (a weight) are carried along."""
    d = points[:, axis] - value
    above = d > 0
    keep = [k for k in range(points.shape[1]) if k != axis]
    out = {}
    for cell, own in cells.items():
        links = {}
        for f in own:
            face = faces[f]
            side = above[face]
            if side.all() or not side.any():
                continue
            n = len(face)
            cross = []
            for k in range(n):
                a, b = int(face[k]), int(face[(k + 1) % n])
                if above[a] != above[b]:
                    t = d[a] / (d[a] - d[b])
                    cross.append(((min(a, b), max(a, b)), points[a] + t * (points[b] - points[a])))
            if len(cross) > 2:  # a face that is not convex: pair the crossings along the cut line
                spread = np.ptp(np.array([x[:3] for _, x in cross]), axis=0)
                cross.sort(key=lambda c: c[1][int(np.argmax(spread))])
            for k in range(0, len(cross) - 1, 2):
                (p, xp), (q, xq) = cross[k], cross[k + 1]
                links.setdefault(p, [xp, []])[1].append(q)
                links.setdefault(q, [xq, []])[1].append(p)
        loops = []
        while links:
            start = next(iter(links))
            loop, at, before = [], start, None
            while at in links:
                x, around = links.pop(at)
                loop.append(x[keep])
                ahead = [q for q in around if q != before and q in links]
                if not ahead:
                    break
                before, at = at, ahead[0]
            if len(loop) > 2:
                loops.append(np.array(loop))
        if loops:
            out[cell] = loops
    return out


def read_transfer(path):
    with h5py.File(path, "r") as f:
        g = f["cells"]
        t = {k: g[k][:] for k in ("identity", "rows", "offsets", "columns", "volumes", "centroids")}
        t["from_cells"], t["to_cells"] = int(f.attrs["from_cells"]), int(f.attrs["to_cells"])
    return t


def hand_over(t, field, gradient):
    """The second-order hand-over of docs/motion-bundle.md, section 6, from
    the transfer file alone: the old cells get the field at their centroid
    and its gradient, the new cells q_j = sum V_ij (q_i + grad q_i (c_ij -
    x_i)) / V_j. Returns the old values, the new values, the field at the
    new centroids, the two integrals and the old cells per new cell. Only
    for a transfer without identity cells (both entries here)."""
    if (t["identity"] >= 0).any():
        raise SystemExit("this picture needs a hand-over without identity cells")
    v, c, col = t["volumes"], t["centroids"], t["columns"]
    row = np.repeat(t["rows"], np.diff(t["offsets"]))
    v_old = np.bincount(col, weights=v, minlength=t["from_cells"])
    v_new = np.bincount(row, weights=v, minlength=t["to_cells"])
    x_old = np.column_stack([np.bincount(col, weights=v * c[:, k], minlength=t["from_cells"]) for k in range(3)])
    x_new = np.column_stack([np.bincount(row, weights=v * c[:, k], minlength=t["to_cells"]) for k in range(3)])
    x_old /= v_old[:, None]
    x_new /= v_new[:, None]
    q_old = field(x_old)
    pieces = q_old[col] + np.einsum("pk,pk->p", gradient(x_old)[col], c - x_old[col])
    q_new = np.bincount(row, weights=v * pieces, minlength=t["to_cells"]) / v_new
    return {
        "old": q_old,
        "new": q_new,
        "exact": field(x_new),
        "integral_old": float(np.sum(v_old * q_old)),
        "integral_new": float(np.sum(v_new * q_new)),
        "partners": np.diff(t["offsets"]),
    }


def blob(centre, width, slope):
    """A smooth field for the pictures, with its gradient: a bump of 1 at
    `centre` (lengths scaled by `width`) on a ramp along x."""
    centre, width = np.array(centre), np.array(width)

    def field(x):
        u = (x - centre) / width
        return np.exp(-np.sum(u * u, axis=1)) + slope * x[:, 0]

    def gradient(x):
        u = (x - centre) / width
        g = -2 * u / width * np.exp(-np.sum(u * u, axis=1))[:, None]
        g[:, 0] += slope
        return g

    return field, gradient


def style(ax, grid_axis="y"):
    ax.grid(axis=grid_axis, color=GRID, lw=0.8)
    ax.tick_params(colors=MUTED, labelsize=8, length=2)
    for name, side in ax.spines.items():
        side.set_visible(name == "bottom")
        side.set_color(GRID)


def draw_handover(entry, spec, folder):
    how = spec["handover"]
    if "bundle" in how:
        # an event of a bundle: both meshes moved to the angle of the event
        bundle = folder / how["bundle"]
        index = json.loads((bundle / "motion.json").read_text())
        event = index["events"][how["event"]]
        period = index["parameter"]["period"]
        bodies = index["bodies"]
        laws = [Law(b["motion"], period) for b in bodies]
        config = index["generator"]["config"]
        radius = config["bore"] / 2
        meshes = []
        for k in (event["from"], event["to"]):
            epoch = index["epochs"][k]
            points, faces, cells, weights = read_cells(bundle / epoch["mesh"], [epoch["weights"][b["name"]] for b in bodies])
            for body, law, w in zip(bodies, laws, weights):
                step = (law(event["theta"]) - law(epoch["rest"])) * np.array(body["axis"])
                points = points + w[:, None] * step[None, :]
            meshes.append((points, faces, cells))
        transfer = read_transfer(bundle / event["transfer"])
        closures = [(f"{e['theta']:g}°", e["closure"]) for e in index["events"]]
        length = float(meshes[0][0][:, 0].max())
        # millimetres; the picture has x along the axis downwards, as the other cylinder pictures
        scale, axis, value = 1e3, 2, 1e-7 * radius
        to_picture = lambda loop: np.column_stack((loop[:, 1], loop[:, 0])) * scale
        field, gradient = blob((0.62 * length, 0.35 * radius, 0.0), (0.22 * length, 0.45 * radius, 2 * radius), 0.25 / length)
        extent = (-radius * scale * 1.04, radius * scale * 1.04, length * scale * 1.03, -length * scale * 0.03)
        zoom = (0.05 * radius * scale, 0.72 * radius * scale, length * scale * 1.0, length * scale * 0.66)
        labels = ("y, mm", "x along the axis, mm")
        names = (f"before: mesh {event['from']}", f"after: mesh {event['to']}")
        facts = f"{event['cells']['pairs']:,} overlaps of {transfer['from_cells']:,} old with {transfer['to_cells']:,} new cells"
        sub = ("Cut through the axis at the angle of the event; the two meshes differ in their layers and in their cross-section.\n"
               "A field is put on the old mesh and taken to the new one with the overlap volumes and centroids of the hand-over file.")
        closure_title = "closure of every hand-over of the cycle"
    else:
        meshes = []
        for key in ("old", "new"):
            points, faces, cells, _ = read_cells(folder / how[key])
            meshes.append((points, faces, cells))
        transfer = read_transfer(folder / how["transfer"] / "transfer.h5")
        report = json.loads((folder / how["transfer"] / "transfer.json").read_text())
        closures = [("old to new", report["closure"]), ("new to old", report["back"]["closure"])]
        scale, axis, value = 1.0, 2, 0.5 + 1e-7
        to_picture = lambda loop: loop
        low, high = meshes[0][0].min(axis=0), meshes[0][0].max(axis=0)
        field, gradient = blob(how.get("centre", (2.45, 0.6, 0.5)), (0.55, 0.45, 2.0), 0.12)
        extent = (low[0] - 0.05, high[0] + 0.05, low[1] - 0.05, high[1] + 0.05)
        zoom = how.get("zoom", (1.75, 2.45, 0.55, 1.25))
        labels = ("x, m", "y, m")
        names = ("old mesh", "new mesh")
        facts = f"{report['cells']['pairs']:,} overlaps of {transfer['from_cells']:,} old with {transfer['to_cells']:,} new cells"
        sub = ("Cut through the middle of the duct (z = 0.5); no cell of one mesh is a cell of the other.\n"
               "A field is put on the old mesh and taken to the new one with the overlap volumes and centroids of the hand-over file.")
        closure_title = "closure of the hand-over, there and back"

    result = hand_over(transfer, field, gradient)
    cuts = [slice_cells(points, faces, cells, axis, value) for points, faces, cells in meshes]
    low, high = float(result["old"].min()), float(result["old"].max())

    width = extent[1] - extent[0]
    tall = abs(extent[3] - extent[2])
    mesh_height = min(6.2, 4.1 * tall / width + 0.4)
    height = mesh_height + 3.7
    fig = plt.figure(figsize=(14, height), dpi=120, facecolor="white")
    grid = fig.add_gridspec(2, 12, height_ratios=[mesh_height, 2.0], hspace=0.36, wspace=1.9,
                            left=0.05, right=0.925, top=1 - 1.3 / height, bottom=0.55 / height)
    fig.text(0.05, 1 - 0.36 / height, spec["title"], ha="left", fontsize=15, color=INK, weight="bold")
    fig.text(0.05, 1 - 0.56 / height, sub, ha="left", va="top", fontsize=9.5, color=MUTED, linespacing=1.5)
    axes = []
    for k in range(2):
        ax = fig.add_subplot(grid[0, 4 * k : 4 * k + 4])
        axes.append(ax)
        values = result["old" if k == 0 else "new"]
        polygons, colours = [], []
        for cell, loops in cuts[k].items():
            for loop in loops:
                polygons.append(to_picture(loop))
                colours.append(values[cell])
        coll = PolyCollection(polygons, array=np.array(colours), cmap="viridis", clim=(low, high),
                              edgecolors="white", linewidths=0.3, zorder=2)
        ax.add_collection(coll)
        count = transfer["from_cells"] if k == 0 else transfer["to_cells"]
        ax.set_title(f"{names[k]}  ·  {count:,} cells", fontsize=11, color=INK)
        ax.add_patch(Rectangle((zoom[0], zoom[2]), zoom[1] - zoom[0], zoom[3] - zoom[2], fill=False,
                               ec=INK, lw=0.9, ls=(0, (3, 2)), zorder=3))
    ax = fig.add_subplot(grid[0, 8:12])
    axes.append(ax)
    for k, colour in ((0, OLD), (1, NEW)):
        lines = [np.vstack((to_picture(loop), to_picture(loop)[:1])) for loops in cuts[k].values() for loop in loops]
        # the old lines wider, so that a line both meshes share shows both colours
        ax.add_collection(matplotlib.collections.LineCollection(lines, colors=colour, linewidths=2.6 if k == 0 else 1.0,
                                                               zorder=2 + k, alpha=0.55 if k == 0 else 1.0))
    ax.set_title("both in the dashed frame", fontsize=11, color=INK, loc="left")
    ax.plot([], [], color=OLD, lw=2.6, alpha=0.55, label="old")
    ax.plot([], [], color=NEW, lw=1.0, label="new")
    ax.legend(loc="lower right", bbox_to_anchor=(1.02, 0.995), fontsize=9, frameon=False, ncol=2, handlelength=1.6,
              columnspacing=1.2, borderaxespad=0.2)
    for k, ax in enumerate(axes):
        box = extent if k < 2 else zoom
        ax.set_xlim(box[0], box[1])
        ax.set_ylim(box[2], box[3])
        ax.set_aspect("equal")
        ax.tick_params(colors=MUTED, labelsize=8, length=2)
        for side in ax.spines.values():
            side.set_visible(k == 2)
            side.set_color(GRID)
        ax.set_xlabel(labels[0], color=MUTED, fontsize=9)
        if k == 0:
            ax.set_ylabel(labels[1], color=MUTED, fontsize=9)
    box = axes[-1].get_position()
    bar_axis = fig.add_axes([0.945, box.y0, 0.011, box.height])
    bar = fig.colorbar(coll, cax=bar_axis, orientation="vertical")
    bar.set_label("the field (cell values)", color=INK, fontsize=9)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    bar.outline.set_visible(False)

    panels = [fig.add_subplot(grid[1, 0:4]), fig.add_subplot(grid[1, 4:8]), fig.add_subplot(grid[1, 8:12])]
    # 1: old cells per new cell
    partners = result["partners"]
    counts = np.bincount(partners)
    panels[0].bar(np.arange(len(counts)), counts, color=LINE, width=0.8)
    panels[0].set_xlim(0, len(counts))
    panels[0].xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    panels[0].set_xlabel("old cells a new cell takes from", color=MUTED, fontsize=9)
    panels[0].set_title(facts, fontsize=10, color=INK, loc="left")
    # 2: the closure measures against the limit
    marks = {"rows": ("o", LINE), "columns": ("s", "#059669"), "moments": ("^", "#7c3aed")}
    for name, (mark, colour) in marks.items():
        panels[1].plot(range(len(closures)), [max(c[name], 1e-17) for _, c in closures], mark, color=colour,
                       ms=5.5, label=name, ls="none")
    panels[1].axhline(1e-10, color="#b45309", lw=1.2, ls=(0, (4, 3)))
    panels[1].text(len(closures) - 0.55, 1.6e-10, "limit 1e-10", color=MUTED, fontsize=8, va="bottom", ha="right")
    panels[1].set_yscale("log")
    panels[1].set_ylim(1e-17, 1e-8)
    panels[1].set_xlim(-0.6, len(closures) - 0.4)
    panels[1].set_xticks(range(len(closures)))
    panels[1].set_xticklabels([name for name, _ in closures], fontsize=8)
    panels[1].legend(loc="center right", fontsize=8, frameon=False, ncol=3, bbox_to_anchor=(1.0, 0.62))
    panels[1].set_title(closure_title, fontsize=10, color=INK, loc="left")
    # 3: the field on the new mesh against the field itself
    span = high - low
    panels[2].plot([low, high], [low, high], color=EVENT, lw=1)
    panels[2].plot(result["exact"], result["new"], ".", color=LINE, ms=2.5)
    worst = float(np.abs(result["new"] - result["exact"]).max()) / span
    drift = abs(result["integral_new"] - result["integral_old"]) / abs(result["integral_old"])
    panels[2].set_xlabel("the field at the centroid of the new cell", color=MUTED, fontsize=9)
    panels[2].set_ylabel("after the hand-over", color=MUTED, fontsize=9)
    kept = "integral kept to the last digit" if drift == 0 else f"integral kept to {drift:.0e}"
    panels[2].set_title(f"{kept}; values within {100 * worst:.1f} % of the range",
                        fontsize=10, color=INK, loc="left")
    for ax in panels:
        style(ax)
    FIGURES.mkdir(parents=True, exist_ok=True)
    out = FIGURES / spec["figure"]
    fig.savefig(out)
    plt.close(fig)
    numbers = {
        "pairs": int(len(transfer["volumes"])),
        "old_cells_per_new_cell": {"mean": float(partners.mean()), "max": int(partners.max())},
        "integral_old": result["integral_old"],
        "integral_new": result["integral_new"],
        "integral_drift": drift,
        "largest_difference_to_the_field": worst,
        "closure": {name: c for name, c in closures},
    }
    (folder / "handover.json").write_text(json.dumps(numbers, indent=1) + "\n")
    return out


def draw_weights(entry, spec, folder):
    """The node weights of a bundle built from a mesh file: a cut through
    the valve axis coloured by weight, the valve stored and moved, and the
    worst face of the certificate against the limits."""
    w = spec["weights"]
    bundle = folder / w["bundle"]
    index = json.loads((bundle / "motion.json").read_text())
    body = next(b for b in index["bodies"] if b["name"] == w["body"])
    law = Law(body["motion"], index["parameter"]["period"])
    travel = law(w["theta"]) - law(0.0)
    axis = np.array(body["axis"])
    points, faces, cells, (weight,) = read_cells(bundle / "epoch_000.vtkhdf", [f"weight_{w['body']}"])
    plane = 1.3e-5  # just off z = 0, so no node of the mesh lies in the cut

    def cut(moved):
        cut = slice_cells(np.column_stack([moved, weight]), faces, cells, 2, plane)
        polys, values = [], []
        for loops in cut.values():
            for loop in loops:
                polys.append(np.column_stack([loop[:, 1], loop[:, 0]]) * 1e3)  # y right, x down
                values.append(loop[:, 2].mean())
        return polys, np.array(values)

    def frame(ax, window, title):
        ax.set_xlim(window[0], window[1])
        ax.set_ylim(window[3], window[2])
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=10, color=INK, loc="left")
        ax.tick_params(labelsize=7, colors=MUTED)
        ax.set_xlabel("y, mm", fontsize=8, color=MUTED)
        ax.set_ylabel("x along the cylinder axis, mm", fontsize=8, color=MUTED)
        for s in ax.spines.values():
            s.set_color(GRID)

    stored, values = cut(points)
    moved, _ = cut(points + np.outer(weight * travel, axis))
    fig = plt.figure(figsize=(13.0, 9.4), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.82])
    fig.suptitle(spec["title"], fontsize=12, color=INK, x=0.01, ha="left")
    ax = fig.add_subplot(grid[0, 0])
    shown = PolyCollection(stored, array=values, cmap="viridis", clim=(0, 1), edgecolors="white", linewidths=0.2)
    ax.add_collection(shown)
    frame(ax, (-45, 45, -32, 42), "node weight on the stored mesh (cut through the valve axis)")
    bar = fig.colorbar(shown, ax=ax, shrink=0.8, pad=0.01)
    bar.set_label("1 moves with the valve, 0 stays", fontsize=8)
    ax = fig.add_subplot(grid[0, 1])
    rows = index["certificate"]["epochs"][0]
    limit = index["certificate"]["limits"]["max_non_orthogonality_deg"]
    asked = json.loads((folder / "valve-chamber.json").read_text()).get("limits", {}).get(
        "max_non_orthogonality_deg", 75.0)
    ax.plot(rows["theta"], rows["max_non_orthogonality_deg"], color=LINE, lw=1.6, label="worst face of the moved mesh")
    ax.axhline(limit, color=NEW, lw=1.2, ls="--", label=f"limit raised to the stored mesh, {limit:g}°")
    ax.axhline(asked, color=EVENT, lw=1.0, ls=":", label=f"limit asked, {asked:g}°")
    lift = ax.twinx()
    angles = np.linspace(rows["theta"][0], rows["theta"][-1], 200)
    lift.plot(angles, [(law(a) - law(0.0)) * 1e3 for a in angles], color=MUTED, lw=1.0)
    lift.set_ylabel("valve travel from the stored mesh, mm (grey)", fontsize=8, color=MUTED)
    lift.tick_params(labelsize=7, colors=MUTED)
    for name, side in lift.spines.items():
        side.set_visible(False)
    ax.set_ylim(70, 92)
    ax.set_xlabel("crank angle theta, degrees", fontsize=8, color=MUTED)
    ax.set_ylabel("largest non-orthogonality, degrees", fontsize=8, color=MUTED)
    ax.set_title("certificate of the one mesh of the bundle", fontsize=10, color=INK, loc="left")
    ax.legend(fontsize=7, loc="lower left", frameon=False)
    style(ax)
    zoom = (-8, 36, -6, 20)
    for k, (polys, title) in enumerate([
        (stored, "stored mesh at the valve, lift 8 mm"),
        (moved, f"moved by its weights at theta = {w['theta']:g}°: valve closed by {-travel * 1e3:.1f} mm"),
    ]):
        ax = fig.add_subplot(grid[1, k])
        ax.add_collection(PolyCollection(polys, facecolors="#eef2f7", edgecolors=INK, linewidths=0.3))
        frame(ax, zoom, title)
    figure = folder / spec["figure"]  # stays in the work folder, not in the docs
    fig.savefig(figure, dpi=150)
    plt.close(fig)
    return figure


def draw_plan(entry, spec, folder):
    """The plan of a bundle built from an STL: the valve lift over the
    cycle, the epochs with the angle each mesh was made at, and the cut of
    three of the meshes at the valve."""
    how = spec["plan"]
    bundle = folder / how["bundle"]
    index = json.loads((bundle / "motion.json").read_text())
    body = next(b for b in index["bodies"] if b["name"] == how["body"])
    period = index["parameter"]["period"]
    law = Law(body["motion"], period)
    rest = index["epochs"][0]["rest"]

    def lift(a):
        return (how["lift"] + (law(a) - law(rest)) * body["axis"][0]) * 1e3

    epochs = index["epochs"]
    plan = json.loads((folder / f"{how['bundle']}-plan" / "plan.json").read_text())["plan"]
    fig = plt.figure(figsize=(13.0, 8.4), constrained_layout=True)
    grid = fig.add_gridspec(3, 3, height_ratios=[0.5, 0.36, 1.0])
    fig.suptitle(spec["title"], fontsize=12, color=INK, x=0.01, ha="left")
    angles = np.linspace(0.0, period, 361)
    ax = fig.add_subplot(grid[0, :])
    ax.plot(angles, [lift(a) for a in angles], color=MUTED, lw=1.4)
    ax.set_xlim(0, period)
    ax.set_ylabel("valve lift, mm", fontsize=8, color=MUTED)
    ax.set_title("the valve over one cycle (harmonic law)", fontsize=10, color=INK, loc="left")
    style(ax)
    ax.tick_params(labelsize=7, colors=MUTED)
    ax = fig.add_subplot(grid[1, :])
    for e in epochs:
        ax.barh(0, e["end"] - e["start"], left=e["start"], height=0.5, color=LINE, edgecolor="white", linewidth=2)
        ax.plot(e["rest"], 0.4, marker="v", color=INK, markersize=8, linestyle="none", clip_on=False)
        ax.text((e["start"] + e["end"]) / 2, 0, str(e["index"]), ha="center", va="center", fontsize=8, color="white")
    ax.set_xlim(0, period)
    ax.set_ylim(-0.45, 0.6)
    ax.set_yticks([])
    ax.set_xlabel("crank angle theta, degrees", fontsize=8, color=MUTED)
    used = sum(1 for m in plan["meshes"] if m.get("use", {}).get("kept"))
    ax.set_title(
        f"{len(epochs)} epochs (blue, numbered), each mesh made at the triangle: {plan['meshes_built']} meshes built, "
        f"{used} kept, {len(index['events'])} hand-overs",
        fontsize=10, color=INK, loc="left")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(labelsize=7, colors=MUTED)
    lifts = [lift(e["rest"]) for e in epochs]
    shown = sorted({int(np.argmax(lifts)), int(np.argmin(lifts)), int(np.argsort(lifts)[len(lifts) // 2])})
    plane = 1.3e-5  # just off z = 0, so no node of the mesh lies in the cut
    for k, i in enumerate(shown[:3]):
        e = epochs[i]
        points, faces, cells, _ = read_cells(bundle / e["mesh"])
        cut = slice_cells(points, faces, cells, 2, plane)
        polys = [np.column_stack([loop[:, 1], loop[:, 0]]) * 1e3 for loops in cut.values() for loop in loops]
        ax = fig.add_subplot(grid[2, k])
        ax.add_collection(PolyCollection(polys, facecolors="#eef2f7", edgecolors=INK, linewidths=0.3))
        ax.set_xlim(-8, 36)
        ax.set_ylim(20, -6)
        ax.set_aspect("equal")
        ax.set_title(f"epoch {e['index']}: mesh made at {e['rest']:g}°, lift {lifts[i]:.1f} mm, {e['cells']:,} cells",
                     fontsize=9, color=INK, loc="left")
        ax.tick_params(labelsize=7, colors=MUTED)
        ax.set_xlabel("y, mm", fontsize=8, color=MUTED)
        if k == 0:
            ax.set_ylabel("x along the cylinder axis, mm", fontsize=8, color=MUTED)
        for side in ax.spines.values():
            side.set_color(GRID)
    figure = folder / spec["figure"]  # stays in the work folder, not in the docs
    fig.savefig(figure, dpi=150)
    plt.close(fig)
    return figure


# --- a valve that closes ----------------------------------------------------


def connected_parts(points, faces, cells):
    """The connected part of every cell: cells that share a face are one
    part. The partitions of the file hold copies of the points they share,
    and the two sides of a cut lie at the same place, so points are named by
    GlobalPointIds, which read_cells leaves out: `points` holds them as its
    last column."""
    number = points[:, -1].astype(int)
    owner, root = {}, {c: c for c in cells}

    def find(c):
        while root[c] != c:
            root[c] = root[root[c]]
            c = root[c]
        return c

    for cell, own in cells.items():
        for f in own:
            key = tuple(sorted(number[faces[f]]))
            if key in owner:
                root[find(cell)] = find(owner[key])
            owner[key] = cell
    return {c: find(c) for c in cells}


def draw_regions(entry, spec, folder):
    how = spec["regions"]
    bundle = folder / how["bundle"]
    index = json.loads((bundle / "motion.json").read_text())
    config = index["generator"]["config"]
    period = index["parameter"]["period"]
    body = index["bodies"][0]
    law = Law(body["motion"], period)
    epochs = index["epochs"]
    seat, t = config["port_length"], config["head_thickness"]
    rs, rp, rv = config["stem_radius"], config["port_radius"], config["valve_radius"]
    radius, length = config["pipe_radius"], config["pipe_length"]

    fig = plt.figure(figsize=(14, 8.8), dpi=120, facecolor="white")
    n = len(how["angles"])
    grid = fig.add_gridspec(2, n, height_ratios=[6.2, 1.5], hspace=0.26, wspace=0.12,
                            left=0.055, right=0.985, top=0.9, bottom=0.07)
    fig.text(0.055, 0.962, spec["title"], ha="left", fontsize=15, color=INK, weight="bold")
    fig.text(0.055, 0.932, "Cut through the axis near the seat. Cells are coloured by the connected part of the mesh "
             "they belong to, found from the faces they share. Grey: solid. Orange line: the seal.",
             ha="left", fontsize=9.5, color=MUTED)
    for k, theta in enumerate(how["angles"]):
        ax = fig.add_subplot(grid[0, k])
        epoch = next(e for e in epochs if e["start"] <= theta < e["end"])
        path = bundle / epoch["mesh"]
        points, faces, cells, (weight,) = read_cells(path, [epoch["weights"][body["name"]]])
        with h5py.File(path, "r") as f:
            number = f["VTKHDF/internal/PointData/GlobalPointIds"][:]
        s = law(theta)
        x = points + np.outer(weight * (s - law(epoch["rest"])), body["axis"])
        x = np.column_stack((x, number))
        part = connected_parts(x, faces, cells)
        # the plane beside the axis cuts whole cells, not their faces
        cut = slice_cells(x, faces, cells, 2, 1e-4 * radius)
        inlet = min(cells, key=lambda c: x[faces[cells[c][0]], 0].mean())
        for name, own, colour in [
            ("port", lambda c: part[c] == part[inlet], "#93c5fd"),
            ("pipe", lambda c: part[c] != part[inlet], "#86efac"),
        ]:
            loops = [loop for c, all_loops in cut.items() if own(c) for loop in all_loops]
            ax.add_collection(PolyCollection([np.column_stack((q[:, 1], q[:, 0])) * 1e3 for q in loops],
                                             facecolors=colour, edgecolors="white", linewidths=0.5, zorder=2))
        parts = len(set(part.values()))
        closed = bool(epoch.get("closed_seals"))
        if closed != (parts == 2):
            raise SystemExit(f"{entry}: {parts} parts at {theta} degrees, closed_seals {epoch.get('closed_seals')}")
        ax.add_patch(Rectangle((-rs * 1e3, -4), 2e3 * rs, (seat + s) * 1e3 + 4, color=SOLID, lw=0, zorder=0))
        ax.add_patch(Rectangle((-rv * 1e3, (seat + s) * 1e3), 2e3 * rv, t * 1e3, color=SOLID, lw=0, zorder=0))
        for side in (-1, 1):
            ax.add_patch(Rectangle((side * rp * 1e3, 0), side * (radius - rp) * 1e3, seat * 1e3,
                                   color=SOLID, lw=0, zorder=0))
            if closed:
                ax.plot([side * rp * 1e3] * 2, [seat * 1e3, (seat + s) * 1e3], color=NEW, lw=3.5, zorder=4,
                        solid_capstyle="butt")
        # one side of the axis, near the seat
        ax.set_xlim(rs * 1e3 - 1.2, radius * 1e3 * 0.86)
        ax.set_ylim((seat + 0.016) * 1e3, (seat - 0.0065) * 1e3)
        ax.set_aspect("equal")
        what = "closed: two parts" if closed else "open: one part"
        ax.set_title(f"{theta:g}°  ·  lift {s * 1e3:.2f} mm  ·  {what}", fontsize=11, color=INK)
        ax.set_xlabel("distance from the axis, mm", color=MUTED, fontsize=9)
        ax.tick_params(colors=MUTED, labelsize=8, length=2)
        for side in ax.spines.values():
            side.set_visible(False)
        if k == 0:
            ax.set_ylabel("x along the axis, mm", color=MUTED, fontsize=9)
        else:
            ax.set_yticklabels([])
    ax = fig.add_subplot(grid[1, :])
    angles = np.linspace(0, period, 1441)
    ax.plot(angles, [law(a) * 1e3 for a in angles], color=LINE, lw=2, zorder=3)
    for e in epochs:
        if e.get("closed_seals"):
            ax.axvspan(e["start"], e["end"], color="#ffedd5", lw=0, zorder=0)
            ax.text((e["start"] + e["end"]) / 2, config["lift_max"] * 1e3 * 0.55, "closed",
                    color="#9a3412", fontsize=10, ha="center")
    for e in index["events"]:
        ax.axvline(e["theta"], color=EVENT, lw=0.8, zorder=1)
    for theta in how["angles"]:
        ax.plot([theta], [law(theta) * 1e3], "o", color=INK, ms=5, zorder=4)
    ax.set_xlim(0, period)
    ax.set_ylim(0, None)
    ax.set_xticks(np.arange(0, period + 1, 90))
    ax.set_xlabel("crank angle, degrees (grey lines: the mesh changes; dots: the angles above)",
                  color=MUTED, fontsize=9)
    ax.set_title("lift of the valve, mm", fontsize=10, color=INK, loc="left")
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
        if (INPUTS / name).exists():
            shutil.copytree(INPUTS / name, folder)
        else:
            folder.mkdir(parents=True)
        for name_in_repo in spec.get("files", []):
            shutil.copy(REPO / name_in_repo, folder / Path(name_in_repo).name)
        commands = [[part.replace("{repo}", str(REPO)) for part in c] for c in spec.get("commands", [])]
        for config, out in spec.get("builds", []):
            commands += [["motion", "build", config, out], ["motion", "check", out]]
        results = {}
        for command in commands:
            run = subprocess.run([kofl, *command], cwd=folder, capture_output=True, text=True)
            if run.returncode != 0:
                raise SystemExit(f"kofl {' '.join(command)} failed in {folder}:\n{run.stderr}")
            results[" ".join(command).replace(str(REPO) + "/", "")] = json.loads(run.stdout)
        (folder / "results.json").write_text(json.dumps(results, indent=1) + "\n")
        if "plan" in spec:
            figure = draw_plan(name, spec, folder)
        elif "regions" in spec:
            figure = draw_regions(name, spec, folder)
        elif "weights" in spec:
            figure = draw_weights(name, spec, folder)
        elif "handover" in spec:
            figure = draw_handover(name, spec, folder)
        else:
            figure = draw(name, spec, folder / spec["draw"])
        print(f"{name}: {figure}")


if __name__ == "__main__":
    main()
