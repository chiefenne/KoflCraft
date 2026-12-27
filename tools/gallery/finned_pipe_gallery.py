"""Draw the figures of gallery 242 (the finned pipe) from a solved case.

    python3 tools/gallery/finned_pipe_gallery.py <fields.vtkhdf> [<folder for single pictures>]

<fields.vtkhdf> is FoehnCraft's result of examples/gallery/block/finned-pipe
(recipe 242); its cells carry the zone and the temperature. Writes the mesh
and the temperature, each whole and zoomed, side by side into
docs/figures/gallery/, and with a folder also every picture on its own in
full size. Needs h5py, numpy, matplotlib and pyvista (on a machine without a
display also libosmesa6).
"""

import sys
from pathlib import Path

import h5py
import matplotlib
import numpy as np
import pyvista as pv

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from PIL import Image  # noqa: E402

FIGURES = Path(__file__).resolve().parents[2] / "docs" / "figures" / "gallery"
SIZE = (2400, 1500)
ZONE_COLORS = {"air": "#dbe8f3", "metal": "#d08a45", "water": "#3f7fc4"}
# ParaView's "Rainbow Desaturated", the family's default map
RAINBOW = LinearSegmentedColormap.from_list("rainbow_desaturated", [
    (0.0, (0.278431, 0.278431, 0.858824)), (0.143, (0.0, 0.0, 0.360784)),
    (0.285, (0.0, 1.0, 1.0)), (0.429, (0.0, 0.501961, 0.0)),
    (0.571, (1.0, 1.0, 0.0)), (0.714, (1.0, 0.380392, 0.0)),
    (0.857, (0.419608, 0.0, 0.0)), (1.0, (0.878431, 0.301961, 0.301961))])
# view centre (mm) and half height (mm)
WHOLE, ZOOM = ((40, 0), 81), ((2, 0), 34)


def zones(path):
    """The hexahedra of each zone in mm, with the temperature in °C."""
    g = h5py.File(path)["VTKHDF/internal"]
    # a large mesh is stored in partitions, each with corner numbers of its
    # own and copies of its neighbours' cells (ghosts), which are left out
    first = np.concatenate([[0], np.cumsum(g["NumberOfPoints"][:])[:-1]])
    count = g["NumberOfCells"][:]
    cells = g["Connectivity"][:].reshape(-1, 8) + np.repeat(first, count)[:, None]
    own = (g["CellData/vtkGhostType"][:] & 1) == 0
    # and the points they share stand in the file once per partition
    _, kept, number = np.unique(g["PointData/GlobalPointIds"][:], return_index=True, return_inverse=True)
    cells = number[cells[own]]
    size = np.full((len(cells), 1), 8)
    grid = pv.UnstructuredGrid(np.hstack([size, cells]).ravel(), g["Types"][:][own], g["Points"][:][kept] * 1e3)
    grid["T"] = g["CellData/temperature"][:][own] - 273.15
    zone = g["CellData/zone"][:][own]
    volume = grid.compute_cell_sizes(length=False, area=False)["Volume"]
    # the water has the smallest volume, then the metal, then the air
    order = sorted(np.unique(zone), key=lambda k: volume[zone == k].sum())
    return {name: grid.extract_cells(np.where(zone == k)[0])
            for name, k in zip(("water", "metal", "air"), order, strict=True)}


def picture(view, draw):
    """One picture of the section, seen along the pipe."""
    (x, y), half = view
    p = pv.Plotter(window_size=SIZE, off_screen=True)
    p.set_background("white")
    draw(p)
    p.enable_parallel_projection()
    p.camera.focal_point, p.camera.position, p.camera.up = (x, y, 0), (x, y, 500), (0, 1, 0)
    p.camera.parallel_scale = half
    p.renderer.ResetCameraClippingRange()
    p.render()
    return p.screenshot(return_img=True)


def with_scale(image, limits, title):
    """The picture with its colour scale beside it."""
    fig = plt.figure(figsize=(13.4, 7.5), dpi=200)
    ax = fig.add_axes([0, 0, 12 / 13.4, 1])
    ax.imshow(image)
    ax.axis("off")
    bar = fig.add_axes([12.2 / 13.4, 0.15, 0.25 / 13.4, 0.7])
    fig.colorbar(ScalarMappable(Normalize(*limits), RAINBOW), cax=bar).ax.tick_params(labelsize=14)
    bar.set_title(title, fontsize=14, pad=14)
    fig.canvas.draw()
    out = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()
    plt.close(fig)
    return out


def sheet(images, name):
    """Side by side, each 800 pixels wide."""
    small = [Image.fromarray(i).resize((800, round(i.shape[0] * 800 / i.shape[1])), Image.LANCZOS) for i in images]
    out = Image.new("RGB", (800 * len(small), max(i.height for i in small)), "white")
    for k, i in enumerate(small):
        out.paste(i, (800 * k, 0))
    out.save(FIGURES / name, quality=88)


def main():
    parts = zones(sys.argv[1])
    middle = 0.4 * parts["air"].bounds[5]
    # the mesh: cells cut by a plane, so every line is a grid line
    cut = {n: s.slice("z", origin=(0, 0, middle)) for n, s in parts.items()}
    smooth = {n: s.cell_data_to_point_data().slice("z", origin=(0, 0, middle)) for n, s in parts.items()}
    outline = cut["metal"].extract_feature_edges(
        boundary_edges=True, feature_edges=False, manifold_edges=False, non_manifold_edges=False)

    def mesh(p):
        for n, s in cut.items():
            p.add_mesh(s, color=ZONE_COLORS[n], show_edges=True, edge_color="#26323c", line_width=1, lighting=False)

    def temperature(names, limits):
        def draw(p):
            for n, s in smooth.items():
                if n in names:
                    p.add_mesh(s, scalars="T", cmap=RAINBOW, clim=limits, lighting=False, show_scalar_bar=False)
                else:
                    p.add_mesh(s, color="#e9edf1", lighting=False)
            p.add_mesh(outline, color="black", line_width=2.5)
        return draw

    t = parts["metal"]["T"]
    metal = (np.floor(t.min() * 10) / 10, np.ceil(t.max() * 10) / 10)
    every = (20.0, 60.0)
    shots = {
        "mesh-whole": picture(WHOLE, mesh),
        "mesh-zoom": picture(ZOOM, mesh),
        "temperature-whole": with_scale(picture(WHOLE, temperature(parts, every)), every, "T (°C)"),
        "temperature-zoom": with_scale(picture(ZOOM, temperature(parts, every)), every, "T (°C)"),
        "temperature-metal": with_scale(picture(ZOOM, temperature(("metal",), metal)), metal, "T metal (°C)"),
    }
    FIGURES.mkdir(parents=True, exist_ok=True)
    sheet([shots["mesh-whole"], shots["mesh-zoom"]], "block_finned_pipe.jpg")
    sheet([shots["temperature-zoom"], shots["temperature-metal"]], "block_finned_pipe_temperature.jpg")
    if len(sys.argv) > 2:
        folder = Path(sys.argv[2])
        folder.mkdir(parents=True, exist_ok=True)
        for name, image in shots.items():
            Image.fromarray(image).save(folder / f"{name}.png")
    for name, part in parts.items():
        volume = part.compute_cell_sizes(length=False, area=False)["Volume"]
        mean = (part["T"] * volume).sum() / volume.sum()
        print(f"{name}: {part.n_cells} cells, {part['T'].min():.2f} to {part['T'].max():.2f} °C, mean {mean:.2f} °C")


if __name__ == "__main__":
    main()
