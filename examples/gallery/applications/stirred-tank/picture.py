"""Pictures of a rotor/stator mesh of `kofl mesh` (gallery: Rotor and stator
zones): the cells cut by a plane through the axis and by the impeller plane,
coloured by zone, with the walls of the impeller, the shaft and the baffles.

    pip install pyvista h5py
    python3 picture.py out/tank-flat/foehncraft.vtkhdf zones.png --z 0.0833

Reads the blocked VTKHDF hand-off (docs/foehncraft.md, Blocked VTKHDF) with
VTK's own reader, drops the ghost cells of each block, and renders off
screen. The tank geometry is that of Lugo-Hinojosa et al. 2025
(doi:10.1016/j.cep.2025.110466, CC BY 4.0).
"""
import argparse

import pyvista as pv
import vtk

pv.OFF_SCREEN = True

ZONE_COLOURS = ["#9ecae1", "#fd8d3c"]  # stator, rotor


def blocks(path):
    r = vtk.vtkHDFReader()
    r.SetFileName(path)
    r.Update()
    pdc = r.GetOutputDataObject(0)
    out = {}
    for i in range(pdc.GetNumberOfPartitionedDataSets()):
        name = pdc.GetMetaData(i).Get(vtk.vtkCompositeDataSet.NAME())
        pds = pdc.GetPartitionedDataSet(i)
        parts = []
        for k in range(pds.GetNumberOfPartitions()):
            g = pv.wrap(pds.GetPartition(k))
            if g is None or g.n_cells == 0:
                continue
            if "vtkGhostType" in g.cell_data:
                g = g.extract_cells(g.cell_data["vtkGhostType"] == 0)
            parts.append(g)
        if parts:
            out[name] = parts[0].merge(parts[1:]) if len(parts) > 1 else parts[0]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("mesh")
    ap.add_argument("out")
    ap.add_argument("--z", type=float, default=0.0833, help="height of the horizontal cut (m)")
    a = ap.parse_args()
    b = blocks(a.mesh)
    cells = b["internal"]
    walls = [b[n] for n in ("impeller_wall", "shaft_wall", "shaft_upper_wall", "baffles_wall") if n in b]
    p = pv.Plotter(off_screen=True, shape=(1, 2), window_size=(1800, 900), border=False)
    cmap = pv.LookupTable(ZONE_COLOURS)
    cmap.scalar_range = (0, 1)

    # left: the cells behind the plane y = 0, the plane cut open
    p.subplot(0, 0)
    side = cells.clip(normal=(0, -1, 0), origin=(0, 0, 0), crinkle=True)
    p.add_mesh(side, scalars="zone", cmap=ZONE_COLOURS, show_edges=True, edge_color="#404040",
               line_width=0.3, show_scalar_bar=False, lighting=False)
    for w in walls:
        cut = w.clip(normal=(0, -1, 0), origin=(0, 0, 0))
        if cut.n_cells:
            p.add_mesh(cut, color="#636363")
    p.view_vector((0, -1, 0), viewup=(0, 0, 1))
    p.enable_parallel_projection()
    p.camera.zoom(1.35)
    p.add_text("cut through the axis", font_size=12, color="black")

    # right: the cells below the impeller plane, seen from above
    p.subplot(0, 1)
    below = cells.clip(normal=(0, 0, 1), origin=(0, 0, a.z), crinkle=True)
    p.add_mesh(below, scalars="zone", cmap=ZONE_COLOURS, show_edges=True, edge_color="#404040",
               line_width=0.3, show_scalar_bar=False, lighting=False)
    for w in walls:
        cut = w.clip(normal=(0, 0, 1), origin=(0, 0, a.z))
        if cut.n_cells:
            p.add_mesh(cut, color="#636363")
    p.view_vector((0, 0, 1), viewup=(0, 1, 0))
    p.enable_parallel_projection()
    p.camera.zoom(1.3)
    p.add_text("cut at the impeller (z = %.3f m)" % a.z, font_size=12, color="black")
    # the legend as coloured words: pyvista's legend box cuts its labels at this size
    p.add_text("stator zone", position=(700, 60), font_size=14, color="#3182bd")
    p.add_text("rotor zone", position=(700, 25), font_size=14, color="#e6550d")
    p.set_background("white")
    p.screenshot(a.out)
    print(f"{a.out}: {cells.n_cells} cells")


if __name__ == "__main__":
    main()
