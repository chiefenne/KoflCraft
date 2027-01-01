# Quick start: understand and change a mesh

**Do the [FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md) first.**
It takes a pipe junction from its STL to a picture of the flow, with all three
programs, and it makes the mesh this page is about. It also tells you what to
install and which files to download.

Here you look at that mesh more closely. You learn what each setting does, how
thick the layers at the wall must be, how to give every opening its own
layers, and how to see whether a mesh is good. That takes about 20 minutes.

![A cut through the pipe on the coarse and the finer mesh: thin layers along the wall, polyhedral cells inside](figures/quickstart/cut.jpg)

| Step | What you learn |
|---|---|
| [1](#1-look-at-the-mesh) | what a mesh of KoflCraft looks like |
| [2](#2-the-settings-one-by-one) | the settings: unit, cell size, accuracy |
| [3](#3-the-layers-at-the-wall) | how thick the first layer at the wall must be |
| [4](#4-the-layers-at-the-openings) | layers for each inlet and outlet |
| [5](#5-is-the-mesh-good) | how to judge a mesh |
| [6](#6-your-own-cell-size) | a finer mesh, and the estimate before you make it |

The open text is all you need. The lines with a small triangle open more
background. An AI assistant can do the steps too:
[With an AI assistant](#with-an-ai-assistant).

**Versions.** Numbers and pictures were made with KoflCraft 1.2.0 and
MurmelCraft 1.1.0, the versions of the FoehnCraft quick start. With these you
get the same. `kofl info` shows yours. The round-off of another computer can
change the number of cells a little; about one per cent is normal.

## 1. Look at the mesh

You need the folder `t-junction` with the mesh `mesh_coarse`. If it is not
there, make it:

```sh
cd ~/t-junction
kofl mesh t_junction.stl mesh_coarse --patches patches_ready.json --settings mesh_coarse.json
```

In MurmelCraft choose **File ▸ Open…** and pick `views/mesh-layers.murmel`. Or
open `mesh_coarse/foehncraft.vtkhdf`, click **Right** on the view cube and zoom
in to the branch.

![The mesh in MurmelCraft, close to the branch: two flat layers follow the wall around the rounded edge, polyhedra fill the inside](figures/quickstart/mesh-window.jpg)

**What you should see.** Three kinds of places:

- **Inside:** cells with many sides (polyhedra). They fill any shape and need
  no order.
- **Along the wall:** two thin flat layers that follow the wall, also around
  the rounded edge of the branch.
- **At the inlets and the outlet** (zoom out to see them): cells in rows, which
  the water crosses at a right angle.

<details markdown="1">
<summary><b>What is in the folder mesh_coarse?</b></summary>

| File | What it is |
|---|---|
| `foehncraft.vtkhdf` | the mesh, for FoehnCraft and MurmelCraft |
| `foehncraft.report.toml` | a short report with the settings of the mesh |
| `mesh-evidence.json` | the checks of the mesh |
| `report.json` | sizes, layers, and how well the mesh fits the STL |
| `settings.json` | your settings with every other choice written out |

</details>

## 2. The settings, one by one

Open `mesh_coarse.json` in an editor. This is the whole file:

```json
{
  "format": "koflcraft.mesh-settings",
  "format_version": 3,
  "units": "mm",
  "size": { "min": 2.0, "max": 5.0 },
  "layers": { "count": 2, "first_height": 1.2, "growth": 1.2 },
  "advanced": { "tolerance": 0.1, "max_wall_deviation": 0.15, "max_relative_geometry_error": 0.006 }
}
```

| Setting | What it does |
|---|---|
| `units` | an STL holds numbers without a unit, so you say what they are. The finished mesh is always in metres, the unit of the solver |
| `size` | the cells are between 2 and 5 mm: small ones at the rounded edge of the branch, large ones in the pipe |
| `layers` | two flat layers along the wall, the first 1.2 mm thick, the second 1.2 times that ([step 3](#3-the-layers-at-the-wall)) |
| `advanced` | how far the mesh may be from the STL |

Everything you leave out gets a default. `mesh_coarse/settings.json` shows all
of them.

<details markdown="1">
<summary><b>How does it choose between 2 and 5 mm?</b></summary>

Where the surface is strongly curved, KoflCraft makes the cells small enough to
follow it, but never smaller than `min`. Away from there they grow, up to
`max`. So `min` decides how well a small radius is followed, and `max`
decides most of the number of cells.
[Where the sizes come from](mesh.md#where-the-sizes-come-from).

</details>

<details markdown="1">
<summary><b>How well does the mesh fit the pipe?</b></summary>

A coarse mesh cuts the round pipe into flat pieces, so its volume is a little
too small. `report.json` holds both numbers: the STL has 621 487 mm³, the
mesh 619 623 mm³. That is 0.3 % less.

- `tolerance`: the surface of the mesh may be this far from the STL, in mm
- `max_wall_deviation`: farther than this is an error, and no mesh is written
- `max_relative_geometry_error`: the same for areas and volume, here 0.6 %

</details>

## 3. The layers at the wall

At the wall the water stands still. A few millimetres further in it has almost
its full speed. This change is steep, so the cells there must be thin in the
direction away from the wall. They may be long in the direction of the flow,
where little changes.

**How thick should the first layer be?** That depends on how the solver treats
the wall. This case uses a **wall function**: a formula bridges the steep part
inside the first cell. The formula wants y⁺ of about 30 or more. With
1.2 mm the average in this pipe is 31.

A thinner first layer would not be better here, but worse: between about 5 and
30 the formula is least accurate.

<details markdown="1">
<summary><b>Work out the thickness for a pipe of your own</b></summary>

y⁺ = u_τ y / ν, where y is the distance from the wall to the middle of the
first cell, so half the thickness of the layer. The friction velocity u_τ
follows from the speed and the Reynolds number:

1. Behind the branch the water has a mean speed of U = 0.75 m/s. With
    D = 0.05 m and ν = 0.8 × 10⁻⁶ m²/s, Re = U D / ν = 47 000.
2. The friction coefficient of a smooth pipe (Blasius) is
    c_f = 0.079 / Re^0.25 = 0.0054.
3. u_τ = U √(c_f / 2) = 0.039 m/s.
4. For y⁺ = 30: y = 30 ν / u_τ = 0.62 mm, so the layer is 1.2 mm thick.

It is an estimate. The solver writes the real y⁺ into the result, and the
[FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md#a-check-of-the-mesh-at-the-wall)
shows how to look at it.

If you want no wall function, aim for y⁺ of about 1. Here that is a first
layer of 0.04 mm, and you need many layers (`count` of 10 to 20) until they
are as thick as the cells inside.

</details>

<details markdown="1">
<summary><b>What does growth do?</b></summary>

Each layer is `growth` times as thick as the one before, here 1.2 mm and then
1.44 mm. Values between 1.1 and 1.3 are usual. With more, neighbouring cells
differ so much that the solver loses accuracy.

</details>

## 4. The layers at the openings

The settings file does not mention the openings. Still every polyhedron at an
inlet or outlet goes on as three layer cells across the pipe. They are the
default, because the flow enters and leaves more smoothly through cells in
rows.

You can change that for one opening. Copy `mesh_coarse.json` to
`my_openings.json` and replace its `"layers"` line with this one. It gives the
outlet five layers that grow faster, and the hot inlet none:

```json
 "layers": {"count": 2, "first_height": 1.2, "growth": 1.2,
   "openings": {"patches": {"outlet": {"count": 5, "growth": 1.3}, "inlet_hot": {"count": 0}}}},
```

```sh
kofl mesh t_junction.stl my_openings --patches patches_ready.json --settings my_openings.json
```

**What you should see.** The summary in the terminal says what each opening
got:

```
  Layers at the openings, from the polyhedra outwards
    inlet_cold  3 layers, 4.461 to 6.424 mm, together 16.24 mm
    outlet      5 layers, 4.466 to 12.76 mm, together 40.39 mm, as set
```

`inlet_hot` is not in the list, because it has no layers now.

<details markdown="1">
<summary><b>More about these settings</b></summary>

`count`, `growth` and `first_height` can be set for one opening under
`patches`, or for all of them directly under `openings`. `"count": 0` turns
the layers off. Without `first_height` the first layer is as long as the
polyhedra beside it.
[All about the layers at the openings](mesh.md#layers-at-the-openings).

</details>

## 5. Is the mesh good?

Look at three places in `mesh_coarse/mesh-evidence.json`:

| Entry | Here | What it should be |
|---|---|---|
| `cells` | 21 966 | what your computer can handle |
| `inverted_faces`, `tangled_cells` | 0 and 0 | always 0 |
| `patches` | five, with their roles | every opening is there and has the right role |

An **inverted face** points the wrong way, and a **tangled cell** runs into
itself. A solver cannot compute on either. KoflCraft checks every face and cell
before it writes the mesh.

Then look at the places where a mesh usually gets bad: sharp or rounded edges,
narrow gaps, and where two parts meet. Here that is the rounded edge between
branch and pipe. The layers must follow it without a break.

<details markdown="1">
<summary><b>How many cells do I need?</b></summary>

No check of the mesh can answer that. It depends on the flow. Compute the same
case on a second, finer mesh and compare what you want to know. The
[FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md#8-the-finer-mesh)
does this: the pressure drop hardly changes, the temperature near the branch
does.

</details>

<details markdown="1">
<summary><b>What the solver says about the mesh</b></summary>

FoehnCraft checks the mesh again with its own rules. This one has 2 skewed
faces among 137 847, where the branch meets the pipe. A face is skewed when
the line between its two cells does not go through its middle. FoehnCraft finds
them and uses a more robust scheme there.

</details>

## 6. Your own cell size

The FoehnCraft quick start uses a finer mesh, `mesh_fine`. This is what is
different in its settings:

| | Coarse | Finer |
|---|---|---|
| `size` | 2 to 5 mm | 1.2 to 2.5 mm |
| `tolerance` and the two limits | 0.1 mm, 0.15 mm, 0.6 % | half of that |
| `layers` | 2, first 1.2 mm | the same |
| Cells | 21 966 | 70 838 |
| Time | 25 s | about 1 min |

The cells inside are half as large. The layers at the wall stay as they are,
because the wall function needs their thickness. That way only one thing
changes, and you can compare the two results.

**Try something.** Copy `mesh_coarse.json` to `my_mesh.json` and change
`size.max` to 4. Before you make the mesh, ask for the estimate:

```sh
kofl --check mesh t_junction.stl my_mesh --patches patches_ready.json --settings my_mesh.json
```

It says about how many cells you get and how much memory that needs, without
making the mesh. The count is rough: for the coarse mesh it says 21 202, and
the mesh has 21 966. Without `--check` the same command makes the mesh.

<details markdown="1">
<summary><b>Half the size, eight times the cells?</b></summary>

In a full block, yes: twice as many cells in each of the three directions.
Here it is only 3.2 times, because the layers at the wall did not change in
thickness and the smallest cells went from 2 to 1.2 mm, not to 1 mm.

</details>

## Where to go next

- [All settings of `kofl mesh`](mesh.md)
- [Which mesher suits which geometry](meshing-guide.md)
- **Hexahedra in blocks** for this junction: [recipe 293](recipes/block.md#tee-proposed).
  The [second part of the FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart-refine.md)
  computes on that mesh and on meshes with small cells only where they matter,
  and compares them.
- [The MurmelCraft quick start](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md):
  look closer at the result

<a id="part-b-with-an-ai-assistant"></a>

## With an AI assistant

The [FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md#part-b-with-an-ai-assistant)
shows how to connect an assistant to all three programs, and a whole chat from
the STL to the picture. These prompts are for the topics of this page:

> *"Make a second mesh with half the cell size inside the pipe. Keep the wall
> layers as they are. First tell me how many cells it will have."*

Ask it which values it changed. The wall layers must be the same as before.

> *"The flow is 0.75 m/s in a pipe of 50 mm, water at 30 °C. How thick must the
> first layer be for wall functions? Does mesh_coarse.json fit?"*

Compare the answer with [step 3](#3-the-layers-at-the-wall).

> *"Give the outlet five layers that grow by 1.3 and the hot inlet none. Make
> the mesh and tell me what each opening got."*

<details markdown="1">
<summary><b>The recorded calls for the coarse mesh</b></summary>

From the [journal](../examples/agent/quickstart/journal.jsonl), with the
numbers of KoflCraft 1.2.0:

| # | Call | What came back |
|---|---|---|
| 1 | `mesh.estimate` | about 21 200 cells, 87 MB of memory, 43 MB of files |
| 2 | `mesh.build` | the mesh in 25 s, and its report |

</details>

## If something goes wrong

| What you see | What to do |
|---|---|
| `command not found: kofl` | Open a new terminal, or use the full path of the program. See [install.md](install.md). |
| macOS or Windows warns about an unknown program | [README](../README.md#install) shows how to allow it. |
| `MESH001` … differs from the STL … in volume | The mesh is too coarse for the round pipe. Use smaller cells, or the settings file `mesh_coarse.json`. |
| `MESH006` … patch area differs | The wanted accuracy does not fit the size of the triangles of the STL. Use a larger `tolerance`. |
| `PATCH001` … has no role | Give it one in MurmelCraft and save again, or use `patches_ready.json`. |
| Your own patch names are not in the mesh | A file `t_junction.patches.json` or `patches.json` beside the geometry is used first. Move it away. |
| `IO005` The output folder … exists already | Choose another name, or add `--overwrite` to replace the old mesh. |
| `IN001` … settings format_version 3: this build reads 1 to 2 | Your KoflCraft is older than 1.2.0. Update it with Kraxn, or as in the [README](../README.md#install). |
| Not enough memory, or it takes very long | The cells are too small. Halving `size` gives up to eight times the cells. Ask `kofl --check mesh …` first. |
| The mesh is 1000 times too small or too large | The unit is wrong. These settings files say `"units": "mm"`, so the mesh is in metres and the case file needs no `scale`. A `t_junction.toml` with `scale = 0.001` is an older copy: download the input files again. See [units](mesh.md#units). |

Is it something else? Open an
[issue](https://github.com/chiefenne/KoflCraft/issues) with the message, your
settings file and your system.
