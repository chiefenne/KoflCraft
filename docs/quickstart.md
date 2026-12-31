# Quick start: a mesh for a pipe junction

You turn the surface of a pipe junction into a mesh for a flow computation.
The first mesh takes about 25 seconds. Then you make a finer one.

![A cut through the pipe on the coarse and the finer mesh: thin layers along the wall, polyhedral cells inside](figures/quickstart/cut.jpg)

This page is the second step of a chain of three programs. You can also start
here, because the result of the first step is in the download.

| Step | Program | What happens | Page |
|---|---|---|---|
| 1 | MurmelCraft | names the openings and walls of the STL | [MurmelCraft quick start](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md) |
| 2 | **KoflCraft** | fills the pipe with cells | this page |
| 3 | FoehnCraft | computes flow and temperature | [FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md) |
| 4 | MurmelCraft | shows the result | [MurmelCraft quick start](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md#3-look-at-the-result) |

[Part A](#part-a-by-hand) does it by hand, [Part B](#part-b-with-an-ai-assistant)
with an AI assistant. If a step does not work, look at
[If something goes wrong](#if-something-goes-wrong).

## Before you start

Install KoflCraft with the installer
[Kraxn](https://github.com/chiefenne/MurmelCraft/blob/main/docs/kraxn.md), or
as described in the [README](../README.md#install). You need KoflCraft 1.2.0
or newer (`kofl info` shows the version). Then get the input files:

```sh
mkdir -p ~/t-junction && cd ~/t-junction
base=https://raw.githubusercontent.com/chiefenne/Foehncraft/main/examples/quickstart
for f in t_junction.stl patches_ready.json mesh_coarse.json mesh_fine.json t_junction.toml; do
  curl -fLO $base/$f
done
```

The geometry is one half of a T-junction. The main pipe has a diameter of
50 mm, the branch 28 mm. The other half is the mirror image and is not
meshed.

# Part A: by hand

## 1. Look at the settings

`mesh_coarse.json` says how the mesh should look. An STL holds numbers without
a unit, so the file names it: `"units": "mm"`. The finished mesh is in metres,
the unit of the solver.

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
| `size` | the cells are between 2 and 5 mm; small ones at the rounded edge of the branch, large ones in the pipe |
| `layers` | two flat layers of cells along the wall, the first 1.2 mm thick, the second 1.2 times that |
| `advanced` | how far the mesh may be from the STL: a coarse mesh cuts the round pipe into flat pieces, so its volume is a little too small |

**Why 1.2 mm?** The solver uses wall functions here: a formula bridges the
thin layer at the wall, where the speed drops to zero. The formula wants the
first cell to be thick enough, y⁺ of about 30 or more. With 1.2 mm the
average in this pipe is 31. A thinner first layer would not be better, but
worse: between about 5 and 30 the formula is least accurate.

## 2. Make the mesh

If you named the patches in MurmelCraft and saved `t_junction.vtkhdf`:

```sh
cd ~/t-junction
kofl mesh t_junction.vtkhdf mesh_coarse --settings mesh_coarse.json
```

If you start here, take the STL and the names from the download:

```sh
kofl mesh t_junction.stl mesh_coarse --patches patches_ready.json --settings mesh_coarse.json
```

Both give the same cells. (The numbers on this page are from the day it was
written; another version of KoflCraft makes a few percent more or fewer.)
KoflCraft prints a short summary and writes the
folder `mesh_coarse`:

| File | What it is |
|---|---|
| `foehncraft.vtkhdf` | the mesh, for FoehnCraft and MurmelCraft |
| `mesh-evidence.json` | the checks of the mesh |
| `report.json` | sizes, layers, and how well the mesh fits the STL |
| `settings.json` | your settings with every other choice written out |

If the folder exists already, KoflCraft says so at once and does nothing. To
make the mesh again, choose another name, or add `--overwrite` to replace the
old mesh.

## 3. Is the mesh good?

Look at three places in `mesh-evidence.json`:

| Entry | Coarse mesh | What it should be |
|---|---|---|
| `cells` | 21 966 | what your computer can handle |
| `inverted_faces`, `tangled_cells` | 0 and 0 | always 0 |
| `patches` | five, with their roles | every opening is there and has the right role |

Then look at it. In MurmelCraft open `mesh_coarse/foehncraft.vtkhdf` and
click **Right** on the view cube:

![The mesh in MurmelCraft, seen on the mirror plane](figures/quickstart/mesh-window.png)

You see polyhedral cells inside and flat layers along the wall. At the inlets
and the outlet every polyhedron goes on as three layer cells across the pipe.
The first is as long as the polyhedra, and they grow by 1.2 towards the
opening. The settings file does not mention them: they are the default, and
[mesh.md](mesh.md#layers-at-the-openings) shows how to change them.

The solver reports a few more things about the mesh. This one has 2 skewed
faces among 137 847, where the branch meets the pipe. FoehnCraft finds them
and uses a more robust scheme.

**Layers for each opening.** Without any setting, every inlet and outlet gets
three layers. You can change that for one opening. Copy `mesh_coarse.json` to
`my_openings.json` and replace its `"layers"` line with this one, which gives the
outlet five layers that grow faster and the hot inlet none:

```json
 "layers": {"count": 2, "first_height": 1.2, "growth": 1.2,
   "openings": {"patches": {"outlet": {"count": 5, "growth": 1.3}, "inlet_hot": {"count": 0}}}},
```

```sh
kofl mesh t_junction.stl my_openings --patches patches_ready.json --settings my_openings.json
```

The summary shows what each opening got:

```
  Layers at the openings, from the polyhedra outwards
    inlet_cold  3 layers, 4.461 to 6.424 mm, together 16.24 mm
    outlet      5 layers, 4.466 to 12.76 mm, together 40.39 mm, as set
```

`count`, `growth` and `first_height` can be set for one opening under
`patches`, or for all of them directly under `openings`. `"count": 0` turns
the layers off.
[All about the layers at the openings](mesh.md#layers-at-the-openings).

**The mesh is ready.** Go on with the
[FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md).

## 4. The finer mesh

```sh
kofl mesh t_junction.vtkhdf mesh_fine --settings mesh_fine.json
```

(or with `t_junction.stl` and `--patches patches_ready.json`)

| | Coarse | Finer |
|---|---|---|
| `size` | 2 to 5 mm | 1.2 to 2.5 mm |
| `layers` | 2, first 1.2 mm | the same |
| Cells | 21 966 | 70 838 |
| Time | 25 s | about 1 min |

The cells inside are half as large. The layers at the wall stay as they are,
because the wall functions need their thickness. That way only one thing
changes, and you can compare the two results.

**Try something.** Copy `mesh_coarse.json`, change `size.max` to 4 and make
the mesh into a new folder. Before you do, ask for the estimate:

```sh
kofl --check mesh t_junction.vtkhdf my_mesh --settings my_mesh.json
```

It says about how many cells you get, without making the mesh. The count is
rough: for the coarse mesh it says 21 202, and the mesh has 21 966.

All settings are in [mesh.md](mesh.md), and the
[meshing guide](meshing-guide.md) says which mesher suits which geometry.

**Hexahedra instead?** KoflCraft can also propose blocks for this junction:
[recipe 293](recipes/block.md#tee-proposed). The
[FoehnCraft quick start](https://github.com/chiefenne/Foehncraft/blob/main/docs/quickstart.md#6-a-mesh-of-blocks)
runs that mesh and two meshes with local refinement, and compares them.

# Part B: with an AI assistant

An AI assistant can choose the settings, make the mesh and check it. It uses
the same functions as the commands above.

## 1. Connect it once

This is the entry for Claude Code. Other assistants are in the
[README](../README.md#connect-an-ai-assistant-claude-chatgpt-others).

```sh
claude mcp add --scope user koflcraft -- /full/path/to/kofl mcp --read-root ~/t-junction --write-root ~/t-junction
claude mcp list
```

The assistant may read and write only in `~/t-junction`.

## 2. Ask for the mesh

Start the assistant in `~/t-junction` and write:

> *"Mesh t_junction.vtkhdf into mesh_coarse with the settings in
> mesh_coarse.json. First tell me how many cells it will have. Afterwards
> tell me whether the mesh is good."*

(If you did not name the patches yourself: *"Mesh t_junction.stl with the
patches in patches_ready.json …"*)

These are the calls of the recorded chat
([journal](../examples/agent/quickstart/journal.jsonl)), with the numbers of
KoflCraft 1.2.0:

| # | Call | What came back |
|---|---|---|
| 1 | `mesh.estimate` | about 21 200 cells, 87 MB of memory, 43 MB of files |
| 2 | `mesh.build` | the mesh in 25 s, and its report |

A good answer from the report: *"The mesh has 21 966 cells. No face is
inverted. The two wall layers have the thickness you asked for (1.2 and
1.44 mm). The mesh is ready for FoehnCraft."*

**Check it yourself.** The number of cells is in
`mesh_coarse/mesh-evidence.json`. Open the mesh in MurmelCraft and look at
the place where the branch meets the pipe.

## 3. Ask for a finer one

> *"Make a second mesh with half the cell size inside the pipe. Keep the wall
> layers as they are. Put it into mesh_fine."*

The assistant writes the settings itself or takes `mesh_fine.json`. Ask it
which values it changed. The wall layers must be the same as before.

# If something goes wrong

| What you see | What to do |
|---|---|
| `command not found: kofl` | Open a new terminal, or use the full path of the program. See [install.md](install.md). |
| macOS or Windows warns about an unknown program | [README](../README.md#install) shows how to allow it. |
| `MESH001` … differs from the STL … in volume | The mesh is too coarse for the round pipe. KoflCraft 1.1.0 and older say so when you mesh this junction without the settings file. Update, or use `mesh_coarse.json`. |
| `MESH006` … patch area differs | The wanted accuracy does not fit the size of the triangles of the STL. Use a larger `tolerance`. |
| `PATCH001` … has no role | Give it one in MurmelCraft and save again, or use `patches_ready.json`. |
| Your own patch names are not in the mesh | A file `t_junction.patches.json` or `patches.json` beside the geometry is used first. Move it away. |
| `IO005` The output folder … exists already | Choose another name, or add `--overwrite` to replace the old mesh. KoflCraft 1.1 and older say `IO003` … File exists, and only after the whole mesh is computed: delete the folder first. |
| `IN001` … settings format_version 3: this build reads 1 to 2 | Your KoflCraft is older than 1.2.0. Update it as in the next row. |
| Not enough memory, or it takes very long | The cells are too small. Halving `size` gives up to eight times the cells. Ask `kofl --check mesh …` first. |
| `IN002` … unknown field `units` | Your KoflCraft is older than 1.1.0. Update it (with Kraxn, or `git pull` and `cargo install --locked --path crates/mesh-cli`) and check with `kofl info`. Do not delete the line: the mesh would be 1 000 times too large for the case. |
| The mesh is 1000 times too small or too large | The unit is wrong. These settings files say `"units": "mm"`, so the mesh is in metres and the case file needs no `scale`. A `t_junction.toml` with `scale = 0.001` is an older copy: download the input files again. See [units](mesh.md#units). |

Is it something else? Open an
[issue](https://github.com/chiefenne/KoflCraft/issues) with the message, your
settings file and your system.
