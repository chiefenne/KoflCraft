<p align="center">
  <img src="assets/logo/koflcraft.png" alt="KoflCraft logo: a stag" width="180" height="180">
</p>

<h1 align="center">KoflCraft</h1>

<p align="center">
  An open-source polyhedral mesh generator for CFD and multi-physics simulations, written in Rust. The companion mesher of <a href="https://github.com/chiefenne/Foehncraft">Foehncraft</a>.
</p>

<table>
  <tr>
    <td width="46%"><a href="docs/quickstart.md"><img src="docs/figures/quickstart/cut.jpg" alt="A cut through the pipe on the coarse and the finer mesh: thin layers along the wall, polyhedral cells inside" width="400" height="196"></a></td>
    <td>
      <h3>New here? Start with the quick start</h3>
      <p>You turn the STL of a pipe junction into a mesh for a flow computation, with thin layers along the wall. The first mesh takes about 25 seconds. Then you make a finer one and compute the flow. By hand, or with an AI assistant.</p>
      <p><b><a href="docs/quickstart.md">▶ Open the quick start</a></b></p>
    </td>
  </tr>
</table>

<table>
  <tr>
    <td><a href="docs/applications.md#furnace-7"><img src="assets/readme/hero_furnace_tube.jpg" alt="A cut through the seven-tube furnace next to one tube: prism layers in rings around the tube, Voronoi polyhedra growing larger away from it" width="300" height="300"></a></td>
    <td><a href="docs/gallery/block.md#naca-cgrid"><img src="assets/readme/hero_naca_cgrid.jpg" alt="The block-structured C-grid around a NACA 2412 airfoil, each block in its own colour, the grid lines clustered towards the airfoil surface" width="300" height="300"></a></td>
    <td><a href="docs/gallery/polyhedral.md#manifold"><img src="assets/readme/hero_manifold_bend.jpg" alt="A flat cut through the bend of the Manifold duct coloured by non-orthogonality: dark prism layers along both walls, light polyhedra in the core" width="300" height="300"></a></td>
  </tr>
  <tr>
    <td><a href="docs/gallery/block.md#elbow"><img src="assets/readme/hero_elbow_blocks.jpg" alt="The block-structured 90 degree elbow exploded into its blocks, each block in its own colour, the O-grid core and the wall blocks pulled apart" width="300" height="300"></a></td>
    <td><a href="docs/applications.md#heat-exchanger"><img src="assets/readme/hero_heat_exchanger.jpg" alt="A cut across the shell side of the shell-and-tube heat exchanger: polyhedral cells between the seven tube holes, the nozzle leaving to the side" width="300" height="300"></a></td>
    <td><a href="docs/gallery/block.md#multi-element"><img src="assets/readme/hero_three_element.jpg" alt="The block layout around the three-element airfoil (slat, main element, flap), each block in its own colour" width="300" height="300"></a></td>
  </tr>
</table>

<sub>KoflCraft meshes pictured with <a href="https://github.com/chiefenne/MurmelCraft">MurmelCraft</a>, each linked to its
entry with the commands that made it: prism layers around a furnace tube; a
C-grid around a NACA 2412; the Manifold bend in non-orthogonality; an elbow
exploded into its blocks; the shell side of a heat exchanger; a three-element
airfoil. The earlier Manifold slideshow is on the
[tour page](docs/gallery/readme-tour.md); the pictures are made by
[tools/readme-hero](tools/readme-hero/make_heroes.py).</sub>

<p align="center">
  <b><a href="docs/quickstart.md">Quick start</a></b> ·
  <b><a href="#install">Install</a></b> ·
  <b><a href="docs/gallery.md">Example gallery</a></b> ·
  <b><a href="docs/recipes.md">Recipes</a></b> ·
  <b><a href="docs/applications.md">Application gallery</a></b> ·
  <b><a href="docs/chats.md">Example chats</a></b> ·
  <b><a href="docs/status.md">What works today</a></b> ·
  <b><a href="#documentation">Documentation</a></b>
</p>

---

> **Status: release 1.1.1 (tag `v1.1.1`).** 1.1.1 repairs 1.1.0: pipe
> junctions with size sources, opening layers or a symmetry plane mesh
> where they stopped, the Gmsh file of a mesh from an STL is in metres
> throughout, and the OpenFOAM export is read by OpenFOAM's own `checkMesh`. New in 1.1.0: broken STLs
> healed (`kofl heal`), STL files in millimetres, large STEP assemblies with
> half the memory and every zone held to its CAD volume, contacts on
> spheres, blocks proposed for round T-junctions and wheel passages with
> swept-back vanes, and valves that close in a motion bundle.
> From 1.0 on, every 1.x version reads the files that 1.0.0 reads; meshes
> may still change from one version to the next. Box meshing (M1) is
> verified; most other features are graded *partial* on the
> [status page](docs/status.md): they work on the named test cases, with
> their gaps listed. Every example of the
> [example gallery](docs/gallery.md) and the
> [application gallery](docs/applications.md) carries the exact commands
> that made it. What changed is in
> [CHANGELOG.md](CHANGELOG.md); the milestone plan and every decision are in
> [docs/requirements.md](docs/requirements.md).

[![CI](https://github.com/chiefenne/KoflCraft/actions/workflows/m1.yml/badge.svg)](https://github.com/chiefenne/KoflCraft/actions/workflows/m1.yml)
[![Release](https://img.shields.io/github/v/release/chiefenne/KoflCraft)](https://github.com/chiefenne/KoflCraft/releases)
[![Rust 1.88+](https://img.shields.io/badge/rust-1.88%2B-orange.svg)](#install)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

## From one sentence to a FoehnCraft case

> *"Here is pipe.stl, a round pipe 40 long with radius 5, flow along z.
> Put a baffle across the lower half at z = 24, mesh it with prism layers
> for FoehnCraft and give me the case file."*

One sentence in a chat with an AI assistant connected to KoflCraft's MCP
server (`kofl mcp`). The STL had no names. The assistant split it into a
wall and two openings (`patch.propose`), named them inlet and outlet,
added the baffle as a zero-thickness wall to the mesh settings
(`shell.add`), checked the estimate, built the mesh with `mesh.build`
(`kofl mesh`, sized from the pipe radius) and wrote the FoehnCraft case
skeleton (`bc.skeleton`): **19,097 cells with three prism layers, 0
inverted faces, in 23 s**, and a `case.toml` with only the inlet velocity,
the outlet pressure and the fluid left to fill in.

<p align="center">
  <a href="docs/chats.md#pipe-baffle"><img src="docs/figures/chats/chat_pipe_baffle.jpg" alt="Left: the pipe with its walls hidden: the inlet disc, the outlet disc and the half-disc baffle between them, coloured by patch. Right: a flat cut along the pipe axis coloured by cell type: prism layers along the wall, polyhedra in the core, the baffle as a thin line from the wall to the axis." width="800" height="250"></a>
</p>

<sub>The transcript, with the thing the tools could not do yet (the
baffle in `case.toml`), and more chats (a NACA 2412 C-grid for y+
about 1, the Manifold with hexahedra in its pipes, the seven-tube furnace
over the server's limits with the engineer's approval):
[docs/chats.md](docs/chats.md). Connect your own assistant:
[below](#connect-an-ai-assistant-claude-chatgpt-others).</sub>

## From one sentence to a hex-dominant heat exchanger

> *"Mesh the shell side of the heat exchanger with hexahedra wherever
> possible and the rest with polyhedra. Make 4 mesh boundary layers, and
> make an image with a slice through one opening."*

The same kind of chat, on a real part: the air side of a shell-and-tube
heat exchanger, seven tubes and three baffles, 259,086 triangles. The
assistant found the two nozzles (`patch.detect_ports`), named them, wrote
the mesh settings with four layers and let `mesh.build` plan first: a swept
O-grid in each nozzle, polyhedra in the baffled core. The STL was over the
server's limits, so each build waited for the engineer's approval in the
chat. The result: **227,796 cells, 2,112 hexahedra in the nozzles joined
conformally to the polyhedra, 4 layers, 0 inverted faces, in 96 s**. The
assistant also said where the mesh is weakest: in the polyhedral core
(88.3° non-orthogonality), not at the joins (48.9°).

<p align="center">
  <a href="docs/chats.md#heat-exchanger"><img src="docs/figures/chats/chat_heat_exchanger.jpg" alt="Left: a flat cut through the air side of the heat exchanger at the height of the two nozzles: hexahedra in both nozzles, polyhedra around the tubes and in the baffled core. Right: a slice across the air inlet nozzle: an O-grid of hexahedra with a square block in the middle and four thin layers along the round wall." width="800" height="439"></a>
</p>

<sub>Pictured with [MurmelCraft](https://github.com/chiefenne/MurmelCraft).
The transcript, with the refused build over the limits and a coarser STL
whose join failed (an open gap):
[docs/chats.md](docs/chats.md#heat-exchanger); the journal and settings to
replay it are in
[examples/agent/heat-exchanger-shell](examples/agent/heat-exchanger-shell/).</sub>

## What it is for

KoflCraft makes the volume meshes that a cell-centred finite-volume solver
needs: general polyhedral cells, prism layers at walls, named boundary
patches and several cell zones for conjugate heat transfer. Its first
user is [Foehncraft](https://github.com/chiefenne/Foehncraft), which reads
the meshes directly.

The guiding targets are:

- **Correct before fast.** Every mesh is checked before it is written:
  closed cells, matching interior faces, positive volumes, and conservation
  of the total volume and of every patch area. A failed check is never
  reported as success.
- **Polyhedral and layered.** Clipped Voronoi cells in the core, prism layers
  at walls that end cleanly at inlets and outlets, and conformal joins
  between them.
- **Agent-ready.** One Rust engine behind a command line and an MCP server,
  JSON in and out, every result with its evidence: input digests, algorithm,
  version, timings and validation.
- **Graphics-grade geometry.** Algorithms come first from the computer
  graphics and geometry processing community, above all the work of Keenan
  Crane (CMU), Bruno Lévy (INRIA) and Leif Kobbelt (RWTH Aachen), and are
  benchmarked before they are adopted.
- **Clean room.** Algorithms implemented from published papers and documented
  formats, MIT licensed, no copyleft code.

## What works today

One command, `kofl mesh`, builds every mesh; the settings choose polyhedral
(default), hexahedra in the pipes with polyhedra in the rest (`--mesher
auto`), or a block-structured grid from a block topology. Which tool fits
which geometry, how to call each one and which of them combine (with
combination matrices) is in the
**[meshing tools guide](docs/meshing-guide.md)**.


- **Box meshes (M1, verified).** Clipped Voronoi cells from 16 to 256,000
  sites, clipped by their nearest sites with a completeness test, every
  cell closed, every interior face matched, volume and patch areas
  conserved; repeatable to the bit.
- **STL input and size sources (M2).** STL import and checks, and size
  sources from datum objects (points, planes, boxes, spheres, cylinders,
  cones) and coordinate regions that refine a `kofl mesh` build where you
  say.
- **Boundary patches.** `patch.*` tools on any closed STL (planes, boxes,
  normals, feature-angle growing, split, merge, rename, roles), port
  detection on a bare STL, patch proposals, and a FoehnCraft case skeleton
  with the type of every boundary.
- **Nonconvex ducts (M3 to M5, prototypes).** A Rust scaffold (wall remesh,
  Delaunay tetrahedra, boundary recovery), a Voronoi or median-dual
  polyhedral core, prism layers that end on the inlet and outlet planes,
  named wall patches and flush openings, walls without layers or with
  yielding layers, zero-thickness baffles and plates, polygon-prism layers,
  grading, an opt-in hex core; validity by the rules of production
  finite-volume codes. The seven-tube furnace of FoehnCraft's gallery
  builds with 223,340 cells in about 80 s
  ([application gallery](docs/applications.md)).
- **Block-structured meshes (MB1, B1, B2).** Templates for a channel, a
  pipe, an elbow, an airfoil C-grid and a multi-element airfoil; a
  fold-free variational grid (default), elliptic and TFI; walls on
  cylinders, tori, STLs and exact STEP faces with keep or relax of CAD
  edges; edit tools, triangle and tet splits, T-junctions and a layout
  optimiser ([docs/block-mesher.md](docs/block-mesher.md)).
- **STEP assemblies, fluids and solids in one mesh (M5b, partial).** Every
  solid and every closed space of a STEP file becomes a cell zone, contacts
  share their faces, walls lie on the exact CAD faces, thin plates and tube
  walls are swept prisms, and a table of regions sets kind, material and
  mesher per part ([recipes](docs/recipes/polyhedral.md)).
- **Flow spaces (partial).** `kofl flow` finds the space inside metal parts
  from their openings, one per fluid, and keeps it in a readable file that
  `kofl mesh` takes.
- **Automatic rough blocking (B4, partial).** `kofl mesh PART PLAN --mesher
  block --plan` proposes the blocks of ducts, closed coils, parts of
  revolution and their sectors, stepped chambers and vaned wheel passages;
  you look at the picture and confirm ([recipes](docs/recipes/block.md)).
- **2D parts (step 1 of four and the quads of step 2, partial).** A
  thin part that is one section of a constant thickness, as STEP or STL,
  is found and meshed in 2D by `kofl mesh`: triangles with quad layers at
  the walls (kept in narrow gaps, fans at sharp corners), or quads only
  with `--cells quads` (blocks along the centre lines of the inside, free
  quads only in the places where a block fails, and the report lists
  them; `--plan` shows the blocks before a mesh is made), names proposed
  for inlet, outlet, walls and vanes, layers by y+,
  zones, pushed through the thickness for FoehnCraft
  ([recipes](docs/recipes/2d.md)).
- **Porous structures (partial).** TPMS lattices and honeycombs, graded
  across the part and joined into a housing as one closed solid
  ([docs/porous.md](docs/porous.md)).
- **From other programs (partial).** `mesh.connect` joins Fluent part
  meshes, `icem.import` takes over ICEM CFD blockings.
- **Hand-off.** `foehncraft.vtkhdf` (blocked VTKHDF, default) or
  `foehncraft.vtu`, Gmsh MSH 4.1, OpenFOAM `polyMesh`, with
  `mesh-evidence.json` and a BLAKE3 hash of every file. FoehnCraft reads
  every acceptance mesh back in CI; MurmelCraft shows them.
- **Motion bundles (partial).** `kofl motion build`
  writes the meshes of one cycle for a body on a prescribed periodic path
  (a piston on a crank-slider, a valve on a lift table): node weights, mesh
  changes with exact conservative transfer files, and a certificate of
  every mesh over its range; `kofl motion check` replays a bundle from its
  files alone. A valve can close and open again (format 0.4): at the seat
  the mesh is cut along one line and the gap cells stay, so the closed
  valve leaks nothing. So far for generated geometries, not yet for a mesh
  or STL file ([docs/motion-bundle.md](docs/motion-bundle.md),
  [gallery](docs/gallery/motion.md)). `kofl motion transfer` (KE1) writes
  the same conservative hand-over between any two polyhedral meshes of one
  domain: overlap volume and centroid of every pair of cells, by clipping
  with exact decisions, closed to round-off or refused.
- **For agents.** One tool registry behind `kofl` and the MCP server (read
  and write roots), JSON in and out, journal and replay, an exact estimate
  before every build and approvals for large ones ([docs/tools.md](docs/tools.md)).

## Install

### Quick install with Kraxn

> **Download Kraxn, latest release:** [macOS](https://github.com/chiefenne/KoflCraft/releases/latest/download/kraxn-macos-universal.dmg) · [Windows](https://github.com/chiefenne/KoflCraft/releases/latest/download/kraxn-windows-x86_64.exe) · [Linux x86-64](https://github.com/chiefenne/KoflCraft/releases/latest/download/kraxn-linux-x86_64.tar.gz) · [Linux ARM](https://github.com/chiefenne/KoflCraft/releases/latest/download/kraxn-linux-aarch64.tar.gz)  
> macOS 11 or newer (ARM and x86-64), Windows 10 or 11, Linux with glibc 2.28 or newer. All files and checksums: [releases](https://github.com/chiefenne/KoflCraft/releases/latest).

**Kraxn** is the installer of KoflCraft, MurmelCraft and FoehnCraft: one file for your
system that needs nothing else on the computer (no Rust, no Python, no
package manager). It downloads the programs from the releases, checks them
against `SHA256SUMS.txt` and installs them for you or for every user, with
versions side by side and the PATH set. If you want, it also sets up
the examples, the MCP servers of your AI assistants, and the
build environment for building from source (Rust, a C compiler, CMake, on
the Mac the Command Line Tools).

1. Download Kraxn with the links above (they work from release 0.4.0 on), or from the
   [latest release](https://github.com/chiefenne/KoflCraft/releases/latest),
   with one file per system:

   | System | File |
   |---|---|
   | macOS 11 or newer, ARM and x86-64 | `kraxn-macos-universal.dmg` |
   | Windows 10 or 11, x86-64 | `kraxn-windows-x86_64.exe` |
   | Linux x86-64 or 64-bit ARM (glibc 2.28 or newer) | `kraxn-linux-x86_64.tar.gz` or `kraxn-linux-aarch64.tar.gz` |

2. Start it:
   - **macOS:** open the `.dmg` and drag Kraxn into Applications, then
     open it. From v0.5.0 on, Kraxn is signed with an
     Apple Developer ID and notarized by Apple, so it opens with a
     normal double click. Kraxn from v0.4.0 and older is not signed, so
     macOS refuses it the first time ("cannot be opened" or "cannot
     verify the developer"). Allow it in System Settings, the way Apple
     describes it ([Open a Mac app from an unknown developer](https://support.apple.com/guide/mac-help/mh40616/mac)):
     open **System Settings ▸ Privacy & Security**, scroll down to
     **Security**, click **Open Anyway** beside Kraxn (the button stays
     for about an hour after the refused start) and enter your login
     password. On macOS 14 and older a right-click on Kraxn ▸ **Open** ▸
     **Open** also works. The second option is the Terminal:
     `xattr -dr com.apple.quarantine /Applications/Kraxn.app`.
   - **Windows:** double-click the `.exe`. When SmartScreen says
     "Windows protected your PC", click **More info** ▸ **Run anyway**.
   - **Linux:** in a terminal,
     `tar xzf kraxn-*linux*.tar.gz && ./kraxn-*/kraxn`. On a desktop
     the window opens; over SSH or on a server Kraxn asks the same
     questions in the terminal.

3. Choose the programs, for you or for every user, and the extras, then
   **Install**. To build from source yourself, tick **Set up the build
   environment** too (or only that). Kraxn asks for administrator rights only for the steps
   that need them, checks every download and starts each program once at
   the end (`kofl commands`). The programs it installs start without the
   macOS question above, because Kraxn downloads them itself.

Kraxn also updates, switches the default version and uninstalls (**Manage
what is installed**), installs from a folder of downloaded files without
internet, and repeats an install from a plan file (`kraxn apply
plan.toml`, for scripts and clusters). Everything is in
[Kraxn's guide](https://github.com/chiefenne/MurmelCraft/blob/main/docs/kraxn.md).

### Download a release

To install by hand instead: the ready-to-run programs are attached to
each [release](https://github.com/chiefenne/KoflCraft/releases/latest), with
`SHA256SUMS.txt` to check them:

| System | File | Then |
|---|---|---|
| macOS 11 or newer, ARM and x86-64 | `koflcraft-<version>-macos-universal.tar.gz` | unpack, run `./kofl commands` |
| Linux x86-64 (glibc 2.28 or newer: RHEL/Rocky/Alma 8 and 9, Debian 11-13, Ubuntu 20.04 and newer; v0.2.0 needs 2.39) | `koflcraft-<version>-linux-x86_64.tar.gz` | unpack, run `./kofl commands` |
| Linux aarch64, 64-bit ARM (glibc 2.28 or newer; from v0.3.2 on) | `koflcraft-<version>-linux-aarch64.tar.gz` | unpack, run `./kofl commands` |
| Windows 10 or 11, x86-64 | `koflcraft-<version>-windows-x86_64.zip` | unpack, run `kofl.exe commands` |

Each one holds `kofl` (the command line; `kofl mcp` is the MCP server) and
`mesh-mcp` (the MCP server on its own). To call it by name, put the
unpacked folder on your `PATH` or copy the programs into a folder that is
on it, such as `~/.local/bin` or `~/.cargo/bin`.

From v0.5.0 on, the Mac programs are signed with an
Apple Developer ID and notarized by Apple, so they start without a
question. v0.4.0 and older are not signed, and macOS stops them the first
time ("cannot be opened" or "cannot verify the developer").
Allow them once in System Settings, the way Apple describes it
([Open a Mac app from an unknown developer](https://support.apple.com/guide/mac-help/mh40616/mac)): start a
program (macOS refuses), open **System Settings ▸ Privacy & Security**,
scroll down to **Security**, click **Open Anyway** (the button stays for
about an hour after the refused start) and enter your login password.
The second option is the Terminal: clear the download mark once, in the
unpacked folder,

```sh
xattr -dr com.apple.quarantine .
```

Windows SmartScreen may warn the same way: **More info** ▸
**Run anyway**. To check a download: `shasum -a 256 -c SHA256SUMS.txt
--ignore-missing` (macOS), `sha256sum -c SHA256SUMS.txt --ignore-missing`
(Linux), `certutil -hashfile <file> SHA256` (Windows).

### Build from source

KoflCraft needs no system libraries, no CMake and no Gmsh; you need Rust
1.88 or newer ([rustup](https://rustup.rs); `rustup update stable` brings
an older one up to date), a C compiler and linker, and Git:

| System | Commands |
|---|---|
| macOS | `xcode-select --install`, then rustup |
| Ubuntu, Debian | `sudo apt install build-essential git curl`, then rustup |
| Fedora | `sudo dnf install gcc make git curl`, then rustup |
| Windows | Visual Studio C++ Build Tools, rustup and Git with `winget install --id ...` (the commands are in the guide) |

The rustup command on macOS and Linux is
`curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh`.

Optional: the [Gmsh](https://gmsh.info) program on the `PATH` for the
extra check of the acceptance run (`cargo m1 --require-gmsh`):
`brew install gmsh` (macOS), `sudo apt install gmsh` (Ubuntu),
`sudo dnf install gmsh` (Fedora), the zip from gmsh.info (Windows).
KoflCraft writes `.msh` files itself and does not need Gmsh otherwise.
The step-by-step guide for each system is
[docs/install.md](docs/install.md).

Then, in a terminal:

```
git clone https://github.com/chiefenne/KoflCraft.git
cd KoflCraft
cargo build --release --locked -p mesh-cli -p mesh-mcp
target/release/kofl generate test-fixtures/box-4.json box.mesh.json
target/release/kofl check box.mesh.json
```

This builds three programs into `target/release/`: `kofl` (the command
line; `kofl mcp` is the MCP server), `mesh-cli` (the same commands under
its older name) and `mesh-mcp` (the MCP server on its own). To call `kofl`
from any folder, install it into `~/.cargo/bin`, which rustup puts on your
`PATH`:

```
cargo install --locked --path crates/mesh-cli
kofl commands
```

To update, pull and build again:

```
git pull --ff-only
cargo build --release --locked -p mesh-cli -p mesh-mcp   # and cargo install ... again if you installed it
```

CI builds and tests on Linux (Ubuntu); macOS and Windows builds are not
checked by CI yet.

## Build and run

With the prerequisites of [Install](#install) in place (Gmsh only for
`--require-gmsh`):

```
cargo test --release --workspace
cargo build --release --locked -p mesh-cli -p mesh-mcp
target/release/kofl generate test-fixtures/box-4.json box.mesh.json
target/release/kofl check box.mesh.json
target/release/kofl export box.mesh.json vtu box.vtu
cargo m1 --require-gmsh
```

## Connect an AI assistant (Claude, ChatGPT, others)

The chat mode is an AI assistant on your own computer that starts
KoflCraft's MCP server (`kofl mcp`) and calls its tools: the same tools as
`kofl commands` ([docs/tools.md](docs/tools.md)), with JSON in and out and
the evidence in every answer. Any assistant that can start a local MCP
server (a "stdio" server) can do it; the server is the same for all of
them. The recorded chats were made with Claude; the entries below start
the same command and have not all been tested yet. ChatGPT and Claude in a
web browser or on a phone cannot start a program on your computer, so
they cannot connect.

### 1. The program and a work folder

`kofl` is one of the programs of [Install](#install): after a build from
source it is `target/release/kofl` in the KoflCraft folder, from a release
`kofl` (`kofl.exe`) in the unpacked folder. The assistant needs its full
path. The server reads files only below its read roots and writes new
files only below its write roots, and refuses to start without one of
each. In a terminal **in the KoflCraft folder** (`$PWD` fills the path in
for you):

```sh
cargo build --release --locked -p mesh-cli -p mesh-mcp
KOFL="$PWD/target/release/kofl"              # or the path of the unpacked release
mkdir -p ~/kofl-work                         # the folder the agent may read and write
"$KOFL" mcp --read-root ~/kofl-work --write-root ~/kofl-work   # prints nothing and waits; Ctrl + C ends it
```

Relative paths in the assistant's calls start in the first write root.

### 2. Register it with your assistant

**Claude Code** (the `claude` command):

```sh
claude mcp add --scope user koflcraft -- "$KOFL" mcp --read-root ~/kofl-work --write-root ~/kofl-work
claude mcp list                              # koflcraft: ... ✓ Connected
```

**Claude Desktop** (the Claude app on macOS or Windows): Settings ▸
Developer ▸ **Edit Config** opens `claude_desktop_config.json`. Add the
server with full paths (no `~`; `echo "$KOFL" ~/kofl-work` prints them),
save and restart the app:

```json
{
  "mcpServers": {
    "koflcraft": {
      "command": "/Users/me/KoflCraft/target/release/kofl",
      "args": ["mcp", "--read-root", "/Users/me/kofl-work",
                      "--write-root", "/Users/me/kofl-work"]
    }
  }
}
```

On Windows the paths look like `"C:\\Users\\me\\KoflCraft\\target\\release\\kofl.exe"`.

**ChatGPT** (OpenAI's Codex: the `codex` command, the ChatGPT desktop app
and the Codex IDE extension share one list of servers):

```sh
codex mcp add koflcraft -- "$KOFL" mcp --read-root ~/kofl-work --write-root ~/kofl-work
codex mcp list
```

or by hand in `~/.codex/config.toml`:

```toml
[mcp_servers.koflcraft]
command = "/Users/me/KoflCraft/target/release/kofl"
args = ["mcp", "--read-root", "/Users/me/kofl-work", "--write-root", "/Users/me/kofl-work"]
```

**Gemini CLI** (the `gemini` command):

```sh
gemini mcp add --scope user koflcraft "$KOFL" -- mcp --read-root ~/kofl-work --write-root ~/kofl-work
gemini mcp list
```

**Other assistants** (Cursor, VS Code, LM Studio and others) take the same
entry in their own MCP settings: the command is the full path of `kofl`,
the arguments are `mcp --read-root DIR --write-root DIR` with full paths.
Most use the `"mcpServers"` JSON of Claude Desktop above.

Large inputs and builds ask first: an STL over 1 GiB or 5,000,000 facets, or a
build over 5,000,000 cells or 8 GiB of output, asks you in the chat when the
assistant supports MCP elicitation, and is refused (`TOOL009`) when it does
not; the command line has no limits. `--policy FILE`
raises the limits or allows such builds
([Approvals](docs/m1-usage.md#approvals-ag-15)). `--journal FILE` records
every call, so you can replay the chat with `kofl call journal.replay`.

### 3. Things to ask

Copy the Manifold fixture into the work folder:

```sh
cp test-fixtures/manifold/manifold.stl test-fixtures/manifold/patches.json ~/kofl-work/
```

and ask, for example:

> *"I need a structured mesh around a NACA 2412 for a 2D run at Re = 3
> million, chord 1 m, with y+ about 1 at the wall."*

> *"Mesh the Manifold (manifold.stl, patches in patches.json) with
> hexahedra wherever the pipes allow it and polyhedra in the rest, all in
> one mesh for FoehnCraft."*

The assistant picks the tools (a block template and the first-cell
height for the airfoil; the plan of `--mesher auto`, the estimate and the
build for the Manifold), checks the mesh and answers with the cell counts
and the worst cells. Both chats are recorded, with every call and what came back,
in [docs/chats.md](docs/chats.md#naca-yplus); the mesh opens in
[MurmelCraft](https://github.com/chiefenne/MurmelCraft).

If the assistant does not list the tools: the path is wrong or the program
is not built (`ls "$KOFL"` must show the file), a root does not exist, or
the app was not restarted after the change. Without `--scope user`,
Claude Code adds the server for the current folder only.

## Documentation

| Kind | Where |
|---|---|
| **Quick start**: from an STL to a mesh, a flow and a picture, by hand and with an AI assistant | [docs/quickstart.md](docs/quickstart.md) |
| Install on macOS, Linux and Windows | [docs/install.md](docs/install.md) |
| Requirements, decisions and status | [docs/requirements.md](docs/requirements.md) |
| **Which meshing tool for what, how to call it, what combines** | [docs/meshing-guide.md](docs/meshing-guide.md) |
| `kofl mesh`, the one meshing command, and its settings | [docs/mesh.md](docs/mesh.md) |
| Box meshing (the M1 reference), CLI and MCP | [docs/m1-usage.md](docs/m1-usage.md) |
| STL input, size sources and boundary patches | [docs/m2-stl.md](docs/m2-stl.md) |
| The polyhedral mesher: nonconvex STL volumes and wall layers | [docs/nonconvex-duct.md](docs/nonconvex-duct.md) |
| Block-structured meshes (templates, smoothing, edit tools) | [docs/block-mesher.md](docs/block-mesher.md) |
| Feature lines: which edges the mesh follows | [docs/feature-lines.md](docs/feature-lines.md) |
| Porous structures: lattices and honeycombs | [docs/porous.md](docs/porous.md) |
| Trying the rough blocking on test parts or your own | [docs/rough-blocking-test.md](docs/rough-blocking-test.md) |
| Motion bundles: the meshes of one cycle for moving bodies (format, tools) | [docs/motion-bundle.md](docs/motion-bundle.md) |
| Examples with pictures, recipes, engineering applications | [docs/gallery.md](docs/gallery.md), [docs/recipes.md](docs/recipes.md), [docs/applications.md](docs/applications.md) |
| Recorded chats with an AI assistant over MCP | [docs/chats.md](docs/chats.md) |
| Verification grade and gaps of every feature | [docs/status.md](docs/status.md) |
| Tools of the CLI and the MCP server | [docs/tools.md](docs/tools.md) |
| Changes and releases | [CHANGELOG.md](CHANGELOG.md), [docs/release.md](docs/release.md) |
| Colour maps shared with FoehnCraft and MurmelCraft | [docs/colour-maps.md](docs/colour-maps.md) |
| Rules for agents and contributors | [AGENTS.md](AGENTS.md), [docs/pitfalls.md](docs/pitfalls.md) |

## How it is built

KoflCraft is developed in the way of the
[ArtCraft Craft Anything apps](https://getartcraft.com/apps/craft-anything),
like Foehncraft: Rust, one engine with thin front ends, built step by step
with a coding agent in a study, plan, build, check loop, with every decision
written down in the requirements.

## License

[MIT](LICENSE)
