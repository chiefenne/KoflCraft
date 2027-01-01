# Install and update

KoflCraft releases have ready-to-run programs for Linux, macOS and Windows (README, "Download a release"; the quickest way is the Kraxn installer, [Quick install with Kraxn](../README.md#quick-install-with-kraxn)); building from source gives the newest `main`. For an install under `/opt` that all users of a Linux machine share, with several versions side by side, see [Shared install on Linux](#shared-install-on-linux). This page
lists every tool to install on macOS, Linux and Windows, with the commands,
so that a fresh machine gets to a working `kofl` in one pass.

Contents: [What you need](#what-you-need) · [macOS](#macos) ·
[Linux](#linux) · [Windows](#windows) · [Build](#build) ·
[Optional: Gmsh](#optional-gmsh) ·
[Optional: Foehncraft](#optional-foehncraft) · [Shared install on Linux](#shared-install-on-linux) · [Update](#update)

## What you need

| Tool | Needed for | Required |
|---|---|---|
| Rust 1.88 or newer (rustup) | building KoflCraft | yes |
| C compiler and linker | linking the Rust programs | yes |
| Git | cloning the repository | yes |
| Gmsh program (`gmsh` on `PATH`) | the extra check `cargo m1 --require-gmsh` | no |
| Foehncraft's `foehn` | the round trip `cargo m1 --require-foehn` | no |
| OpenFOAM's `checkMesh` | the check of the `polyMesh` export `cargo m1 --require-openfoam` | no |

KoflCraft needs **no system libraries, no CMake and no Gmsh** to build,
mesh and export: it writes Gmsh `.msh`, VTU and the Foehncraft formats
with its own code. The Gmsh program is only used by the acceptance run to
open the exported `.msh` file once more (`gmsh cli.msh -check`).

CI builds and tests on Ubuntu (`ubuntu-latest`, with `apt install gmsh`);
macOS and Windows builds are not checked by CI yet.

## macOS

```
xcode-select --install                 # C compiler, linker and Git
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

Open a new terminal, then `rustc --version` (1.88 or newer; else
`rustup update stable`). Continue with [Build](#build).

## Linux

```
# Ubuntu and Debian
sudo apt update
sudo apt install build-essential git curl
# Fedora, RHEL, Rocky and Alma
sudo dnf install gcc make git curl

curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
source "$HOME/.cargo/env"
rustc --version                        # 1.88 or newer; else: rustup update stable
```

These commands install Rust for your own user. To install KoflCraft once for all users of a machine, as root, see [Shared install on Linux](#shared-install-on-linux).

Continue with [Build](#build).

## Windows

In PowerShell, with `winget` (part of Windows 10 and 11):

```
winget install --id Microsoft.VisualStudio.2022.BuildTools -e --override "--quiet --wait --add Microsoft.VisualStudio.Workload.VCTools --includeRecommended"
winget install --id Rustlang.Rustup -e
winget install --id Git.Git -e
```

The first command installs the MSVC compiler and linker that Rust needs
(`rustup-init.exe` offers them too). Close PowerShell, open a new one, and
check `rustc --version`. With [Chocolatey](https://chocolatey.org):
`choco install rustup.install git visualstudio2022buildtools visualstudio2022-workload-vctools`.

## Build

On all three systems (PowerShell on Windows):

```
git clone https://github.com/chiefenne/KoflCraft.git
cd KoflCraft
cargo build --release --locked -p mesh-cli -p mesh-mcp
target/release/kofl generate test-fixtures/box-4.json box.mesh.json
target/release/kofl check box.mesh.json
target/release/kofl export box.mesh.json gmsh box.msh
```

This builds `kofl` (the command line; `kofl mcp` is the MCP server),
`mesh-cli` (the same commands under the older name) and `mesh-mcp` (the MCP
server on its own) into `target/release/` (`.exe` on Windows). To call
`kofl` from any folder, install it into `~/.cargo/bin`, which rustup puts
on your `PATH`:

```
cargo install --locked --path crates/mesh-cli
kofl --version
```

To build a release instead of `main`, check out its tag first (`git tag`
lists them, for example `git checkout v0.1.0`).

Tests: `cargo test --release --workspace`.

## Optional: Gmsh

Only for `cargo m1 --require-gmsh`, or to look at an exported `.msh` in the
Gmsh window.

| System | Command |
|---|---|
| macOS | `brew install gmsh` |
| Ubuntu, Debian | `sudo apt install gmsh` (what CI uses) |
| Fedora | `sudo dnf install gmsh` |
| Windows | download the Windows zip from <https://gmsh.info>, unpack it (for example to `C:\gmsh`) and add that folder to `PATH`: `setx PATH "$env:PATH;C:\gmsh"`, then open a new PowerShell |
| any, with conda | `conda install -c conda-forge gmsh` (puts `gmsh` on `PATH` in the active environment) |

On macOS and Linux, `pip install gmsh` in an active virtual environment
also gives a working `gmsh` command (a small Python launcher; on Linux it
needs `sudo apt install libglu1-mesa libxcursor1 libxft2 libxinerama1
libgomp1`). On Windows that launcher is not found as `gmsh`; use the zip.

Check and run:

```
gmsh -version
cargo m1 --require-gmsh
```

## Optional: Foehncraft

For `cargo m1 --require-foehn` (the export read back by Foehncraft), build
Foehncraft as in its [install guide](https://github.com/chiefenne/Foehncraft/blob/main/docs/install.md)
(it needs CMake in addition) and either put `foehn` on `PATH` or name it:

```
# macOS and Linux
FOEHN=$HOME/Foehncraft/target/release/foehn cargo m1 --require-gmsh --require-foehn
# Windows (PowerShell)
$env:FOEHN="$HOME\Foehncraft\target\release\foehn.exe"; cargo m1 --require-gmsh --require-foehn
```

## Optional: OpenFOAM

For `cargo m1 --require-openfoam` (the `polyMesh` export read by OpenFOAM)
have `checkMesh` on `PATH`, or name it with `CHECKMESH`. On Debian and
Ubuntu 24.04 (26.04 has no package): `sudo apt-get install --no-install-recommends openfoam`. OpenFOAM is
a program of its own that reads the finished files; KoflCraft does not link
to it.

## Shared install on Linux

Since December 2026 the default is the suite folder `/opt/foehncraft/KoflCraft`
(the three programs side by side under `/opt/foehncraft`, the same as Kraxn's
system install). An install made earlier below `/opt/KoflCraft` keeps working:
give `--prefix /opt/KoflCraft` to add or switch versions there.

Who may read the install: the script sets the modes itself, so your `umask`
(0007, say) does not matter. Default: folders 755, files 644, programs 755.
`--group cfd` limits it to one group (750/640, owned by `cfd`);
`--dir-mode` and `--file-mode` give your own octal modes. Modes any user
could write, and modes that lock you out, are refused.

For a machine (or several that mount the same folder) where an
administrator installs KoflCraft once, as root, under `/opt/foehncraft/KoflCraft/<version>/`, and
every user runs it. Several versions stay installed side by side; each user
picks one. The layout is the same as for Foehncraft:

```
/opt/foehncraft/KoflCraft/
  0.2.0/bin/                 kofl, mesh-mcp
  0.2.0/venv/                Python with the pip `gmsh` (a `gmsh` command for `--require-gmsh`)
  0.2.0/src/                 the source tree of v0.2.0, optional
  0.2.0/env.sh, env.csh      switch this version on (bash/zsh, csh/tcsh)
  current -> 0.2.0           the default version
  use.sh                   defines the command koflcraft-use (bash, zsh)
  modulefiles/koflcraft/        module files (Environment Modules, Lmod)
  rust/                    only for a build from source with --install-rust
```

rustup installs Rust for one user only (into `~/.cargo` of whoever runs
it), so Rust installed as root is not found by other users. The release
programs need no Rust.

### With the install script

[`tools/install-shared.sh`](../tools/install-shared.sh), as root
(`--dry-run` prints the steps without changing anything, `--help` lists
the options):

```
curl -fsSLO https://raw.githubusercontent.com/chiefenne/KoflCraft/main/tools/install-shared.sh
bash install-shared.sh --dry-run
bash install-shared.sh                        # the latest release
bash install-shared.sh --version 0.2.0          # a given release
```

It downloads `koflcraft-<version>-linux-<x86_64|aarch64>.tar.gz` (for this machine) and `SHA256SUMS.txt`
from the release, checks the checksum, puts the programs into
`<version>/bin/` (`--tarball FILE` for a file you downloaded), writes
`env.sh`, `env.csh`, the module file and `use.sh`, makes the version the
default (`--no-current` keeps the old one), makes everything readable for
all users and runs `kofl commands`. `--with-source` clones the tag into
`<version>/src/`; `--no-system-deps` leaves apt and dnf alone.

Python: `--python venv` (default) makes `<version>/venv` with the pip
`gmsh` package, whose launcher is a `gmsh` command on `PATH` (it needs
`libglu1-mesa libxcursor1 libxft2 libxinerama1 libgomp1`, which the script
installs with apt or dnf). `--python system` installs the distribution's
`gmsh` package instead, `--python none` skips Gmsh (it is optional, see
[Optional: Gmsh](#optional-gmsh)). Never `pip install` into the system
Python: Debian 12 and newer, Ubuntu 23.04 and newer and Fedora refuse it
with `externally-managed-environment` (PEP 668).

The release programs are built for x86-64 and, from v0.3.2 on, aarch64 (64-bit ARM), and need glibc 2.28 or newer
(RHEL, Rocky and Alma 8 and 9, Debian 11 to 13, Ubuntu 20.04 and newer);
v0.2.0 itself still needs a newer glibc (Debian 13, Ubuntu 24.04). On older
systems, or on ARM with an older release, build from source.

### Build from source into /opt

For an older Linux, ARM, or programs tuned for one machine's CPU; the
result has the same layout. Complete for Debian 13 (Ubuntu the same), as
root:

```
apt install build-essential git curl python3 python3-venv
curl -fsSLO https://raw.githubusercontent.com/chiefenne/KoflCraft/main/tools/install-shared.sh
bash install-shared.sh --version 0.2.0 --build --install-rust --native
```

Fedora, RHEL, Rocky and Alma: `dnf install gcc make git curl python3`, then the same.

- `--build` clones the tag into `<version>/src/` and runs
  `cargo install --locked --root /opt/foehncraft/KoflCraft/<version>` for each program; the
  build files go to a temporary folder that is removed at the end.
- `--install-rust` installs Rust system-wide into `/opt/foehncraft/KoflCraft/rust`
  (`RUSTUP_HOME` and `CARGO_HOME` there) when no `cargo` is on `PATH`;
  users never need it.
- `--native` optimises for the build machine's CPU (`-C target-cpu=native`);
  leave it out when different machines share the folder.

### Several versions side by side

Users switch in their shell:

```
source /opt/foehncraft/KoflCraft/use.sh        # once per shell, or at login
koflcraft-use                       # list: 0.1.0, 0.2.0 (default) (active)
koflcraft-use 0.1.0                 # this shell now runs 0.1.0
koflcraft-use default               # back to the default
```

or with Environment Modules or Lmod: `module use /opt/foehncraft/KoflCraft/modulefiles`,
`module load koflcraft/0.1.0`, `module switch koflcraft/0.2.0`. csh and tcsh:
`source /opt/foehncraft/KoflCraft/0.1.0/env.csh`.

The administrator, as root:

```
bash install-shared.sh --version 0.2.0 --no-current      # next to the others, default unchanged
bash install-shared.sh --list                           # installed versions
bash install-shared.sh --activate 0.2.0                   # make 0.2.0 the default
ln -s /opt/foehncraft/KoflCraft/use.sh /etc/profile.d/koflcraft.sh             # default version on at every login
```

A version is removed by deleting `/opt/foehncraft/KoflCraft/<version>` and
`/opt/foehncraft/KoflCraft/modulefiles/koflcraft/<version>`.

## Update

```
git checkout main && git pull --ff-only
cargo build --release --locked -p mesh-cli -p mesh-mcp
```

If you installed `kofl` with `cargo install`, run that again.

## Problems on a first build

| Message | Cause and fix |
|---|---|
| `linker 'cc' not found` (Linux), `link.exe not found` (Windows) | No C toolchain: `build-essential` / `gcc`, or the Visual Studio C++ Build Tools. |
| `requires rustc 1.88` | `rustup update stable`. |
| `gmsh must be on PATH` | Only with `--require-gmsh`: install Gmsh as above, open a new terminal. |
