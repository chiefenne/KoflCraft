//! What `kofl --help`, `kofl help TOPIC` and `kofl COMMAND --help` print,
//! and the hint for a command line that fits no command: a short overview
//! first, everything else one page a command. No line is wider than 80
//! characters, so it stands in any terminal as it is written here.

use std::ffi::OsString;

use mesh_tools::Diagnostic;

/// The page of `kofl --help`.
pub const OVERVIEW: &str = "\
kofl makes meshes for flow simulation from CAD files, STLs and block plans.

Usage: kofl COMMAND ...

Start here:
  kofl mesh part.stl my-mesh      mesh a part into the new folder my-mesh
  kofl mesh --help                every option of a command, with examples

Make a mesh:
  mesh        mesh a part: STL, STEP, flow space, 2D section or block plan
  heal        find and repair holes and other faults of a surface
  flow        find the space the fluid fills between the parts of a STEP file
  section     name the boundaries of a 2D part, change its blocks by hand

Special parts:
  motion      meshes for a moving piston or valve
  porous      lattices and honeycombs, alone or in a housing

Work with other programs:
  mcp         let an AI assistant use KoflCraft
  call        run one tool with a JSON input (commands lists the tools)
  run         repeat the calls of a journal

About this program:
  commands    list all tools
  diag codes  list the error codes, with what to do
  info        version and platform

Options:
  -h, --help                 this page, or the page of a command
  -V, --version              the version
  --json, --text             print the result as JSON or as text
  --check COMMAND ...        estimate cells and memory, build nothing
  --journal FILE COMMAND ... add the call to a journal

More pages: kofl help 2d       2D parts, triangles or quads
            kofl help blocks   hexahedra on blocks you look at first
            kofl help output   text, JSON, estimates and journals
            kofl help box      the box test mesh: generate, check, export ...
";

const MESH: &str = "\
Mesh a part into a new folder.

Usage:
  kofl mesh PART NEW_FOLDER [options]

PART is one of:
  part.stl, part.step        a closed surface or a CAD file
  part.vtkhdf                a surface saved by MurmelCraft
  part.flow.toml             the space between CAD parts (kofl help flow)
  part.section.json          a 2D part with names (kofl help section)
  blocks.json                proposed blocks (kofl help blocks)
  topology.json              a block topology made with the block.* tools

Examples:
  kofl mesh pipe.stl my-mesh
  kofl mesh pipe.stl finer --level fine
  kofl mesh pipe.stl again --settings my-mesh/settings.json

Cell size:
  --level coarse|medium|fine       how fine the mesh is (coarse)
  --min-size X, --max-size X       smallest and largest cell, in the unit
                                   of the part

Kind of cells:
  --mesher polyhedral|auto|block   polyhedral: polyhedra everywhere (the
                                   default); auto: hexahedra in pipes,
                                   polyhedra in the rest; block: hexahedra
                                   on blocks (kofl help blocks)
  --dimension 2d|3d                mesh the section, or the solid, whatever
                                   kofl finds itself (kofl help 2d)
  --cells triangles|quads          the cells of a 2D part (triangles)

The part:
  --units mm|cm|m|in               the unit of the numbers in an STL (mm)
  --patches FILE                   names and roles of the boundaries
  --resolution coarse|normal|fine  how closely a STEP file's faces are
                                   followed when sizes are chosen (normal)
  --space NAME                     the space to mesh, where a flow space
                                   file has several

Look first:
  --plan                           write only the plan, no mesh (with
                                   --mesher auto or block, or --cells quads)
  --confirm                        mesh proposed blocks you have looked at

Output:
  --settings FILE                  take the choices from a settings file
  --overwrite                      replace the mesh that is in the folder
  --paraview, --gmsh               also write files for these viewers
  --handoff vtkhdf|vtu             the file for FoehnCraft (vtkhdf)

The folder holds the mesh for FoehnCraft (foehncraft.vtkhdf), report.json
and settings.json. To change a mesh, edit settings.json and mesh again
with --settings. Every key: docs/mesh.md
";

const TWO_D: &str = "\
2D parts: a part with one section and a constant, small thickness.

kofl mesh sees such a part itself and meshes it in 2D, with layers of quads
at the walls. The flat mesh is then pushed through the thickness, one cell
deep. --dimension 3d meshes it in 3D, --dimension 2d a thicker part in 2D.

Triangles (the default):
  kofl mesh part.step my-mesh

Quads on blocks; look at the blocks first:
  kofl mesh part.step plan --cells quads --plan
      then open plan/blocks.svg
  kofl mesh part.step my-mesh --settings plan/settings.json

  Where no block fits, free quads fill the place (orange in the pictures).
  The plan compares two ways to lay the blocks; the key mesh2d.layout in
  settings.json picks one: centre_lines (the default) or cross_field.

Your own names for the boundaries, before you mesh:
  kofl section propose part.step part.section.json
  kofl mesh part.section.json my-mesh

Names, and blocks changed by hand: kofl help section
All settings: docs/mesh.md, \"2D parts\"
";

const BLOCKS: &str = "\
Blocks: hexahedra on blocks that kofl proposes and you confirm.

1. Let kofl propose the blocks. This makes no mesh.
     kofl mesh part.stl plan --mesher block --plan

2. Look at the picture plan/blocks.svg.

3. Confirm the blocks and mesh them. Without --confirm kofl refuses.
     kofl mesh plan/blocks.json my-mesh --confirm

Pipes only, polyhedra in the rest, no confirmation needed:
  kofl mesh part.stl my-mesh --mesher auto
  kofl mesh part.stl plan --mesher auto --plan     (the plan alone)

Blocks for a 2D part: kofl help 2d
Blocks built by hand with the block.* tools: docs/block-mesher.md
";

const HEAL: &str = "\
Find and repair the faults of a surface: holes, crossing or double
triangles, wrong winding, loose pieces.

Usage:
  kofl heal SURFACE [options]               list the faults
  kofl heal SURFACE NEW_FILE [options]      repair them into a new file

SURFACE and NEW_FILE end in .stl or .vtkhdf. SURFACE stays as it is.

Examples:
  kofl heal part.stl
  kofl heal part.stl healed.vtkhdf
  kofl heal part.stl healed.vtkhdf --all

Options:
  --all              every default repair: also remove fins and small loose
                     pieces, fill holes and cut crossings. Without it only
                     the safe repairs: join near points, remove double
                     triangles, turn the surface outward
  --patches FILE     names and roles of the boundaries
  --weld-tol X       points closer than this are one point
  --cell-size X      the cell size that tells which triangles are too thin

kofl mesh does the safe repairs itself and says so.
";

const FLOW: &str = "\
Find the space the fluid fills inside or between the parts of a STEP file.

Usage:
  kofl flow find PART.step [options]        list the openings and gaps
  kofl flow propose PART.step [NEW_FILE.flow.toml] [options]
                                            write them to a file to correct
  kofl flow check FILE.flow.toml            say what the file makes

Example:
  kofl flow propose exchanger.step exchanger.flow.toml
      then read the file and correct it
  kofl flow check exchanger.flow.toml
  kofl mesh exchanger.flow.toml my-mesh

Options of find and propose:
  --part NAME             take this part only; repeat it for more parts
  --gaps ask|close|keep   close or keep all gaps between parts (ask: you
                          decide each one in the file)
  --gap-limit X           the widest gap to list, in metres

Options of find:
  --edge N, --face N      only the opening at this CAD edge or face
  --near X,Y,Z            the piece of that opening next to a point

Options of propose:
  --solids                mesh the solid parts too, for heat transfer
  --resolution coarse|normal|fine
                          how closely the CAD faces are followed (normal)

Several spaces in one file: kofl mesh ... --space NAME meshes one of them.
";

const SECTION: &str = "\
Name the boundaries of a 2D part, and change its blocks by hand.

Usage:
  kofl section propose PART NEW_FILE.section.json [--units mm|cm|m|in]
  kofl section set FILE.section.json NEW_FILE.section.json [changes]
  kofl section set-blocks PLAN/blocks.json NEW_FOLDER changes

Each writes a picture (.svg) to look at beside the new file.

Names: propose, look, correct, mesh
  kofl section propose channel.step a.section.json
  kofl section set a.section.json b.section.json --rename walls=casing
  kofl mesh b.section.json my-mesh

Changes of set (repeat them as needed):
  --rename OLD=NEW        give a boundary another name
  --role NAME=ROLE        wall, inlet, outlet or symmetry
  --moving NAME           a wall that moves between runs
  --fixed NAME            a wall that does not
  --join NEW=A,B          make one boundary of several
  --split NAME            make one boundary of each separate piece
  --pick NAME=X,Y         give the edge nearest to this point a name

Blocks: plan, look, change, mesh
  kofl mesh channel.step plan --cells quads --plan
  kofl section set-blocks plan/blocks.json plan2 --cells 12=20x8
  kofl mesh plan2/blocks.json my-mesh

Changes of set-blocks (the numbers are in blocks.svg; repeat as needed):
  --cells BLOCK=20x8      20 cells along the block's text, 8 across it
  --move CORNER=X,Y       move a corner by this distance
  --split BLOCK=across    cut a block in two, across or along its text;
                          across:0.3 cuts at 0.3 of its length
  --split-row BLOCK=across
                          the same cut through the whole row of blocks
  --delete BLOCK          take a block out; free quads fill the place
  --settings FILE         other settings than those beside blocks.json
";

const MOTION: &str = "\
Meshes of one cycle for a moving piston or valve.

Usage:
  kofl motion build CONFIG.json NEW_FOLDER [--work NEW_FOLDER]
                                        write all meshes of the cycle
  kofl motion check FOLDER              replay and check what build wrote
  kofl motion transfer OLD_MESH NEW_MESH NEW_FOLDER [options]
                                        how the cells of two meshes overlap

Option of build:
  --work NEW_FOLDER     where the moved STLs and their meshes go, when
                        kofl plans the meshes itself (NEW_FOLDER-plan)

Options of transfer:
  --back                also write the way from the new mesh to the old
  --thickness M         push 2D SU2 meshes through this thickness, metres
  --closure LIMIT       largest volume mismatch allowed (1e-10)

The config file and the files written: docs/motion-bundle.md
";

const POROUS: &str = "\
Porous structures: lattices (TPMS, such as a gyroid) and honeycombs.

Usage:
  kofl porous new tpms|honeycomb NEW.toml          write a starter file
  kofl porous inspect FILE.toml                    check it, list its zones
  kofl porous grade FILE.toml NEW.toml [options]   vary walls and cells
  kofl porous cell FILE.toml NEW.stl [options]     one repeating cell
  kofl porous house FILE.toml HOUSING NEW.toml [options]
                                                   put it into a housing
  kofl porous body FILE.toml NEW.stl [options]     structure and housing
                                                   as one solid
HOUSING is an STL or a STEP file.

Example:
  kofl porous new tpms core.toml
  kofl porous house core.toml can.stl housed.toml
  kofl porous body housed.toml solid.stl

Options of cell and body:
  --zone NAME             the zone, where the file has several
  --resolution N          grid cubes along the shortest period
  --report FILE.toml      write the measured numbers too
Options of cell alone:
  --cells N|NX,NY,NZ      how many cells (1)
  --length X              channel length of a honeycomb piece

Options of house:
  --units mm|cm|m|in      the unit of an STL housing (mm)
  --kind solid|flow       HOUSING is the metal, or the space inside it
  --wall X                put a wall this thick round that space

Options of grade:
  --zone NAME             the zone, where the file has several
  --wall CURVE            wall thickness along an axis
  --cell CURVE            cell size along an axis
  --blend TYPE:AXIS=A..B  turn into another lattice type between A and B
  --around N              N whole cells round the z axis
  --wall-formula TEXT, --cell-formula TEXT
                          the same as a formula of x, y, z, r
A CURVE is AXIS=A..B:F..G, with x, y, z or r as the axis: --wall z=0..30:2..1
goes from twice the wall at z = 0 to once at z = 30. Add :smooth for a
soft start and end.

The file and its keys: docs/porous.md
";

const TOOLS: &str = "\
Run any tool of KoflCraft with a JSON input, for scripts.

Usage:
  kofl commands [--markdown]            list the tools; --json adds the
                                        inputs each one takes
  kofl call TOOL [--input FILE]         run one; - reads the input from
                                        standard input
  kofl run --script JOURNAL [--keep-going]
                                        repeat the calls of a journal;
                                        go on after one that fails
  kofl diag codes                       list the error codes
  kofl info                             version and platform

Example:
  kofl call patch.list --input input.json

What every tool does: docs/tools.md. Journals: kofl help output
";

const OUTPUT: &str = "\
What kofl prints, and what it can do beside the command itself.

Text or JSON:
  In a terminal kofl prints short text. Into a file or another program it
  prints JSON. --json and --text choose, anywhere in the line:
    kofl heal part.stl --json

Estimate first:
  kofl --check mesh part.stl my-mesh
      prints cells, memory and files, and builds nothing. --check stands
      before the command.

Journal:
  kofl --journal work.jsonl mesh part.stl my-mesh
      adds the call to work.jsonl. --journal stands before the command and
      before --check. The environment variable KOFL_JOURNAL does the same
      for every call.
  kofl run --script work.jsonl
      repeats the calls.

Exit code: 0 when the command did its work, else not 0.
";

const BOX: &str = "\
The box test mesh of the acceptance run. To mesh a part, use kofl mesh.

Usage:
  kofl inspect CONFIG.json              describe the box
  kofl generate CONFIG.json MESH.json   mesh it
  kofl check MESH.json                  check the mesh
  kofl report MESH.json                 its numbers
  kofl export MESH.json FORMAT OUTPUT   write it for another program

FORMAT is vtu, gmsh, gmsh-2.2, foehncraft, foehncraft-vtkhdf or openfoam
(OUTPUT is a new folder for openfoam, else a file).

More: docs/m1-usage.md
";

/// The page of a command or topic.
fn page(topic: &str) -> Option<&'static str> {
    Some(match topic {
        "mesh" => MESH,
        "2d" => TWO_D,
        "blocks" => BLOCKS,
        "heal" => HEAL,
        "flow" => FLOW,
        "section" => SECTION,
        "motion" => MOTION,
        "porous" => POROUS,
        "mcp" => mesh_mcp::USAGE,
        "commands" | "call" | "run" | "diag" | "info" => TOOLS,
        "output" => OUTPUT,
        "box" | "inspect" | "generate" | "check" | "report" | "export" => BOX,
        _ => return None,
    })
}

/// The help a command line asks for, if it does: `--help`, `-h` anywhere,
/// or `help` with a topic.
pub fn asked(args: &[OsString]) -> Option<Result<&'static str, Diagnostic>> {
    let is_flag = |a: &OsString| a == "--help" || a == "-h";
    let topic = match args.first()? {
        a if a == "help" => args[1..].iter().find(|a| !is_flag(a)),
        a if args.iter().any(is_flag) => Some(a).filter(|a| !is_flag(a)),
        _ => return None,
    };
    let Some(topic) = topic else {
        return Some(Ok(OVERVIEW));
    };
    let topic = topic.to_string_lossy();
    Some(page(&topic).ok_or_else(|| unknown(&topic)))
}

fn unknown(command: &str) -> Diagnostic {
    Diagnostic::new("usage", format!("there is no command `{command}`"))
}

/// What is wrong with a command line that fits no command: the part that is
/// not known, or the forms there are.
pub fn wrong(args: &[OsString]) -> Diagnostic {
    let words: Vec<_> = args.iter().map(|a| a.to_string_lossy()).collect();
    let Some(command) = words.first() else {
        return Diagnostic::new("usage", "a command is missing");
    };
    let Some(page) = page(command).filter(|_| !matches!(&**command, "2d" | "blocks" | "box"))
    else {
        return unknown(command);
    };
    let known = |flag: &str| {
        page.split(|c: char| !(c.is_ascii_alphanumeric() || c == '-'))
            .any(|word| word == flag)
    };
    let odd = words[1..].iter().find(|w| w.starts_with("--") && !known(w));
    let mut d = Diagnostic::new(
        "usage",
        match odd {
            Some(flag) => format!("`kofl {command}` has no option {flag}"),
            None => format!(
                "the arguments do not fit `kofl {command}`. It is used like this:\n{}",
                forms(page, command, words.get(1).map(|w| &**w))
            ),
        },
    );
    d.fix = Some(fix(command));
    d
}

/// The lines of a page that show a command, those of its verb when it is
/// one of them.
fn forms(page: &str, command: &str, verb: Option<&str>) -> String {
    let of = |start: String| -> Vec<&str> {
        page.lines()
            .skip_while(|l| !l.starts_with("Usage:"))
            .take_while(|l| !l.is_empty())
            .filter(|l| format!("{} ", l.trim()).starts_with(&start))
            .collect()
    };
    let verb = verb.map(|v| of(format!("kofl {command} {v} ")));
    verb.filter(|l| !l.is_empty())
        .unwrap_or_else(|| of(format!("kofl {command} ")))
        .join("\n")
}

fn fix(command: &str) -> &'static str {
    match command {
        "mesh" => "Run `kofl mesh --help`.",
        "heal" => "Run `kofl heal --help`.",
        "flow" => "Run `kofl flow --help`.",
        "section" => "Run `kofl section --help`.",
        "motion" => "Run `kofl motion --help`.",
        "porous" => "Run `kofl porous --help`.",
        "commands" | "call" | "run" | "diag" | "info" => "Run `kofl call --help`.",
        "inspect" | "generate" | "check" | "report" | "export" => "Run `kofl help box`.",
        _ => "Run `kofl --help`.",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOPICS: [&str; 12] = [
        "mesh", "2d", "blocks", "heal", "flow", "section", "motion", "porous", "mcp", "call",
        "output", "box",
    ];

    /// Keep rule: a page stays readable in a terminal of 80 columns, and
    /// the overview on one screen; it had grown to 130 lines of prose up
    /// to 126 wide.
    #[test]
    fn pages_fit_the_terminal() {
        let pages = TOPICS.map(|t| page(t).unwrap());
        for p in pages.iter().chain([&OVERVIEW]) {
            for line in p.lines() {
                assert!(line.chars().count() <= 80, "{line}");
            }
        }
        assert!(OVERVIEW.lines().count() <= 45);
    }

    /// Keep rule: an option added to the parser is on a page; nothing else
    /// compares the two.
    #[test]
    fn every_option_of_the_parser_is_on_a_page() {
        let pages = TOPICS.map(|t| page(t).unwrap()).concat() + OVERVIEW;
        let words: Vec<&str> = pages
            .split(|c: char| !(c.is_ascii_alphanumeric() || c == '-'))
            .collect();
        let parser = include_str!("lib.rs");
        let options = parser.split('"').filter(|s| {
            s.len() > 2
                && s.starts_with("--")
                && s[2..].chars().all(|c| c.is_ascii_lowercase() || c == '-')
        });
        let mut seen = 0;
        for option in options {
            assert!(words.contains(&option), "{option} is on no help page");
            seen += 1;
        }
        assert!(seen > 40, "{seen}");
    }
}
