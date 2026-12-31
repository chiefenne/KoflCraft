//! The command line of KoflCraft (`kofl`, and `mesh-cli` with the same
//! commands until it is retired). Every command builds the input of one
//! tool of the registry (`mesh-tools`, AG-12) and calls it; nothing here
//! reaches the engine directly.
//!
//! The classic commands (`generate`, `export`, …) print the tool's result
//! as before, and on failure an error object on standard error. `kofl call`
//! prints the whole result envelope (`koflcraft.tool-result`). In a
//! terminal both are short text instead ([`text`]); `--json` and `--text`
//! choose, wherever the output goes.

mod text;

use std::ffi::OsString;
use std::io::{self, IsTerminal, Read, Write};
use std::path::Path;
use std::process::ExitCode;
use std::sync::OnceLock;

use mesh_tools::{Context, Diagnostic, Envelope, Journal, call_journaled};
use serde_json::{Value, json};

const USAGE: &str = "Usage: kofl [--journal FILE] [--check] COMMAND [--json|--text]
  kofl commands [--markdown]
  kofl call TOOL_ID [--input FILE|-]
  kofl run --script JOURNAL [--keep-going]
  kofl mcp --read-root DIR --write-root DIR [--journal FILE]
  kofl diag codes
  kofl info
  kofl mesh GEOMETRY.stl|.step|.flow.toml|TOPOLOGY.json|PART.section.json|PLAN/blocks.json NEW_OUTPUT_DIR
            [--settings FILE] [--patches FILE] [--dimension 2d|3d] [--cells triangles|quads]
            [--level coarse|medium|fine] [--mesher polyhedral|auto|block]
            [--min-size X] [--max-size X] [--units mm|cm|m|in] [--handoff vtu|vtkhdf] [--paraview] [--gmsh]
            [--resolution coarse|normal|fine] [--space NAME] [--plan] [--confirm]
            [--overwrite]
  kofl section propose PART.step|.stl NEW_FILE.section.json [--units mm|cm|m|in]
  kofl section set FILE.section.json NEW_FILE.section.json [--rename OLD=NEW]... [--role NAME=ROLE]...
            [--moving NAME]... [--fixed NAME]... [--join NEW=A,B,...]... [--split NAME]... [--pick NAME=X,Y]...
  kofl section set-blocks PLAN/blocks.json NEW_PLAN_DIR [--cells NUMBER=ALONGxACROSS]... [--move NUMBER=X,Y]...
            [--split NUMBER=across|along[:SHARE]]... [--split-row NUMBER=across|along[:SHARE]]...
            [--delete NUMBER]... [--settings FILE]
  kofl heal SURFACE.stl|.vtkhdf [NEW_FILE.vtkhdf|.stl [--all]] [--patches FILE]
            [--weld-tol X] [--cell-size X]
  kofl inspect CONFIG.json
  kofl generate CONFIG.json ARTIFACT.json
  kofl check ARTIFACT.json
  kofl report ARTIFACT.json
  kofl export ARTIFACT.json vtu|gmsh|gmsh-2.2|foehncraft|foehncraft-vtkhdf OUTPUT
  kofl export ARTIFACT.json openfoam NEW_OUTPUT_DIR
  kofl motion build CONFIG.json NEW_OUTPUT_DIR [--work NEW_WORK_DIR]
  kofl motion check BUNDLE_DIR
  kofl motion transfer OLD_MESH NEW_MESH NEW_OUTPUT_DIR [--back] [--thickness M] [--closure LIMIT]
  kofl flow find PART.step [--part NAME]... [--edge N|--face N] [--near X,Y,Z]
            [--gaps ask|close|keep] [--gap-limit X]
  kofl flow propose PART.step [NEW_FILE.flow.toml] [--part NAME]... [--resolution coarse|normal|fine]
            [--gaps ask|close|keep] [--gap-limit X] [--solids]
  kofl flow check PART.flow.toml
  kofl porous new tpms|honeycomb OUTPUT.toml
  kofl porous inspect STRUCTURE.toml
  kofl porous cell STRUCTURE.toml OUTPUT.stl [--zone NAME] [--cells N|NX,NY,NZ]
            [--resolution N] [--length X] [--report REPORT.toml]
  kofl porous house STRUCTURE.toml HOUSING.stl|HOUSING.step OUTPUT.toml
            [--units mm|cm|m|in] [--kind solid|flow] [--wall X]
  kofl porous grade STRUCTURE.toml OUTPUT.toml [--zone NAME] [--around N]
            [--wall AXIS=A..B:F..G[:smooth]]... [--wall-formula TEXT]
            [--cell AXIS=A..B:F..G[:smooth]]... [--cell-formula TEXT]
            [--blend TYPE:AXIS=A..B]
  kofl porous body STRUCTURE.toml OUTPUT.stl [--zone NAME] [--resolution N]
            [--report REPORT.toml]

`kofl mesh` builds every mesh from a geometry and a settings file
(`koflcraft.mesh-settings`, every key optional; see docs/mesh.md) and
writes the solver mesh, report.json, mesh-evidence.json and the
settings it used (every choice filled in) as settings.json; --paraview
and --gmsh add the viewer files. `--resolution` says how finely the
faces of a STEP file are cut into the start mesh the mesher reads the
curvature from (own values: `resolution` in the settings file).
`kofl flow propose` writes the flow space of the parts in a STEP file
(by default all it shows, taken together) as a file to read and correct:
the openings, the gaps between the parts to close or to keep, and the
solid parts. `--space` names the one space to mesh where it holds
several, as the air side and the water side of a heat exchanger.
`--mesher auto` puts hexahedra where a
sweep fits and polyhedra in the rest (polyhedral everywhere, with the
reason, when that fails); it writes its plan (plan.svg, plan.json and
mesher.regions in settings.json) beside the mesh, and `--plan` writes
only the plan. A block topology (`block.template` writes one) as the
geometry is meshed by the block mesher (mesher.block: the grid
algorithm, the variational smoother by default); its cell counts and
patches are set in the topology with the `block.*` tools.
`kofl mesh PART.stl PLAN_DIR --mesher block --plan` proposes the blocks
of a part (automatic rough blocking): it writes blocks.json (the
proposal), blocks.svg (the block edges on the part, a line per region)
and proposal.json, and no mesh. Look at the picture; then
`kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm` confirms the
proposal and grids it. Without --confirm a proposal is refused.
A 2D part is meshed in 2D: a STEP file or a bare STL that is one section
of a constant thickness, thinner than its section is wide, gets
triangles with quad layers at its walls, pushed through the thickness
(one layer of cells with a symmetry plane on either side unless
mesh2d.extrude says otherwise). The answer says so; `--dimension 3d`
meshes the part in 3D, `--dimension 2d` the section of a thicker part.
`--cells quads` makes quads only in a 2D part: quad layers at the walls
and blocks along the centre lines of the rest, hexahedra over the
thickness. A place where a block fails gets free quads between the
blocks that stay; the report lists these places with the reason and
mesh.svg shows them in orange (the key mesh2d.quads set to free in the
settings asks for free quads everywhere).
`kofl mesh PART PLAN_DIR --cells quads --plan` shows these blocks before
a mesh is made: it writes blocks.svg (the picture to open: the edges of
the blocks, their cells, the places with free quads), blocks.json,
section.json and settings.json, and no mesh. Then
`kofl mesh PART MESH_DIR --settings PLAN_DIR/settings.json` meshes
exactly the blocks shown. The picture shows two layouts, blocks from the
centre lines (used unless you pick) and from the cross field, and the
answer gives the numbers of both and names the better one; the key
mesh2d.layout in settings.json (centre_lines or cross_field) picks.
The names of the boundaries are proposed (inlet, outlet, walls, vane_1
...); `kofl section propose` writes them as a section file with a
picture to look at first, `kofl section set` renames them, sets roles
(wall, inlet, outlet, symmetry), marks moving bodies, joins, splits and
picks edges, and `kofl mesh FILE.section.json OUT` meshes the result.
`kofl heal SURFACE` lists what is wrong with a surface: holes, crossing
or duplicate triangles, wrong winding, loose pieces. With a new file it
does the safe repairs there (near points joined, duplicates out, wound
outward), with `--all` every default repair (fins and small loose pieces
removed, holes filled, crossings cut). `kofl mesh` does the safe repairs
itself when a surface needs them, and says so.
`inspect`, `generate`, `check`, `report` and `export` are the M1 box
reference of the acceptance run.
A bundle hands its mesh to FoehnCraft as the blocked binary
foehncraft.vtkhdf; `--handoff vtu` writes foehncraft.vtu instead.
`--check` prints the estimate of a build command (`mesh.estimate`:
cells, memory, output, files) instead of running it.
`kofl motion build` writes a motion bundle (the meshes of one cycle
of a moving piston or valve, with node weights and hand-over files;
docs/motion-bundle.md) and `kofl motion check` replays one from its
files (`motion.build`, `motion.check`). With case stl the
build plans the meshes itself: it moves the STL with the bodies,
meshes it with `kofl mesh` where the plan needs a mesh and keeps the
moved STLs, their meshes and plan.json in NEW_OUTPUT_DIR-plan
(`--work` names another directory). `kofl motion transfer` writes
the hand-over between two meshes of the same domain (overlap volume
and centroid of every pair of cells, `motion.transfer`); `--back` adds
the way back, `--thickness` extrudes 2D SU2 meshes, `--closure` sets the
limit of the closure measures.
`kofl porous grade` makes walls and cells change across the part:
`--wall z=0..30:2..1` lets the wall go from twice to once its thickness
between z = 0 and z = 30 (axes x, y, z and r), `--cell` the same for the
cells along that axis; `porous.grade` takes every other curve.
Boundary patches are defined with the `patch.*` tools through
`kofl call` (see docs/m2-stl.md); `--patches` meshes with their map.
In a terminal a command prints a short text; the numbers are in the files
it writes. `--json` prints the whole result as JSON, which a pipe or a
file gets anyway; `--text` gives them the text too.
`--journal FILE` (or `KOFL_JOURNAL`) appends every tool call to a
journal that `kofl run --script` replays. `mesh-cli` accepts the same
commands.";

/// What a command line asks for.
enum Request {
    /// A tool call whose result is printed as the classic commands did.
    Classic(&'static str, Value),
    /// `kofl call`: print the envelope.
    Call(String, Value),
    /// Text to print as it is.
    Text(String),
}

/// `--json` (`Some(false)`: `--text`), or what the output goes to.
static JSON: OnceLock<Option<bool>> = OnceLock::new();

/// Whether to print text rather than JSON to an output.
fn as_text(terminal: bool) -> bool {
    match JSON.get().copied().flatten() {
        Some(json) => !json,
        None => terminal,
    }
}

pub fn main(program: &str) -> ExitCode {
    let mut args: Vec<OsString> = std::env::args_os().skip(1).collect();
    let mut json_flag = None;
    args.retain(|a| match a.to_str() {
        Some("--json") => {
            json_flag = Some(true);
            false
        }
        Some("--text") => {
            json_flag = Some(false);
            false
        }
        _ => true,
    });
    let _ = JSON.set(json_flag);
    let mut journal_flag = None;
    if args.len() >= 2 && args[0] == "--journal" {
        journal_flag = Some(std::path::PathBuf::from(args.remove(1)));
        args.remove(0);
    }
    let mut check = false;
    if args.first().is_some_and(|a| a == "--check") {
        check = true;
        args.remove(0);
    }
    if args.first().is_some_and(|a| a == "mcp") {
        let mut rest = args.split_off(1);
        if let Some(j) = journal_flag {
            rest.extend([OsString::from("--journal"), j.into_os_string()]);
        }
        return mesh_mcp::main(rest);
    }
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{}", USAGE.replace("kofl ", &format!("{program} ")));
        return ExitCode::SUCCESS;
    }
    mesh_tools::show_progress_on_stderr();
    let ctx = Context::cli();
    let journal = match Journal::from_env(journal_flag.as_deref()) {
        None => None,
        Some(Ok(j)) => Some(j),
        Some(Err(e)) => return fail(&Diagnostic::new("journal_failed", e)),
    };
    let journal = journal.as_ref();
    let request = parse(&args).map(|r| match (check, r) {
        (true, Request::Classic(id, input)) => {
            Request::Classic("mesh.estimate", json!({ "tool": id, "input": input }))
        }
        (true, Request::Call(id, input)) => Request::Call(
            "mesh.estimate".into(),
            json!({ "tool": id, "input": input }),
        ),
        (_, r) => r,
    });
    match request {
        Err(d) => fail(&d),
        Ok(Request::Text(text)) => {
            print!("{text}");
            ExitCode::SUCCESS
        }
        Ok(Request::Call(id, input)) => {
            let envelope = call_journaled(&id, input, &ctx, journal);
            if as_text(io::stdout().is_terminal()) {
                // a failed check comes with its report
                if !envelope.ok() && !envelope.result.is_null() {
                    println!("{}\n", text::result(&envelope));
                }
                return classic(envelope);
            }
            if let Err(e) = print_json(&envelope) {
                return fail(&Diagnostic::io(e));
            }
            if envelope.ok() {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(envelope.exit_code.clamp(1, 255) as u8)
            }
        }
        Ok(Request::Classic(id, input)) => classic(call_journaled(id, input, &ctx, journal)),
    }
}

fn classic(envelope: Envelope) -> ExitCode {
    if let Some(d) = envelope.diagnostics.first().filter(|_| !envelope.ok()) {
        return fail(d);
    }
    for d in &envelope.diagnostics {
        eprintln!("warning: {d}");
    }
    if as_text(io::stdout().is_terminal()) {
        println!("{}", text::result(&envelope));
        return ExitCode::SUCCESS;
    }
    match print_json(&envelope.result) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => fail(&Diagnostic::io(e)),
    }
}

fn print_json(value: &impl serde::Serialize) -> io::Result<()> {
    let mut out = io::stdout().lock();
    serde_json::to_writer_pretty(&mut out, value)?;
    writeln!(out)
}

/// The classic error object: `code` is the snake-case name scripts read,
/// `diagnostic` the registered code (AG-18).
fn fail(d: &Diagnostic) -> ExitCode {
    if as_text(io::stderr().is_terminal()) {
        eprintln!("{}", text::error(d));
        return ExitCode::FAILURE;
    }
    let mut error = json!({ "code": d.name, "diagnostic": d.code, "message": d.message });
    if let Some(path) = &d.path {
        error["path"] = json!(path);
    }
    if let Some(fix) = d.fix {
        error["fix"] = json!(fix);
    }
    eprintln!("{}", json!({ "schema_version": 1, "error": error }));
    ExitCode::FAILURE
}

fn usage() -> Diagnostic {
    Diagnostic::new("usage", USAGE)
}

fn text(arg: &OsString) -> Result<&str, Diagnostic> {
    arg.to_str()
        .ok_or_else(|| Diagnostic::new("invalid_path", "arguments must be UTF-8"))
}

fn read_json(path: &OsString) -> Result<Value, Diagnostic> {
    let p = Path::new(path);
    let bytes = std::fs::read(p).map_err(|e| Diagnostic::io(e).with_path(p.display()))?;
    serde_json::from_slice(&bytes)
        .map_err(|e| Diagnostic::new("invalid_json", e).with_path(p.display()))
}

fn parse(args: &[OsString]) -> Result<Request, Diagnostic> {
    use Request::Classic as C;
    let Some(command) = args.first().map(text).transpose()? else {
        return Err(usage());
    };
    let rest = &args[1..];
    let request = match (command, rest) {
        ("commands", []) if as_text(io::stdout().is_terminal()) => {
            Request::Text(format!("{}\n", text::commands(&mesh_tools::catalogue())))
        }
        ("commands", []) => Request::Text(format!(
            "{}\n",
            serde_json::to_string_pretty(&mesh_tools::catalogue()).unwrap_or_default()
        )),
        ("commands", [flag]) if flag == "--markdown" => Request::Text(mesh_tools::markdown()),
        ("diag", [what]) if what == "codes" => Request::Call("diag.codes".into(), json!({})),
        ("info", []) => Request::Call("system.info".into(), json!({})),
        ("call", [id]) => Request::Call(text(id)?.into(), json!({})),
        ("call", [id, flag, file]) if flag == "--input" => {
            let input = if file == "-" {
                let mut s = String::new();
                io::stdin()
                    .read_to_string(&mut s)
                    .map_err(Diagnostic::io)?;
                serde_json::from_str(&s).map_err(|e| Diagnostic::new("invalid_json", e))?
            } else {
                read_json(file)?
            };
            Request::Call(text(id)?.into(), input)
        }
        ("run", [flag, script]) if flag == "--script" => {
            Request::Call("journal.replay".into(), json!({ "script": text(script)? }))
        }
        ("run", [flag, script, keep]) if flag == "--script" && keep == "--keep-going" => {
            Request::Call(
                "journal.replay".into(),
                json!({ "script": text(script)?, "keep_going": true }),
            )
        }
        ("mesh", [geometry, output, flags @ ..]) => {
            C("mesh.build", mesh_input(geometry, output, flags)?)
        }
        ("heal", [surface, rest @ ..]) => {
            let (id, input) = heal_input(surface, rest)?;
            C(id, input)
        }
        ("section", [verb, geometry, output, flags @ ..]) if verb == "propose" => {
            let mut input = json!({ "geometry": text(geometry)?, "output": text(output)? });
            match flags {
                [] => {}
                [flag, units] if flag == "--units" => input["units"] = json!(text(units)?),
                _ => return Err(usage()),
            }
            C("section.propose", input)
        }
        ("section", [verb, section, output, flags @ ..]) if verb == "set" => {
            C("section.set", section_set_input(section, output, flags)?)
        }
        ("section", [verb, blocks, output, flags @ ..]) if verb == "set-blocks" => C(
            "section.set_blocks",
            set_blocks_input(blocks, output, flags)?,
        ),
        ("inspect", [config]) => C("domain.inspect", json!({ "config": read_json(config)? })),
        ("generate", [config, artifact]) => C(
            "mesh.generate",
            json!({ "config": read_json(config)?, "artifact": text(artifact)? }),
        ),
        ("check", [artifact]) => C("mesh.check", json!({ "artifact": text(artifact)? })),
        ("report", [artifact]) => C("mesh.report", json!({ "artifact": text(artifact)? })),
        ("export", [artifact, format, output]) => C(
            "mesh.export",
            json!({ "artifact": text(artifact)?, "format": text(format)?, "output": text(output)? }),
        ),
        ("motion", [verb, config, output]) if verb == "build" => C(
            "motion.build",
            json!({ "config": read_json(config)?, "output": text(output)? }),
        ),
        ("motion", [verb, config, output, flag, work]) if verb == "build" && flag == "--work" => C(
            "motion.build",
            json!({ "config": read_json(config)?, "output": text(output)?, "work": text(work)? }),
        ),
        ("motion", [verb, bundle]) if verb == "check" => {
            C("motion.check", json!({ "bundle": text(bundle)? }))
        }
        ("motion", [verb, old, new, output, flags @ ..]) if verb == "transfer" => {
            C("motion.transfer", transfer_input(old, new, output, flags)?)
        }
        ("flow", [verb, step, flags @ ..]) if verb == "find" => {
            C("flow.find", flow_find_input(step, flags)?)
        }
        ("flow", [verb, step, rest @ ..]) if verb == "propose" => {
            C("flow.propose", flow_propose_input(step, rest)?)
        }
        ("flow", [verb, flow]) if verb == "check" => {
            C("flow.check", json!({ "flow": text(flow)? }))
        }
        ("porous", [verb, family, output]) if verb == "new" => C(
            "porous.new",
            json!({ "family": text(family)?, "output": text(output)? }),
        ),
        ("porous", [verb, structure]) if verb == "inspect" => {
            C("porous.inspect", json!({ "structure": text(structure)? }))
        }
        ("porous", [verb, structure, output, flags @ ..]) if verb == "cell" => {
            C("porous.cell", porous_cell_input(structure, output, flags)?)
        }
        ("porous", [verb, structure, output, flags @ ..]) if verb == "body" => {
            // The flags of `cell` without --cells and --length, which the
            // tool refuses.
            C("porous.body", porous_cell_input(structure, output, flags)?)
        }
        ("porous", [verb, structure, output, flags @ ..]) if verb == "grade" => C(
            "porous.grade",
            porous_grade_input(structure, output, flags)?,
        ),
        ("porous", [verb, structure, housing, output, flags @ ..]) if verb == "house" => C(
            "porous.house",
            porous_house_input(structure, housing, output, flags)?,
        ),
        _ => return Err(usage()),
    };
    Ok(request)
}

/// `heal.check` for `kofl heal SURFACE`, `heal.repair` with a new file.
fn heal_input(surface: &OsString, rest: &[OsString]) -> Result<(&'static str, Value), Diagnostic> {
    let mut input = json!({ "surface": text(surface)? });
    let mut id = "heal.check";
    let mut rest = rest;
    if let [output, tail @ ..] = rest
        && !text(output)?.starts_with("--")
    {
        id = "heal.repair";
        input["output"] = json!(text(output)?);
        rest = tail;
    }
    while let [flag, tail @ ..] = rest {
        match (text(flag)?, tail) {
            ("--all", _) if id == "heal.repair" => {
                input["repairs"] = json!("all");
                rest = tail;
            }
            ("--patches", [value, tail @ ..]) => {
                input["patches"] = json!(text(value)?);
                rest = tail;
            }
            (key @ ("--weld-tol" | "--cell-size"), [value, tail @ ..]) => {
                input[key[2..].replace('-', "_")] = json!(length(text(value)?)?);
                rest = tail;
            }
            _ => return Err(usage()),
        }
    }
    Ok((id, input))
}

/// A flag `kofl flow find` and `kofl flow propose` share: the parts, and
/// the gaps between them. False when it is none of them.
fn flow_parts_flag(input: &mut Value, flag: &str, value: &str) -> Result<bool, Diagnostic> {
    match flag {
        "--part" => match &mut input["parts"] {
            Value::Array(parts) => parts.push(json!(value)),
            none => *none = json!([value]),
        },
        "--gaps" => input["gaps"] = json!(value),
        "--gap-limit" => input["gap_limit"] = json!(length(value)?),
        _ => return Ok(false),
    }
    Ok(true)
}

fn length(value: &str) -> Result<f64, Diagnostic> {
    value
        .parse::<f64>()
        .map_err(|_| Diagnostic::new("invalid_arguments", format!("{value} is not a number")))
}

/// The input of `flow.find` from `kofl flow find STEP [--part NAME]...
/// [--edge N|--face N] [--near X,Y,Z] [--gaps G] [--gap-limit X]`.
fn flow_find_input(step: &OsString, flags: &[OsString]) -> Result<Value, Diagnostic> {
    let mut input = json!({ "step": text(step)? });
    let mut rest = flags;
    while let [flag, value, tail @ ..] = rest {
        let value = text(value)?;
        match text(flag)? {
            key @ ("--edge" | "--face") => {
                input[&key[2..]] = json!(value.parse::<usize>().map_err(|_| usage())?);
            }
            "--near" => {
                let near = value
                    .split(',')
                    .map(length)
                    .collect::<Result<Vec<_>, _>>()?;
                input["near"] = json!(near);
            }
            flag if flow_parts_flag(&mut input, flag, value)? => {}
            _ => return Err(usage()),
        }
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(usage());
    }
    Ok(input)
}

/// The input of `flow.propose` from `kofl flow propose STEP [OUTPUT]
/// [--part NAME]... [--resolution R] [--gaps G] [--gap-limit X] [--solids]`:
/// without an output the file gets the name of the STEP file.
fn flow_propose_input(step: &OsString, rest: &[OsString]) -> Result<Value, Diagnostic> {
    let step = text(step)?;
    let mut input = json!({ "step": step });
    // --solids stands alone: the solid rows of the file say meshed
    let solids = |a: &&OsString| a.to_str() == Some("--solids");
    if rest.iter().any(|a| solids(&a)) {
        input["solids"] = json!(true);
    }
    let rest: Vec<OsString> = rest.iter().filter(|a| !solids(a)).cloned().collect();
    let mut rest = &rest[..];
    if let [output, tail @ ..] = rest
        && !text(output)?.starts_with("--")
    {
        input["output"] = json!(text(output)?);
        rest = tail;
    } else {
        let stem = Path::new(step).with_extension("flow.toml");
        input["output"] = json!(stem.to_string_lossy());
    }
    while let [flag, value, tail @ ..] = rest {
        let value = text(value)?;
        match text(flag)? {
            "--resolution" => input["resolution"] = json!({ "preset": value }),
            flag if flow_parts_flag(&mut input, flag, value)? => {}
            _ => return Err(usage()),
        }
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(usage());
    }
    Ok(input)
}

/// The input of `porous.cell` from `kofl porous cell STRUCTURE OUT.stl
/// [--zone NAME] [--cells N|NX,NY,NZ] [--resolution N] [--length X]
/// [--report FILE]`.
fn porous_cell_input(
    structure: &OsString,
    output: &OsString,
    flags: &[OsString],
) -> Result<Value, Diagnostic> {
    let mut input = json!({ "structure": text(structure)?, "output": text(output)? });
    let mut rest = flags;
    while let [flag, value, tail @ ..] = rest {
        let value = text(value)?;
        let whole = |v: &str| {
            v.parse::<u64>().map_err(|_| {
                Diagnostic::new("invalid_arguments", format!("{v} is not a whole number"))
            })
        };
        match text(flag)? {
            "--zone" => input["zone"] = json!(value),
            "--report" => input["report"] = json!(value),
            "--resolution" => input["resolution"] = json!(whole(value)?),
            "--length" => {
                let v = value.parse::<f64>().map_err(|_| {
                    Diagnostic::new("invalid_arguments", format!("{value} is not a number"))
                })?;
                input["length"] = json!(v);
            }
            "--cells" => {
                let parts = value.split(',').map(whole).collect::<Result<Vec<_>, _>>()?;
                input["cells"] = match parts.as_slice() {
                    [n] => json!(n),
                    [_, _, _] => json!(parts),
                    _ => return Err(usage()),
                };
            }
            _ => return Err(usage()),
        }
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(usage());
    }
    Ok(input)
}

/// The input of `porous.grade` from `kofl porous grade STRUCTURE OUTPUT
/// [--zone NAME] [--around N] [--wall CURVE]... [--wall-formula TEXT]
/// [--cell CURVE]... [--cell-formula TEXT] [--blend TYPE:AXIS=A..B]`.
fn porous_grade_input(
    structure: &OsString,
    output: &OsString,
    flags: &[OsString],
) -> Result<Value, Diagnostic> {
    let mut input = json!({ "structure": text(structure)?, "output": text(output)? });
    let mut rest = flags;
    while let [flag, value, tail @ ..] = rest {
        let value = text(value)?;
        match text(flag)? {
            "--zone" => input["zone"] = json!(value),
            "--around" => {
                input["around"] = json!(value.parse::<u64>().map_err(|_| {
                    Diagnostic::new(
                        "invalid_arguments",
                        format!("{value} is not a whole number"),
                    )
                })?);
            }
            flag @ ("--wall" | "--cell") => {
                let (axis, curve) = curve(value)?;
                let of = if flag == "--wall" {
                    "thickness"
                } else {
                    "cell"
                };
                input[of][axis] = curve;
            }
            "--wall-formula" => input["thickness"]["formula"] = json!(value),
            "--cell-formula" => input["cell"]["formula"] = json!(value),
            "--blend" => {
                let (kind, over) = value.split_once(':').ok_or_else(usage)?;
                let typed = format!("{over}:0..1:smooth");
                let (axis, curve) = curve(&typed)?;
                input["blend"] = json!({ "type": kind, "weight": {} });
                input["blend"]["weight"][axis] = curve;
            }
            _ => return Err(usage()),
        }
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(usage());
    }
    Ok(input)
}

/// A profile typed as `z=0..30:2..1` or `z=0..30:2..1:smooth`: the axis,
/// and the curve from 2 at z = 0 to 1 at z = 30.
fn curve(typed: &str) -> Result<(&str, Value), Diagnostic> {
    let wrong = || {
        Diagnostic::new(
            "invalid_arguments",
            format!("{typed} is not a curve such as z=0..30:2..1 or r=0..20:1..0.5:smooth"),
        )
    };
    let (axis, rest) = typed.split_once('=').ok_or_else(wrong)?;
    let mut parts = rest.split(':');
    let mut pair = || {
        let (a, b) = parts.next()?.split_once("..")?;
        Some((a.trim().parse::<f64>().ok()?, b.trim().parse::<f64>().ok()?))
    };
    let over = pair().ok_or_else(wrong)?;
    let to = pair().ok_or_else(wrong)?;
    let kind = parts.next().unwrap_or("linear");
    if !matches!(axis, "x" | "y" | "z" | "r")
        || !matches!(kind, "linear" | "smooth")
        || parts.next().is_some()
    {
        return Err(wrong());
    }
    let curve = json!({ "kind": kind, "over": [over.0, over.1], "from": to.0, "to": to.1 });
    Ok((axis, curve))
}

/// The input of `porous.house` from `kofl porous house STRUCTURE HOUSING
/// OUTPUT [--units U] [--kind K] [--wall X]`.
fn porous_house_input(
    structure: &OsString,
    housing: &OsString,
    output: &OsString,
    flags: &[OsString],
) -> Result<Value, Diagnostic> {
    let mut input = json!({ "structure": text(structure)?, "housing": text(housing)?,
        "output": text(output)? });
    let mut rest = flags;
    while let [flag, value, tail @ ..] = rest {
        let value = text(value)?;
        match text(flag)? {
            "--units" => input["units"] = json!(value),
            "--kind" => input["kind"] = json!(value),
            "--wall" => {
                let v = value.parse::<f64>().map_err(|_| {
                    Diagnostic::new("invalid_arguments", format!("{value} is not a number"))
                })?;
                input["wall"] = json!(v);
            }
            _ => return Err(usage()),
        }
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(usage());
    }
    Ok(input)
}

/// The input of `motion.transfer` from `kofl motion transfer OLD NEW OUT
/// [--back] [--thickness M] [--closure LIMIT]`.
fn transfer_input(
    old: &OsString,
    new: &OsString,
    output: &OsString,
    flags: &[OsString],
) -> Result<Value, Diagnostic> {
    let mut input = json!({ "old": text(old)?, "new": text(new)?, "output": text(output)? });
    let mut rest = flags;
    while let [flag, tail @ ..] = rest {
        let number = |v: Option<&OsString>| -> Result<f64, Diagnostic> {
            v.and_then(|v| v.to_str())
                .and_then(|v| v.parse::<f64>().ok())
                .filter(|v| v.is_finite())
                .ok_or_else(usage)
        };
        match flag.to_str() {
            Some("--back") => {
                input["back"] = json!(true);
                rest = tail;
            }
            Some(key @ ("--thickness" | "--closure")) => {
                input[&key[2..]] = json!(number(tail.first())?);
                rest = tail.get(1..).unwrap_or(&[]);
            }
            _ => return Err(usage()),
        }
    }
    Ok(input)
}

/// The input of `section.set` from `kofl section set IN OUT [flags]`: the
/// changes in the order of the flags.
fn section_set_input(
    section: &OsString,
    output: &OsString,
    flags: &[OsString],
) -> Result<Value, Diagnostic> {
    let mut changes = Vec::new();
    let mut rest = flags;
    while let [flag, value, tail @ ..] = rest {
        let (flag, value) = (text(flag)?, text(value)?);
        let pair = || {
            value.split_once('=').ok_or_else(|| {
                Diagnostic::new(
                    "invalid_arguments",
                    format!("{flag} takes NAME=VALUE, not {value}"),
                )
            })
        };
        changes.push(match flag {
            "--rename" => {
                let (from, to) = pair()?;
                json!({"rename": {"from": from, "to": to}})
            }
            "--role" => {
                let (name, role) = pair()?;
                json!({"role": {"name": name, "role": role}})
            }
            "--moving" => json!({"moving": {"name": value, "moving": true}}),
            "--fixed" => json!({"moving": {"name": value, "moving": false}}),
            "--join" => {
                let (to, names) = pair()?;
                json!({"join": {"names": names.split(',').collect::<Vec<_>>(), "to": to}})
            }
            "--split" => json!({"split": {"name": value}}),
            "--pick" => {
                let (to, at) = pair()?;
                let point: Vec<f64> = at
                    .split(',')
                    .map(|x| x.trim().parse::<f64>())
                    .collect::<Result<_, _>>()
                    .map_err(|_| {
                        Diagnostic::new(
                            "invalid_arguments",
                            format!("--pick takes NAME=X,Y, not {value}"),
                        )
                    })?;
                json!({"pick": {"at": point, "to": to}})
            }
            _ => return Err(usage()),
        });
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(usage());
    }
    Ok(json!({ "section": text(section)?, "output": text(output)?, "changes": changes }))
}

/// The input of `section.set_blocks` from `kofl section set-blocks IN OUT
/// [flags]`.
fn set_blocks_input(
    blocks: &OsString,
    output: &OsString,
    flags: &[OsString],
) -> Result<Value, Diagnostic> {
    let mut input = json!({ "blocks": text(blocks)?, "output": text(output)? });
    let mut changes = Vec::new();
    let mut rest = flags;
    while let [flag, value, tail @ ..] = rest {
        let (flag, value) = (text(flag)?, text(value)?);
        match flag {
            "--cells" => {
                let read = || {
                    let (block, cells) = value.split_once('=')?;
                    let (along, across) = cells.split_once(['x', 'X', '×'])?;
                    let number = |t: &str| t.trim().parse::<usize>().ok().filter(|&n| n > 0);
                    Some((number(block)?, [number(along)?, number(across)?]))
                };
                let (block, cells) = read().ok_or_else(|| {
                    Diagnostic::new(
                        "invalid_arguments",
                        format!(
                            "--cells takes NUMBER=ALONGxACROSS, such as 12=20x8 (block 12: 20 cells along its text in the picture, 8 across), not {value}"
                        ),
                    )
                })?;
                changes.push(json!({"cells": {"block": block, "cells": cells}}));
            }
            "--move" => {
                let read = || {
                    let (corner, by) = value.split_once('=')?;
                    let (x, y) = by.split_once(',')?;
                    let number = |t: &str| t.trim().parse::<f64>().ok().filter(|n| n.is_finite());
                    let corner = corner.trim().parse::<usize>().ok().filter(|&n| n > 0)?;
                    Some((corner, [number(x)?, number(y)?]))
                };
                let (corner, by) = read().ok_or_else(|| {
                    Diagnostic::new(
                        "invalid_arguments",
                        format!(
                            "--move takes NUMBER=X,Y, such as 17=2,-1 (corner 17, blue in the picture, by 2 in x and -1 in y, in the unit of the part), not {value}"
                        ),
                    )
                })?;
                changes.push(json!({"move": {"corner": corner, "by": by}}));
            }
            "--split" | "--split-row" => {
                let read = || {
                    let (block, how) = value.split_once('=')?;
                    let block = block.trim().parse::<usize>().ok().filter(|&n| n > 0)?;
                    let (line, at) = match how.split_once(':') {
                        Some((line, at)) => (line, Some(at.trim().parse::<f64>().ok()?)),
                        None => (how, None),
                    };
                    let line = Some(line.trim()).filter(|l| ["across", "along"].contains(l))?;
                    let mut split = json!({"block": block, "line": line});
                    if let Some(at) = at.filter(|a| a.is_finite()) {
                        split["at"] = json!(at);
                    }
                    if flag == "--split-row" {
                        split["row"] = json!(true);
                    }
                    Some(split)
                };
                let split = read().ok_or_else(|| {
                    Diagnostic::new(
                        "invalid_arguments",
                        format!(
                            "{flag} takes NUMBER=across or NUMBER=along, such as 12=across (block 12 is cut in two by a line across its text in the picture) or 12=across:0.3 (at 0.3 of its length), not {value}"
                        ),
                    )
                })?;
                changes.push(json!({ "split": split }));
            }
            "--delete" => {
                let block = value.trim().parse::<usize>().ok().filter(|&n| n > 0);
                let block = block.ok_or_else(|| {
                    Diagnostic::new(
                        "invalid_arguments",
                        format!("--delete takes the number of a block in the picture, not {value}"),
                    )
                })?;
                changes.push(json!({"delete": {"block": block}}));
            }
            "--settings" if input.get("settings").is_none() => input["settings"] = json!(value),
            _ => return Err(usage()),
        }
        rest = tail;
    }
    if !rest.is_empty() || changes.is_empty() {
        return Err(usage());
    }
    input["changes"] = json!(changes);
    Ok(input)
}

/// The input of `mesh.build` from `kofl mesh GEOMETRY OUT [flags]`.
fn mesh_input(
    geometry: &OsString,
    output: &OsString,
    flags: &[OsString],
) -> Result<Value, Diagnostic> {
    let mut input = json!({ "geometry": text(geometry)?, "output": text(output)? });
    let mut rest = flags;
    while let [flag, tail @ ..] = rest {
        let flag = text(flag)?;
        let (key, value, tail) = match (flag, tail) {
            ("--paraview", _) => ("paraview", json!(true), tail),
            ("--gmsh", _) => ("gmsh", json!(true), tail),
            ("--plan", _) => ("plan", json!(true), tail),
            ("--confirm", _) => ("confirm", json!(true), tail),
            ("--overwrite", _) => ("overwrite", json!(true), tail),
            (_, [value, tail @ ..]) => {
                let value = text(value)?;
                let number = || {
                    value.parse::<f64>().map(|v| json!(v)).map_err(|_| {
                        Diagnostic::new("invalid_arguments", format!("{value} is not a number"))
                    })
                };
                let (key, value) = match flag {
                    "--settings" => ("settings", json!(value)),
                    "--patches" => ("patches", json!(value)),
                    "--space" => ("space", json!(value)),
                    "--level" => ("level", json!(value)),
                    "--mesher" => ("mesher", json!(value)),
                    "--resolution" => ("resolution", json!({ "preset": value })),
                    "--min-size" => ("min_size", number()?),
                    "--max-size" => ("max_size", number()?),
                    "--units" => ("units", json!(value)),
                    "--handoff" => ("handoff", json!(value)),
                    "--dimension" => ("dimension", json!(value)),
                    "--cells" => ("cells", json!(value)),
                    _ => return Err(usage()),
                };
                (key, value, tail)
            }
            _ => return Err(usage()),
        };
        if input.get(key).is_some() {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!("{flag} given twice"),
            ));
        }
        input[key] = value;
        rest = tail;
    }
    Ok(input)
}
