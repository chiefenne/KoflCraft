//! The tool registry of KoflCraft (AG-12): every engine operation a front
//! end can call, with a stable dotted id, a contract version, input and
//! output JSON Schemas and an action kind. The command line (`kofl`,
//! `mesh-cli`) and the MCP server dispatch these ids and nothing else, and
//! every call ends in the same result envelope (`koflcraft.tool-result`).
//!
//! Conventions follow FoehnCraft (FC-07): ids `area.verb`, `system.*`,
//! `diag.codes`, `format`/`format_version` on every machine format,
//! diagnostic codes as `AREA000`.

mod block;
mod build;
mod connect;
pub mod context;
pub mod diag;
mod domain;
mod edge;
mod estimate;
mod flow;
mod grading;
mod heal;
pub mod journal;
mod markdown;
mod mesh;
mod motion;
mod output;
mod page;
mod patch;
mod porous;
mod propose;
mod regions;
mod schemas;
mod section;
mod shell;

use std::time::Instant;

use serde::Serialize;
use serde_json::{Value, json};

pub use context::{Context, Limits};
pub use diag::{CODES, Diagnostic};
pub use estimate::{ESTIMATE_FORMAT, EstimateInput};
pub use journal::{Journal, ReplayInput, call_journaled};
pub use markdown::markdown;
pub use mesh::{ArtifactInput, ConfigInput, ExportInput, GenerateInput, ReportInput};
pub use motion::MOTION_RESULT_FORMAT;

pub const RESULT_FORMAT: &str = "koflcraft.tool-result";
pub const CATALOGUE_FORMAT: &str = "koflcraft.tool-catalogue";
pub const FORMAT_VERSION: &str = "1.0";

/// What a tool does to the world (AG-12, AG-15).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Action {
    /// Reads files and computes.
    Read,
    /// Writes new files.
    WriteFiles,
    /// Starts a mesh build (and writes its files).
    StartBuild,
}

type RunFn = fn(Value, &Context) -> mesh::Run;

/// One registered tool.
pub struct Tool {
    pub id: &'static str,
    pub version: u32,
    pub action: Action,
    pub summary: &'static str,
    /// The name the tool had in `mesh-mcp` before the registry.
    pub legacy_name: Option<&'static str>,
    /// Input fields that name files the call writes (AG-15 effects).
    pub outputs: &'static [&'static str],
    input_schema: fn() -> Value,
    output_schema: fn() -> Value,
    run: RunFn,
}

impl Tool {
    pub fn input_schema(&self) -> Value {
        (self.input_schema)()
    }

    pub fn output_schema(&self) -> Value {
        (self.output_schema)()
    }

    /// The files a call with `input` would create, before it runs.
    pub fn effects(&self, input: &Value) -> Vec<String> {
        let mut files: Vec<String> = self
            .outputs
            .iter()
            .filter_map(|f| input[*f].as_str().map(str::to_string))
            .collect();
        // the work directory of an STL case is written also when not named
        if self.id == "motion.build"
            && input["config"]["case"] == "stl"
            && input["work"].is_null()
            && let Some(output) = input["output"].as_str()
        {
            files.push(motion::work_dir(output, None));
        }
        // the picture of a section is written beside it
        if matches!(self.id, "section.propose" | "section.set")
            && let Some(output) = input["output"].as_str()
        {
            files.push(section::picture_path(output));
        }
        // a polyhedral run that fails leaves its run report beside the
        // output directory (HEAL-10)
        if self.id == "mesh.build"
            && input["geometry"]
                .as_str()
                .is_some_and(|g| !g.to_ascii_lowercase().ends_with(".json"))
            && let Some(output) = input["output"].as_str()
        {
            files.push(format!("{}.report.toml", output.trim_end_matches('/')));
        }
        files
    }
}

fn no_input() -> Value {
    schemas::input(json!({}), &[])
}

macro_rules! out {
    ($name:literal) => {{
        fn f() -> Value {
            schemas::output_schema($name)
        }
        f
    }};
}

/// Every tool, in catalogue order.
pub static TOOLS: &[Tool] = &[
    Tool {
        id: "system.info",
        version: 1,
        action: Action::Read,
        summary: "Version, commit, platform and features of this build.",
        legacy_name: None,
        outputs: &[],
        input_schema: no_input,
        output_schema: || {
            schemas::object_schema(json!({
                "format": {"const": "koflcraft.info"}, "format_version": {"type": "string"},
                "version": {"type": "string"}, "commit": {"type": "string"},
                "platform": {"type": "string"}, "debug_assertions": {"type": "boolean"}
            }))
        },
        run: |_, _| Ok(system_info()),
    },
    Tool {
        id: "system.commands",
        version: 1,
        action: Action::Read,
        summary: "The catalogue of every tool with its input and output schemas.",
        legacy_name: None,
        outputs: &[],
        input_schema: no_input,
        output_schema: || json!({"type": "object", "description": "`koflcraft.tool-catalogue`"}),
        run: |_, _| Ok(catalogue()),
    },
    Tool {
        id: "diag.codes",
        version: 1,
        action: Action::Read,
        summary: "The diagnostic codes with their severity, meaning and fix (AG-18).",
        legacy_name: None,
        outputs: &[],
        input_schema: no_input,
        output_schema: || json!({"type": "object", "description": "`koflcraft.codes`"}),
        run: |_, _| Ok(codes()),
    },
    Tool {
        id: "domain.inspect",
        version: 1,
        action: Action::Read,
        summary: "Inspect box bounds, sites and the limitations of the reference backend.",
        legacy_name: Some("inspect_domain"),
        outputs: &[],
        input_schema: || schemas::input(json!({"config": schemas::mesh_config()}), &[]),
        output_schema: out!("inspect_domain"),
        run: mesh::inspect,
    },
    Tool {
        id: "patch.init",
        version: 1,
        action: Action::WriteFiles,
        summary: "Start a patch map for a closed STL (convex or not) from its solid names: one patch per solid, names made FoehnCraft boundary names, roles from the names (BC-01). Of a STEP file it names the triangles its faces are cut into at `resolution` (FS-05); the map keeps the resolution, and every tool that takes the map uses it.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "output": schemas::path(),
                       "resolution": schemas::resolution()}),
                &["resolution"],
            )
        },
        output_schema: schemas::patch_result,
        run: patch::init,
    },
    Tool {
        id: "patch.list",
        version: 1,
        action: Action::Read,
        summary: "Check a patch map against its STL (every facet in exactly one patch, BC-06) and report each patch: role, facets, area, mean normal and its spread, bounds, regions and neighbouring patches.",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path()}),
                &["patches"],
            )
        },
        output_schema: schemas::patch_summary,
        run: patch::list,
    },
    Tool {
        id: "patch.select_plane",
        version: 1,
        action: Action::WriteFiles,
        summary: "Move the facets whose three corners lie on a plane (within `tolerance`) into the patch `name`, optionally only from the patches in `within`; write the new map to `output`.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::patch_plane,
        output_schema: schemas::patch_result,
        run: patch::select_plane,
    },
    Tool {
        id: "patch.select_box",
        version: 1,
        action: Action::WriteFiles,
        summary: "Move the facets inside an axis-aligned box (by centroid, or `contain: all_corners`) into the patch `name`.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::patch_box,
        output_schema: schemas::patch_result,
        run: patch::select_box,
    },
    Tool {
        id: "patch.select_normal",
        version: 1,
        action: Action::WriteFiles,
        summary: "Move the facets whose outward normal is within `max_angle_deg` of `direction` into the patch `name`.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::patch_normal,
        output_schema: schemas::patch_result,
        run: patch::select_normal,
    },
    Tool {
        id: "patch.grow",
        version: 1,
        action: Action::WriteFiles,
        summary: "Feature-angle region growing: from `seed_facet` (or the facet nearest to `seed_point`) across every edge whose dihedral angle is at most `feature_angle_deg`, and move the region into the patch `name`.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::patch_grow,
        output_schema: schemas::patch_result,
        run: patch::grow,
    },
    Tool {
        id: "patch.detect_ports",
        version: 1,
        action: Action::WriteFiles,
        summary: "Find the planar end caps of the pipes of a bare closed STL (convex or not) and write a map with `walls`, `inlet` and `outlet` (BC-03, ports): planar disc regions ranked by circularity and a pipe-end rim. Lists the candidates; `inlet` and `outlet` pick others by id.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "output": schemas::path(),
                       "inlet": {"type": "integer", "minimum": 0}, "outlet": {"type": "integer", "minimum": 0},
                       "planar_angle_deg": {"type": "number", "minimum": 0, "maximum": 30},
                       "candidates": {"type": "integer", "minimum": 2},
                       "resolution": schemas::resolution()}),
                &[
                    "inlet",
                    "outlet",
                    "planar_angle_deg",
                    "candidates",
                    "resolution",
                ],
            )
        },
        output_schema: schemas::patch_detect_ports,
        run: patch::detect_ports,
    },
    Tool {
        id: "heal.check",
        version: 1,
        action: Action::Read,
        summary: "List what is wrong with an STL or a surface file (.vtkhdf), broken or not: near points, duplicates, triangles without area, needles, winding, inward shells, holes, open borders, edges of more than two triangles, fins, loose pieces, crossings and almost flat patches. Each item has its number, code (HEAL01 to HEAL13), words, size, place, whether it stops the mesh, the default repair and the choices; `mesher_takes_it` says whether `kofl mesh` takes the surface as it is. `cell_size` is what needles are judged against (default: the box diagonal / 50), `weld_tol` the distance under which points are one (default: a millionth of it), `limit` the items listed (default 200, those that stop the mesh first) (HEAL-13).",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(),
                       "cell_size": {"type": "number", "exclusiveMinimum": 0},
                       "weld_tol": {"type": "number", "exclusiveMinimum": 0},
                       "limit": {"type": "integer", "minimum": 0}}),
                &["patches", "cell_size", "weld_tol", "limit"],
            )
        },
        output_schema: schemas::open_object,
        run: heal::check,
    },
    Tool {
        id: "heal.repair",
        version: 1,
        action: Action::WriteFiles,
        summary: "Repair a broken STL or surface file into a new file; the input stays as it is. `repairs` safe (the default) joins near points, removes duplicates and triangles without area and winds every shell outward; all also removes fins and small loose pieces, fills holes (flat ones as an opening, a patch of its own without a role; curved ones as wall) and cuts crossings. Or `items`, numbers of one kind from heal.check, with a `repair` from its `choices` (default: each item's own). `output` .vtkhdf keeps the patches and the list of repairs, .stl a solid per patch. The answer lists what was done, what is `left`, read back from the file written, and whether `kofl mesh` takes it (HEAL-14).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(), "output": schemas::path(),
                       "repairs": {"enum": ["safe", "all"]},
                       "items": {"type": "array", "items": {"type": "integer", "minimum": 1}},
                       "repair": schemas::heal_repair(),
                       "cell_size": {"type": "number", "exclusiveMinimum": 0},
                       "weld_tol": {"type": "number", "exclusiveMinimum": 0}}),
                &[
                    "patches",
                    "repairs",
                    "items",
                    "repair",
                    "cell_size",
                    "weld_tol",
                ],
            )
        },
        output_schema: schemas::open_object,
        run: heal::repair,
    },
    Tool {
        id: "edge.detect",
        version: 1,
        action: Action::WriteFiles,
        summary: "Prepare for meshing, step 1: find the feature lines of an STL (with its patch map) or a surface file and write a surface file (.vtkhdf, format 1.1) that holds the surface, the patches and the lines, unmarked. Lines are chains of sharp edges, open or closed; marks set by hand stay (FE-01).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(), "output": schemas::path(),
                       "strong_deg": {"type": "number", "exclusiveMinimum": 0, "exclusiveMaximum": 180},
                       "weak_deg": {"type": "number", "exclusiveMinimum": 0, "exclusiveMaximum": 180}}),
                &["patches", "strong_deg", "weak_deg"],
            )
        },
        output_schema: schemas::open_object,
        run: edge::detect,
    },
    Tool {
        id: "edge.propose",
        version: 1,
        action: Action::WriteFiles,
        summary: "Prepare for meshing, step 2: propose keep or relax for every feature line (kept: sharp, long and connected; borders always) and list the small features (short lines, narrow faces, thin gaps and walls) for the cell size of the mesh, and write the surface file. Detects the lines first when the input has none. `kofl mesh` follows the kept lines of the file and goes over the rest (FE-04 to FE-06).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(), "output": schemas::path(),
                       "cell_size": {"type": "number", "exclusiveMinimum": 0},
                       "min_size": {"type": "number", "exclusiveMinimum": 0}}),
                &["patches", "cell_size", "min_size"],
            )
        },
        output_schema: schemas::open_object,
        run: edge::propose,
    },
    Tool {
        id: "edge.set",
        version: 1,
        action: Action::WriteFiles,
        summary: "Mark feature lines of a surface file by hand: `class` keep, relax or auto (back to the proposal), for `lines` (numbers from edge.list), all lines `inside` a box, or all with a `reason` code. A mark by hand is never changed by the proposal; the lines that depend on it are proposed again (FE-08).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "output": schemas::path(),
                       "class": {"enum": ["keep", "relax", "auto"]},
                       "lines": {"type": "array", "items": {"type": "integer", "minimum": 0}},
                       "inside": {"type": "array", "items": schemas::point(), "minItems": 2, "maxItems": 2},
                       "reason": {"type": "integer"}}),
                &["lines", "inside", "reason"],
            )
        },
        output_schema: schemas::open_object,
        run: edge::set,
    },
    Tool {
        id: "edge.list",
        version: 1,
        action: Action::Read,
        summary: "List the feature lines of a surface file: class (keep, relax, unmarked), set automatically or by hand, the reason in words, length, mean turn of the surface across the line and where it is; with a summary and the settings used.",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "class": {"enum": ["keep", "relax", "unmarked"]}}),
                &["class"],
            )
        },
        output_schema: schemas::open_object,
        run: edge::list,
    },
    Tool {
        id: "feature.small",
        version: 1,
        action: Action::WriteFiles,
        summary: "List the small features of a surface file (short lines, sharp lines with a loose end, narrow faces, thin gaps, thin walls) with size, place and what the mesh does: relax, resolve with a cell size, or stop. With `relax` (numbers) the mesh may go over them, so a thin gap no longer stops the run; `resolve` (numbers of thin gaps or walls) with `cell_size` gives their walls that cell size and they no longer stop the run; `auto` hands them back to the rule; each writes a new surface file to `output` (FE-05, FE-06, HEAL-09).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "output": schemas::path(),
                       "relax": {"type": "array", "items": {"type": "integer", "minimum": 0}},
                       "auto": {"type": "array", "items": {"type": "integer", "minimum": 0}},
                       "resolve": {"type": "array", "items": {"type": "integer", "minimum": 0}},
                       "cell_size": {"type": "number", "exclusiveMinimum": 0}}),
                &["output", "relax", "auto", "resolve", "cell_size"],
            )
        },
        output_schema: schemas::open_object,
        run: edge::small,
    },
    Tool {
        id: "flow.find",
        version: 1,
        action: Action::Read,
        summary: "Find the openings of the solid parts in a STEP file (FS-09, FS-15): the CAD edges round each, its centre, diameter and direction out of the part (metres), a rank (likely, possible, unlikely) with the reason, for example a straight drilled hole beside a much larger passage, the spaces behind them with their volume and CAD faces, and the gaps between the parts (the two parts, width, contact area and place of each, or why it cannot be closed). `parts` names the solids that are taken together, by default all the file shows; parts that touch are cut along their contact and are one from there on. `gap_limit` (metres) is the widest gap that is listed, `gaps` closes or keeps all of them for this search (ask, the default, takes them for closed where they can be). With `edge` or `face` (CAD numbers) only the opening there, with `near` (a point) the piece of it next to that point (FS-10).",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"step": schemas::path(), "parts": schemas::parts(),
                       "gap_limit": {"type": "number", "exclusiveMinimum": 0},
                       "gaps": {"enum": ["ask", "close", "keep"]},
                       "edge": {"type": "integer", "minimum": 0},
                       "face": {"type": "integer", "minimum": 0},
                       "near": schemas::point()}),
                &["parts", "gap_limit", "gaps", "edge", "face", "near"],
            )
        },
        output_schema: schemas::open_object,
        run: flow::find,
    },
    Tool {
        id: "flow.propose",
        version: 1,
        action: Action::WriteFiles,
        summary: "Write a flow space file (`koflcraft.flow-space` 1.3, TOML with comments) for the solid parts in a STEP file (`parts`, by default all it shows, taken together): their likely openings with a name and a role each (the widest is taken for the inlet, or the names the CAD file gives its caps), small holes in the same walls closed with the role wall, no ducts. Separate spaces are named from those caps, else fluid_1, fluid_2. With several parts it lists each gap between them (`[[gap]]`, `gaps` = ask, close or keep for all, up to `gap_limit` metres wide), the solid parts with kind and material (`[[solid]]`), and gives each part a wall patch of its own. The solid and fluid rows are the table of regions (MD-26): each solid has the mesher suggested for it (`polyhedral`, or `thin_prisms` where its measured thickness, `thickness_mm`, is under 4 cells of the largest cell `kofl mesh` takes at its coarse level and under a quarter of its longest side) and the reason (`note`), each space a `[[fluid]]` row with its material and `polyhedral_layers`; the answer lists them as `solids` and `fluids`. Every solid row says whether the part is meshed with the fluid (`meshed`): `false` at first, so the mesh is the fluid alone and the part's faces are its walls; `solids` true writes `true` in all of them, and one changes single rows in the file. `output` ends in .flow.toml and lies beside the STEP file. `result` says what the file makes, `problem` why it is not closed yet, with the holes to mark. One reads and corrects the file, and mesh.build takes it as the geometry: one space a mesh, or all spaces and the solids whose rows say `meshed = true` as the regions of one mesh (FS-09 to FS-16, FS-18, MD-06).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"step": schemas::path(), "parts": schemas::parts(),
                       "gap_limit": {"type": "number", "exclusiveMinimum": 0},
                       "gaps": {"enum": ["ask", "close", "keep"]},
                       "output": schemas::path(), "resolution": schemas::resolution(),
                       "solids": {"type": "boolean"}}),
                &["parts", "gap_limit", "gaps", "resolution", "solids"],
            )
        },
        output_schema: schemas::open_object,
        run: flow::propose,
    },
    Tool {
        id: "flow.check",
        version: 1,
        action: Action::Read,
        summary: "Check a flow space file: the spaces its openings lead to with their volumes and the CAD faces the fluid touches, the patches with their roles, the gaps between its parts and which of them are still to be decided (`gaps_to_decide`, places in `gaps`), the table of regions (`solids` with kind, material, whether the part is meshed with the fluid (`meshed`), mesher, thickness and note; `fluids` with material and mesher; `fluids_without_space` for rows that name no space), and the triangles of the start mesh; or `problem` with the holes through which one still gets outside, their edges, centre and width, and the CAD faces along the way, also from one space into another (FS-11, FS-12, FS-15, FS-16).",
        legacy_name: None,
        outputs: &[],
        input_schema: || schemas::input(json!({"flow": schemas::path()}), &[]),
        output_schema: schemas::open_object,
        run: flow::check,
    },
    Tool {
        id: "porous.new",
        version: 1,
        action: Action::WriteFiles,
        summary: "Write a starter porous structure file (`koflcraft.porous` 1.0, TOML, with comments) for `family` tpms (a gyroid sheet) or honeycomb (400 cpsi, 4 mil square cells) to `output` (.toml) (PS-01, PS-54).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"family": {"enum": ["tpms", "honeycomb"]}, "output": schemas::path()}),
                &[],
            )
        },
        output_schema: schemas::open_object,
        run: porous::new,
    },
    Tool {
        id: "porous.inspect",
        version: 1,
        action: Action::Read,
        summary: "Read and check a porous structure file and list its zones: family, TPMS type and form or honeycomb shape, cell sizes, pitch, wall, fillet, period, frame, and for honeycombs the closed-form open frontal area, hydraulic diameter, geometric surface area and cpsi; a graded zone's curves and formulas and, in its housing, what they give (`graded`: the thinnest and thickest wall, the smallest and largest cell along each axis, each with its place, where a cell is farthest from the size asked for, and `problems`). Every problem comes back at once with its place in the file (PS-01, PS-09, PS-11, PS-23, PS-24, PS-27).",
        legacy_name: None,
        outputs: &[],
        input_schema: || schemas::input(json!({"structure": schemas::path()}), &[]),
        output_schema: schemas::open_object,
        run: porous::inspect,
    },
    Tool {
        id: "porous.cell",
        version: 1,
        action: Action::WriteFiles,
        summary: "Make the periodic unit cell of a zone of a porous structure file: the solid of `cells` periods (default 1) in the zone's lattice frame as a closed binary STL (`output`), and its report (solid fraction, porosity, wetted area, area density, hydraulic diameter; a sheet's measured mean wall against the wall set; a honeycomb's measured open frontal area and hydraulic diameter against the closed forms), also as TOML to `report`. `resolution` is the grid cubes along the shortest period (default 32); `length` the channel length of a honeycomb piece. A graded zone does not repeat: it gives a piece of that many cells from the lattice's origin (round an axis: to every side of it) with what the grading gives there (PS-42, PS-43, PS-49).",
        legacy_name: None,
        outputs: &["output", "report"],
        input_schema: || {
            schemas::input(
                json!({"structure": schemas::path(), "zone": {"type": "string"},
                       "cells": {"oneOf": [
                           {"type": "integer", "minimum": 1, "maximum": 64},
                           {"type": "array", "items": {"type": "integer", "minimum": 1, "maximum": 64}, "minItems": 3, "maxItems": 3}]},
                       "resolution": {"type": "integer", "minimum": 4, "maximum": 512},
                       "length": {"type": "number", "exclusiveMinimum": 0},
                       "output": schemas::path(), "report": schemas::path()}),
                &["zone", "cells", "resolution", "length", "report"],
            )
        },
        output_schema: schemas::open_object,
        run: porous::cell,
    },
    Tool {
        id: "porous.house",
        version: 1,
        action: Action::WriteFiles,
        summary: "Put a porous structure into a housing read from an STL (in `units`: mm unless cm, m or in is given) or a STEP file: say whether the surface is the housing's metal (`kind` solid) or the space inside it (flow, with an optional `wall` put round it), find its openings and make the likely ones ports, give each zone the usual join (a fillet and a ramp for a TPMS, a skin and filled rim channels for a honeycomb) and start it at the first port, and write the structure file (`koflcraft.porous` 1.1) to `output` (.toml). `problem` says why the housing cannot be used yet, for example an opening that is not a port (PS-28, PS-29, PS-30, PS-33).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"structure": schemas::path(), "housing": schemas::path(), "output": schemas::path(),
                       "units": {"enum": ["mm", "cm", "m", "in"]},
                       "kind": {"enum": ["solid", "flow"]},
                       "wall": {"type": "number", "minimum": 0}}),
                &["units", "kind", "wall"],
            )
        },
        output_schema: schemas::open_object,
        run: porous::house,
    },
    Tool {
        id: "porous.grade",
        version: 1,
        action: Action::WriteFiles,
        summary: "Make the walls and cells of a zone change across the part, or change how they do, and write the structure file (`koflcraft.porous` 1.2) to `output` (.toml). `thickness` and `cell` hold profiles along `x`, `y`, `z` and `r` (the distance from the lattice z axis), each {kind: constant, value} or {kind: linear or smooth, over: [start, end], from, to} or {kind: power, ..., exponent} or {kind: table, points: [[place, value], ...]}, a `formula` of x, y, z, r, d_housing, d_<port> and d_<datum> (for the cells also one per axis), and `combine`: product (factors on the generator's wall or cell, the default) or sum (lengths added; the way for a network's struts). A profile of `cell` changes the size along its own axis only, a formula anywhere. `blend` turns the zone's TPMS type into a second one: {type, weight: {profiles, formula}} with 0 the first and 1 the second. `around` gives whole cells round the lattice z axis (a cylindrical frame), `datums` the points, axes and planes formulas measure from. What is left out stays, null takes it away (PS-07, PS-10, PS-23, PS-24).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"structure": schemas::path(), "output": schemas::path(),
                       "zone": {"type": "string"},
                       "thickness": {"type": ["object", "null"]},
                       "cell": {"type": ["object", "null"]},
                       "blend": {"type": ["object", "null"]},
                       "around": {"type": ["integer", "null"], "minimum": 3, "maximum": 100000},
                       "datums": {"type": "array", "maxItems": 8, "items": {"type": "object"}}}),
                &["zone", "thickness", "cell", "blend", "around", "datums"],
            )
        },
        output_schema: schemas::open_object,
        run: porous::grade,
    },
    Tool {
        id: "porous.body",
        version: 1,
        action: Action::WriteFiles,
        summary: "Make a zone of a structure file and its housing one closed solid: the structure cut to the housing's inside, joined to its wall by the zone's fillet, ramp or skin, with the ports' free spaces, seals and plugs, as a binary STL (`output`), and its report (also as TOML to `report`): closed, separate solid parts, trapped pockets, which ports each passage of the fluid reaches and whether two fluids meet, volumes, porosity, wetted area, hydraulic diameter, and of a graded zone the walls and cells it got. `resolution` is the grid cubes along the shortest period; without it about 2.5 cubes span a wall where the grid's limit allows (PS-27, PS-31, PS-32, PS-34, PS-41, PS-42).",
        legacy_name: None,
        outputs: &["output", "report"],
        input_schema: || {
            schemas::input(
                json!({"structure": schemas::path(), "zone": {"type": "string"},
                       "resolution": {"type": "integer", "minimum": 4, "maximum": 512},
                       "output": schemas::path(), "report": schemas::path()}),
                &["zone", "resolution", "report"],
            )
        },
        output_schema: schemas::open_object,
        run: porous::body,
    },
    Tool {
        id: "patch.propose",
        version: 1,
        action: Action::WriteFiles,
        summary: "Propose the patches of a bare closed STL (BC-03): split it at feature edges into faces, say what each is (plane, cylinder with axis and radius, sphere, freeform), mark the openings (pipe ends), the planes on the bounding box (`xmin` … `zmax`), the two cut faces of a sector (a bowl or a chamber cut to one eighth round its axis), the two cut faces of one passage of a vaned wheel (they do not meet, the hub lies between them, and a vane joins the hub and the shroud between them) and the one cut face of a half model (a part of revolution cut in half through its axis, which is found from its walls), and write a map with `opening_1`, …, the box sides, `symmetry_1` and `symmetry_2` for the cut faces of a sector or `symmetry` for that of a half model (role symmetry), `periodic_1` and `periodic_2` for those of a passage (role periodic, a pair: the first turned onto the second about the axis) and `walls`. Openings and box sides get no role: set it with patch.set_role.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "output": schemas::path(),
                       "feature_angle_deg": {"type": "number", "minimum": 1, "maximum": 90},
                       "plane_angle_deg": {"type": "number", "minimum": 0, "maximum": 10},
                       "fit_tolerance": {"type": "number", "minimum": 0, "maximum": 0.5},
                       "merge_walls": {"type": "boolean"},
                       "resolution": schemas::resolution()}),
                &[
                    "resolution",
                    "feature_angle_deg",
                    "plane_angle_deg",
                    "fit_tolerance",
                    "merge_walls",
                ],
            )
        },
        output_schema: schemas::patch_propose,
        run: patch::propose,
    },
    Tool {
        id: "bc.skeleton",
        version: 1,
        action: Action::WriteFiles,
        summary: "Write a FoehnCraft case skeleton (TOML) from a patch map or a block topology (BC-05): one `[boundary.<patch>]` per patch with the FoehnCraft type of its role and `TODO` comments for the values FoehnCraft needs. KoflCraft sets no physical value; a patch without a role is left without a type. `space` names one space of a flow space file that holds several. The case is in metres: `units` is the unit of the surface and of the motions in its patch map (as for `mesh.build`: what the file says, else mm). A `topology` in place of the `surface` also gives one `[regions.<zone>]` per zone it declares, and the periodic pair that drives a fluid without an inlet.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(), "topology": schemas::path(),
                       "space": {"type": "string", "minLength": 1},
                       "units": {"enum": ["mm", "cm", "m", "in"]},
                       "output": schemas::path(), "mesh": {"type": "string", "minLength": 1}}),
                &["surface", "patches", "space", "topology", "units", "mesh"],
            )
        },
        output_schema: schemas::bc_skeleton,
        run: patch::bc_skeleton,
    },
    Tool {
        id: "regions.propose",
        version: 1,
        action: Action::WriteFiles,
        summary: "Propose where block templates fit (block-dominant meshing): build a tet scaffold of a closed STL, solve the wall distance (heat method) and the inlet-to-outlet potential, find the skeleton with its end and branch points, and mark each region as sweep, junction, obstacle, box or remainder (polyhedral). A second pass tries each box and remainder region again along its own long axis. Writes the report, optionally the fields (VTU) and a picture (SVG); meshes nothing. The map needs an inlet and an outlet.",
        legacy_name: None,
        outputs: &["output", "fields", "picture"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(), "output": schemas::path(),
                       "fields": schemas::path(), "picture": schemas::path(),
                       "size": {"type": "number", "exclusiveMinimum": 0},
                       "heat_m": {"type": "number", "exclusiveMinimum": 0, "maximum": 20},
                       "second_pass": {"type": "boolean"}}),
                &["fields", "picture", "size", "heat_m", "second_pass"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.region-proposal`"}),
        run: regions::propose,
    },
    Tool {
        id: "patch.split",
        version: 1,
        action: Action::WriteFiles,
        summary: "Split a patch into its regions, separated by feature edges sharper than `feature_angle_deg` (or only by connectivity), named `names` or `<patch>_1`, `<patch>_2`, ….",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::patch_split,
        output_schema: schemas::patch_result,
        run: patch::split,
    },
    Tool {
        id: "patch.merge",
        version: 1,
        action: Action::WriteFiles,
        summary: "Merge the patches in `merge` into one patch `name` (one of them or a new name) with `role` or the first one's role.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::patch_merge,
        output_schema: schemas::patch_result,
        run: patch::merge,
    },
    Tool {
        id: "patch.rename",
        version: 1,
        action: Action::WriteFiles,
        summary: "Rename a patch; the new name must be free.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(), "output": schemas::path(),
                       "from": {"type": "string"}, "to": {"type": "string"}}),
                &["patches"],
            )
        },
        output_schema: schemas::patch_result,
        run: patch::rename,
    },
    Tool {
        id: "patch.set_role",
        version: 1,
        action: Action::WriteFiles,
        summary: "Set the role of a patch (wall, inlet, outlet, symmetry, interface, periodic, unspecified), which maps to a FoehnCraft boundary-condition type and an OpenFOAM patch type (BC-04). The role periodic pairs the patch with `partner`: both become periodic, and `motion` (a translation, or a rotation with point, axis and angle_deg) carries the patch onto its partner; without it the motion is found when both are planes (parallel planes facing apart: a translation; else the turn about the line they meet in). The pair is checked: centroids, areas and area vectors must match under the motion. A patch that leaves a pair leaves its partner with the role unspecified.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "patches": schemas::path(), "output": schemas::path(),
                       "name": {"type": "string"}, "role": schemas::role(),
                       "partner": {"type": "string"}, "motion": schemas::motion()}),
                &["patches", "partner", "motion"],
            )
        },
        output_schema: schemas::patch_result,
        run: patch::set_role,
    },
    Tool {
        id: "section.propose",
        version: 1,
        action: Action::WriteFiles,
        summary: "Find the section of a 2D part and propose names for its boundaries (PL-01 to PL-07): `geometry` is a STEP file, an STL or a surface file that is one section pushed straight through a constant thickness (two flat parallel faces and walls along the push), or one flat face. Writes the section file `output` (`koflcraft.section`, JSON: the plane, the thickness, the loops as lines, arcs and smooth curves, and the named boundaries) and its picture beside it (`.svg`). In an STL the lines and arcs of the drawing are found again in the facets, and the answer says how far the facets are from them. Proposed: `inlet` (the narrowest open end; an open end is a straight edge that closes a duct), `outlet`, `walls`, and every inner loop as a body (`vane_1` … for one shape that comes several times, `tube` for a circle, else `body`). A part that is not one section is refused with the reason. `kofl mesh` proposes the same names itself when it gets the part; this tool is for looking at them first.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"geometry": schemas::path(), "output": schemas::path(),
                       "units": {"enum": ["mm", "cm", "m", "in"]}}),
                &["units"],
            )
        },
        output_schema: schemas::open_object,
        run: section::propose,
    },
    Tool {
        id: "section.set",
        version: 1,
        action: Action::WriteFiles,
        summary: "Change the names of a section file and confirm them (PL-07, PL-08, PL-25), into the new section file `output` with its picture beside it. `changes` are applied in order: `rename` (`from`, `to`), `role` (`name`, `role`: wall, inlet, outlet, symmetry or unspecified), `moving` (`name`, `moving`: a wall that is moved between runs, such as a vane of an optimisation), `join` (`names`, `to`: several boundaries of one role become one), `split` (`name`: one boundary for each connected stretch, `name_1`, `name_2`, …) and `pick` (`at`: [x, y], `to`: the edge nearest to the point gets the name `to`, a new boundary or an existing one). Without changes the names are confirmed as they are. Mesh the new file with `mesh.build`.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            let name = json!({"type": "string", "minLength": 1});
            let point =
                json!({"type": "array", "items": {"type": "number"}, "minItems": 2, "maxItems": 2});
            schemas::input(
                json!({"section": schemas::path(), "output": schemas::path(),
                "changes": {"type": "array", "items": {"oneOf": [
                    schemas::object_schema(json!({"rename": schemas::object_schema(json!({"from": name, "to": name}))})),
                    schemas::object_schema(json!({"role": schemas::object_schema(json!({"name": name, "role": {"enum": ["wall", "inlet", "outlet", "symmetry", "unspecified"]}}))})),
                    schemas::object_schema(json!({"moving": schemas::object_schema(json!({"name": name, "moving": {"type": "boolean"}}))})),
                    schemas::object_schema(json!({"join": schemas::object_schema(json!({"names": {"type": "array", "items": name, "minItems": 2}, "to": name}))})),
                    schemas::object_schema(json!({"split": schemas::object_schema(json!({"name": name}))})),
                    schemas::object_schema(json!({"pick": schemas::object_schema(json!({"at": point, "to": name}))})),
                ]}}}),
                &["changes"],
            )
        },
        output_schema: schemas::open_object,
        run: section::set,
    },
    Tool {
        id: "section.set_blocks",
        version: 1,
        action: Action::WriteFiles,
        summary: "Change single blocks of a 2D mesh of quads by hand (PL-23), before a mesh is made: `blocks` is the `blocks.json` of a plan (`mesh.build` with `cells` `quads` and `plan`) or of a mesh, `output` the new plan directory (`blocks.svg` with the number of every block and of every corner, and a ruler, `blocks.json`, `section.json`, `settings.json`); the file that was changed stays as it is. `changes` are applied together: `cells` (`block`: its number in the picture, `cells`: [along the text of the block in the picture, across it]) sets the cells of a block. Blocks that share an edge share its cells, so the change runs through the whole row of blocks, and the answer lists every block that changed (`changed`). The numbers are even; an odd one gets one cell more. A block given the cells it has is held at them. Cells that were set stay when the sizes change, all others follow the sizes. `move` (`corner`: its number in the picture, blue, `by`: [x, y], a distance in the unit of the part) moves a corner from where the picture shows it: one on a wall slides along the wall and stays between the corners beside it, one inside is held where it is put when the mesh is smoothed; the cells of the blocks stay, and the answer says where it went (`moved`). `split` (`block`, `line`: `across` or `along` its text in the picture, `at`: how far, a share between 0 and 1, the middle when absent) cuts a block in two at the nearest line of its nodes; the cut ends on its sides and the blocks beside it stay whole, or with `row` true it runs on through every block of the row until it meets a wall, a place without blocks or a line of the blocks that goes on; the first part keeps the number, the second gets the next one after all blocks (`split` in the answer), and each part can then get its own cells. `delete` (`block`) takes a block out: free quads in its place, and the blocks after it move up by one number. All numbers of one call are those of the picture it starts from. A change that leaves a block with a folded cell, or one below the quality limit, is refused with the reason, and nothing is written. The sizes and the wall layers are those of `settings`, else of the `settings.json` beside the blocks. Mesh the changed blocks with `mesh.build` and the new `blocks.json` as the geometry.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            let count = json!({"type": "integer", "minimum": 1});
            schemas::input(
                json!({"blocks": schemas::path(), "output": schemas::path(), "settings": schemas::path(),
                "changes": {"type": "array", "minItems": 1, "items": {"oneOf": [
                    schemas::object_schema(json!({"cells": schemas::object_schema(json!({"block": count, "cells": {"type": "array", "items": count, "minItems": 2, "maxItems": 2}}))})),
                    schemas::object_schema(json!({"move": schemas::object_schema(json!({"corner": count, "by": {"type": "array", "items": {"type": "number"}, "minItems": 2, "maxItems": 2}}))})),
                    schemas::object_schema(json!({"split": schemas::input(json!({"block": count, "line": {"enum": ["across", "along"]}, "at": {"type": "number", "exclusiveMinimum": 0, "exclusiveMaximum": 1}, "row": {"type": "boolean"}}), &["at", "row"])})),
                    schemas::object_schema(json!({"delete": schemas::object_schema(json!({"block": count}))})),
                ]}}}),
                &["settings"],
            )
        },
        output_schema: schemas::open_object,
        run: section::set_blocks,
    },
    Tool {
        id: "mesh.build",
        version: 1,
        action: Action::StartBuild,
        summary: "Build a mesh of a geometry into a new directory: the one meshing command (`kofl mesh`). `geometry` is a closed STL, a MurmelCraft surface file (`.vtkhdf`), a STEP file (`.step`, `.stp`: its start mesh takes the patch map, every CAD face goes whole to one patch, and the wall is remeshed onto the exact faces; `resolution`, or the same key of the settings, says how finely its faces are cut into the start mesh, and must be that of its patch map), the flow space of CAD parts (`.flow.toml`, written by `flow.propose`; `space` names the one to mesh where it holds several; where a solid row of the file says `meshed = true`, all its spaces and those solids are the regions of one mesh, each with the kind, material and mesher of its row, as for a STEP assembly) or a block topology (`koflcraft.block-topology`, `.json`, written by `block.template`). An STL's patch map is `patches`, else `<name>.patches.json` or `patches.json` beside it when it belongs to the STL, else the STL solid names (every patch needs a role: inlet, outlet or wall). `settings` is a `koflcraft.mesh-settings` file in which every key is optional (`size`: `level` coarse, medium or fine, `min`, `max`, `sources`; `layers`: `count`, `first_height`, `growth`, `none_on`, `yield_on`; `mesher`: `default` polyhedral or auto (hexahedra where a sweep fits, polyhedra in the rest, joined; polyhedral everywhere with the reason when that fails), `core`, `sweep` (`cells_around`, by level 16, 24, 32, raised per sweep until its sections keep to `advanced.max_wall_deviation`, `core_fraction`, `axial_size`), `regions` (auto: the mesher of each region of the plan by its number, sweep or polyhedral), `block` (a topology: the grid algorithm, default `{\"kind\": \"variational\"}`; also `elliptic`, `tfi`); `shells`; `output`: `handoff`, `paraview`, `gmsh`; `advanced`); `level`, `mesher`, `min_size`, `max_size`, `handoff`, `paraview` and `gmsh` override it. Sizes come from the smallest opening, or from the domain (3 V / A) when there is none. Writes the solver mesh (`foehncraft.vtkhdf`, or `foehncraft.vtu`), `report.json`, `mesh-evidence.json` and `settings.json` (every choice written out: edit it and pass it as `settings` to change the mesh); the ParaView files (`volume.vtu`, a VTU per patch group, `mesh.vtm`) and the Gmsh `mesh.msh` only with `paraview` or `gmsh`. With auto it also writes its plan (`plan.svg`, `plan.json`, and `mesher.regions` in settings.json); `plan` writes only the plan, no mesh. A topology is meshed by the block mesher (`mesher.default` block): its cell counts, spacings and patches are the topology's (`block.set_count`, `block.set_distribution`, `block.set_patch`), so `patches`, `level`, `min_size`, `max_size`, `plan` and the settings keys `size`, `layers`, `shells`, `advanced` are refused for it. `mesher` block on a surface proposes its blocking and needs `plan`: it writes the plan folder of `block.propose` (`blocks.json`, `blocks.svg`, `proposal.json`, the surface, `patches.json`, `settings.json`) and no mesh. A proposed blocking as the geometry is refused until the person has confirmed it (BS-30): `confirm` true says that the person has looked at its picture and confirms it, and grids it (the MCP server asks the person first, policy `confirm_blocking`); `block.confirm` writes a confirmed copy instead. A proposal that blocks only part of the domain is not gridded by `confirm`. A 2D part is meshed in 2D (PL-01): a STEP file of one body or an STL without names that is one section of a constant thickness, thinner than that section is wide, gets triangles with quad layers at its walls, pushed through the thickness (one layer of cells between the symmetry planes `front` and `back` unless `mesh2d.extrude` of the settings says otherwise); the answer says so in `mesher.why`, lists the proposed names of the boundaries (`names`) and points to `section.json` and `mesh.svg` of the output. `dimension` `2d` meshes the section of a part that is not thin (refused with the reason when the part is not one section), `3d` keeps the 3D meshers. `cells` `quads` (or `mesh2d.cells` of the settings) makes quads only (PL-17): quad layers at the walls and blocks along the centre lines of the rest, hexahedra when pushed through the thickness; a place where a block fails gets free quads between the blocks that stay (the whole part only when no block can be kept), `mesh2d.layout` in the settings picks what the blocks are laid from (PL-19): `centre_lines` (the default) or `cross_field`, refused with the reason for a part whose cross field has no layout; left out, a part whose centre lines give no block at all (a disc) gets the blocks of the cross field, and the report says so; and `mesh2d.quads` `free` in the settings asks for free quads at once; the report says under `quads` what made the mesh (`method`: `blocks`, `blocks and free quads` or `free quads`), the blocks, the places with free quads with the reason and their share of the area (`free_quads`; `mesh.svg` shows them in orange), the reason of a backup for the whole part, and how many inner nodes have three or five cells beside the fewest possible; an odd count of layers gets one layer more at the same first height and thickness, and the report says so. A mesh of blocks also writes its blocks as a picture and a file (`blocks.svg`: the edges of the blocks, the cells of each block, the inner nodes with three or five cells, the places with free quads; `blocks.json`, `koflcraft.section-blocks`: corners, edges, blocks, wall layers, places with free quads), and the answer points to them (`blocks`). `plan` with `cells` `quads` shows these blocks before a mesh is made (PL-22): it writes only `blocks.svg`, `blocks.json`, `section.json` and `settings.json`, answers with the picture, the counts (`blocks.summary`), the other layout with its counts or why it cannot be laid (`blocks.alternatives`), the better of the two with the reason (`blocks.better`: the worst cell first, then fewer blocks, then fewer irregular nodes) and the cells and quality the mesh would have (`would_mesh`), and the same call without `plan` and with that `settings.json` as `settings` meshes exactly these blocks; `plan` is refused for a 2D part without blocks (triangles, `mesh2d.quads` `free`). `cells` goes with a 2D part only. A section file (`.section.json`, from `section.propose` or `section.set`) as the geometry is always meshed in 2D. A file of 2D blocks (`koflcraft.section-blocks`, the `blocks.json` of a plan or a mesh, changed with `section.set_blocks`) as the geometry is meshed in these very blocks (PL-23), with the sizes and wall layers of `settings`, else of the `settings.json` beside it; with other sizes the blocks keep their lines and get other counts. `mesher`, `patches`, `confirm`, `resolution` and `space` do not go with a 2D part. An `output` that exists is refused before the work begins; `overwrite` (command line only) replaces a mesh of an earlier build once the new one is finished.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            let size = json!({"type": "number", "exclusiveMinimum": 0});
            schemas::input(
                json!({"geometry": schemas::path(), "output": schemas::path(),
                       "patches": schemas::path(), "settings": schemas::path(),
                       "level": {"enum": ["coarse", "medium", "fine"]},
                       "mesher": {"enum": ["polyhedral", "auto", "block"]},
                       "min_size": size, "max_size": size,
                       "units": {"enum": ["mm", "cm", "m", "in"]},
                       "handoff": {"enum": ["vtu", "vtkhdf"]},
                       "paraview": {"type": "boolean"}, "gmsh": {"type": "boolean"},
                       "plan": {"type": "boolean"}, "confirm": {"type": "boolean"},
                       "overwrite": {"type": "boolean"},
                       "resolution": schemas::resolution(),
                       "dimension": {"enum": ["2d", "3d"]},
                       "cells": {"enum": ["triangles", "quads"]},
                       "space": {"type": "string", "minLength": 1}}),
                &[
                    "dimension",
                    "cells",
                    "space",
                    "resolution",
                    "patches",
                    "settings",
                    "level",
                    "mesher",
                    "min_size",
                    "max_size",
                    "units",
                    "handoff",
                    "paraview",
                    "gmsh",
                    "plan",
                    "confirm",
                ],
            )
        },
        output_schema: || {
            let mut schema = schemas::object_schema(json!({
                "schema_version": {"const": 1}, "output": {"type": "string"},
                "mesher": {
                    "type": "object",
                    "required": ["default", "made"],
                    "properties": {
                        "default": {"enum": ["polyhedral", "auto", "block", "2d"]},
                        "made": {"type": "string"},
                        "why": {"type": "string"},
                        "sweeps": {"type": "integer"},
                        "hexahedra": {"type": "integer"},
                        "polyhedra": {"type": "integer"},
                        // a proposed blocking that was confirmed: by whom
                        "confirmed": {"type": "object"},
                    },
                },
                "patches": {"type": "string"},
                "size_basis": {"type": "object"},
                "settings": schemas::object_schema(json!({"path": {"type": "string"}, "blake3": {"type": "string"}})),
                "report": {"type": ["object", "null"]}, "next": {"type": "string"},
                // defaults that gave way to a setting
                "notes": {"type": "array", "items": {"type": "string"}},
                // of a 2D part: its boundaries, its section file and its picture
                "names": {"type": "array", "items": {"type": "object"}},
                "section": {"type": "string"},
                "picture": {"type": "string"},
                "units": {"type": "object"},
                // of a 2D mesh of quads: the file and the picture of its
                // blocks with their counts (null without blocks); of
                // their plan, also the cells the mesh would have and the
                // files written
                "blocks": {"type": ["object", "null"]},
                "would_mesh": {"type": "object"},
                "files": {"type": "array", "items": {"type": "string"}},
                "plan": {
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["regions", "files"],
                    "properties": {
                        "regions": {"type": "array", "items": {"type": "object"}},
                        "files": {"type": "array", "items": {"type": "object"}},
                        // of a proposed blocking (`mesher` block, `plan`)
                        "complete": {"type": "boolean"},
                        "blocked": {"type": "object"},
                        "gate": {"type": "object"},
                        "topology": {"type": ["object", "null"]},
                        "confirmed": {"type": "boolean"},
                    },
                },
            }));
            // the plan comes with auto and with a proposed blocking
            schema["required"] = json!([
                "schema_version",
                "output",
                "mesher",
                "patches",
                "size_basis",
                "settings",
                "report",
                "next"
            ]);
            schema
        },
        run: build::build,
    },
    Tool {
        id: "mesh.generate",
        version: 1,
        action: Action::StartBuild,
        summary: "Build and validate a clipped-Voronoi box mesh and save it as a new JSON artifact.",
        legacy_name: Some("generate_mesh"),
        outputs: &["artifact"],
        input_schema: || {
            schemas::input(
                json!({"config": schemas::mesh_config(), "artifact": schemas::path()}),
                &[],
            )
        },
        output_schema: out!("generate_mesh"),
        run: mesh::generate,
    },
    Tool {
        id: "grading.add",
        version: 2,
        action: Action::WriteFiles,
        summary: "Add a named size source to the settings of `kofl mesh` (`size.sources`; GRD-02, GRD-03), starting from `settings` or from none: a datum object (`kind: datum`: point, segment, plane, box, slab, sphere, cylinder or cone with a `size` within `distance`, growing away at the build's rate) or a coordinate region (`kind: region`: box, slab or cylinder with a `size` inside), optionally in a new `frame`. Writes the new settings file `output`; `kofl mesh GEOMETRY OUT --settings output` builds with it. The wall and the core follow min(own sizes, sources); the build report gives each source's achieved cell sizes.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            let grading = schemas::grading_listing();
            schemas::input(
                json!({"settings": schemas::path(), "output": schemas::path(),
                       "source": grading["properties"]["sources"]["items"],
                       "frame": grading["properties"]["frames"]["items"]}),
                &["settings", "frame"],
            )
        },
        output_schema: schemas::grading_result,
        run: grading::add,
    },
    Tool {
        id: "grading.remove",
        version: 2,
        action: Action::WriteFiles,
        summary: "Remove the size source `name` from mesh settings, into the new settings file `output`; frames no source uses any more go too.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"settings": schemas::path(), "output": schemas::path(), "name": {"type": "string"}}),
                &[],
            )
        },
        output_schema: schemas::grading_result,
        run: grading::remove,
    },
    Tool {
        id: "grading.list",
        version: 2,
        action: Action::Read,
        summary: "List the size sources and frames of mesh settings.",
        legacy_name: None,
        outputs: &[],
        input_schema: || schemas::input(json!({"settings": schemas::path()}), &[]),
        output_schema: schemas::grading_listing,
        run: grading::list,
    },
    Tool {
        id: "shell.add",
        version: 2,
        action: Action::WriteFiles,
        summary: "Add a zero-thickness shell (baffle, plate, fin) to the settings of `kofl mesh` (`shells`; SHL-01), starting from `settings` or from none, into the new settings file `output`: a planar convex `polygon` (corners counter-clockwise about the side `name`; it may reach past the wall), optionally its cell `size` and free-edge `edge_size`. Its two sides become the wall patches `<name>` and `<name>_back`. A repeated name, a bad polygon and a shell touching another are refused.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"settings": schemas::path(), "output": schemas::path(), "shell": schemas::shell_config()}),
                &["settings"],
            )
        },
        output_schema: schemas::shell_result,
        run: shell::add,
    },
    Tool {
        id: "shell.remove",
        version: 2,
        action: Action::WriteFiles,
        summary: "Remove the shell `name` from mesh settings, into the new settings file `output`.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"settings": schemas::path(), "output": schemas::path(), "name": {"type": "string"}}),
                &[],
            )
        },
        output_schema: schemas::shell_result,
        run: shell::remove,
    },
    Tool {
        id: "shell.list",
        version: 2,
        action: Action::Read,
        summary: "List the shells of mesh settings: name, sides, polygon, normal, area and sizes. With the STL as `geometry` (and its `patches`, as `kofl mesh` takes them), the default sizes are filled in as `kofl mesh` would choose them.",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"settings": schemas::path(), "geometry": schemas::path(), "patches": schemas::path()}),
                &["geometry", "patches"],
            )
        },
        output_schema: schemas::shell_listing,
        run: shell::list,
    },
    Tool {
        id: "mesh.check",
        version: 1,
        action: Action::Read,
        summary: "Check a saved artifact and its mesh geometry.",
        legacy_name: Some("check_mesh"),
        outputs: &[],
        input_schema: || schemas::input(json!({"artifact": schemas::path()}), &[]),
        output_schema: out!("check_mesh"),
        run: mesh::check,
    },
    Tool {
        id: "mesh.report",
        version: 2,
        action: Action::Read,
        summary: "Report build evidence and per-cell and per-face metrics of a saved artifact. Over MCP (or with `cursor` or `page_size`) the result is a summary with one page of rows (`page`); follow `page.next_cursor` for the rest.",
        legacy_name: Some("mesh_report"),
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"artifact": schemas::path(), "cursor": {"type": "string"},
                       "page_size": {"type": "integer", "minimum": 1}}),
                &["cursor", "page_size"],
            )
        },
        output_schema: out!("mesh_report"),
        run: mesh::report,
    },
    Tool {
        id: "mesh.export",
        version: 1,
        action: Action::WriteFiles,
        summary: "Validate a saved artifact and export it to a new file: vtu, gmsh (MSH 4.1), gmsh-2.2, foehncraft (single-file VTU), foehncraft-vtkhdf (the same as blocked binary VTKHDF) or openfoam (polyMesh directory).",
        legacy_name: Some("export_mesh"),
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"artifact": schemas::path(), "output": schemas::path(),
                       "format": {"enum": ["vtu", "gmsh", "gmsh-2.2", "foehncraft", "foehncraft-vtkhdf", "openfoam"]}}),
                &[],
            )
        },
        output_schema: out!("export_mesh"),
        run: mesh::export,
    },
    Tool {
        id: "block.template",
        version: 1,
        action: Action::WriteFiles,
        summary: "Write a block topology (`koflcraft.block-topology`, BS-02/BS-03) for a standard case: `channel` (one block, optional two-sided wall clustering) `pipe_ogrid` (H-core and four O-grid blocks, optional wall spacing) `elbow` (the pipe O-grid swept through a bend with optional straight legs, walls projected onto cylinders and the torus) `airfoil_cgrid` (an extruded C-grid of six blocks around a NACA 4-digit section or a Selig/Lednicer coordinate file, the wall a spline through the points) `multi_element_airfoil` (an extruded H-grid around a main element with an optional slat and flap, each a NACA section or coordinate file placed by chord, deflection, gap and a negative overlap; its layout is optimised and triangle blocks are split where that measurably helps), `finned_pipe` (a piece of a pipe with fins along +z, a fluid inside and one that flows across: three materials with exact, matching contacts, the ends periodic; the fins equal or each with its own angle, thickness and length), `triangle` (a triangle extruded along +z as three hexahedra around its centroid) or `tetrahedron` (four hexahedra around the centroid; both with cells per corner, MB1h). The file is checked before it is written. With `case` it also writes the FoehnCraft case skeleton of the topology (BC-05), for the mesh file `mesh`.",
        legacy_name: None,
        outputs: &["output", "case"],
        input_schema: || {
            schemas::input(
                json!({"config": schemas::block_template(), "output": schemas::path(),
                       "case": schemas::path(), "mesh": {"type": "string", "minLength": 1}}),
                &["case", "mesh"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.block-result` with the written file and its check"}),
        run: block::template,
    },
    Tool {
        id: "icem.import",
        version: 1,
        action: Action::WriteFiles,
        summary: "Read an ICEM CFD hexa blocking (`blocking`, a text `.blk`) into a block topology (`koflcraft.block-topology`) and check it before it is written to `output`. The live blocks become the topology's blocks (dead blocks are left out), with the cell counts of their index intervals; each edge's bunching (first cell and ratio at each end, largest cell) becomes a `growth` law; the boundary faces are put in one patch per family, read from the families of the surfaces, curves and points of `geometry` (the `.tin`) that their corners lie on, with the role from the family name (inlet, outlet, symmetry, else wall). `scale` multiplies coordinates and cell sizes (ICEM CFD files carry no unit; 0.001 for millimetres to metres). Block edges follow the curves of the `.tin` they are tied to and the surfaces of their faces; the inside of a face is interpolated. Vertices the blocking does not list are guessed, and moved where a block would fold; in parts that repeat around an axis a wrong guess takes its place from the good copies. The result's `import` lists what was read and every guess (faces whose family was not clear, edges with the ICEM spline law, which take the spacing of an opposite edge, how many guessed vertices moved and how far). The .blk layout is not published; the rules read from sample files are in research/icem-blk-format.md.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"blocking": schemas::path(), "geometry": schemas::path(),
                       "scale": {"type": "number", "exclusiveMinimum": 0}, "output": schemas::path()}),
                &["geometry", "scale"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.block-result` with the written file, its check and `import` (`koflcraft.icem-import`)"}),
        run: block::icem_import,
    },
    Tool {
        id: "mesh.connect",
        version: 1,
        action: Action::WriteFiles,
        summary: "Connect the meshes of a machine's parts into one mesh for FoehnCraft. Each part (`parts[]`: `name`, `mesh` a Fluent `.msh` file, ASCII or binary, read with MurmelCraft's names and roles, `scale`) becomes a cell zone named like the part. A part given as one passage is copied `copies` times round `axis` through `origin` and the copies are welded along the periodic face pairs of its file, which must be 360°/copies apart and match node for node. A part with `rotating` (`rpm`, `axis`, `origin`) is a rotor: it gets an `[[mrf]]` table in `foehncraft-tables.toml`, or a `[[sliding]]` table when it has sliding interfaces. Each interface (`interfaces[]`: `name`, `between` two sides `part:zone`, the zone by its name in the file or its Fluent boundary type such as `velocity-inlet` or `outflow`) is joined by `join`: `patches` (default) gives two patches with the role `interface` whose faces need not match, the report gives the area of both sides and the largest distance between them; `imprint` and `sliding` first put both sides onto one cylinder, cone or disc about the axis (the interface's `axis` and `origin`, default the rotor's, else the first part's; the side whose nodes lie closer to a straight meridian sets the surface and the ends of the band, the nodes of the other side move onto it, by as much as the two meshes differ, micrometres for meshes of one machine; refused when the sides are not one such band or not whole rings), then `imprint` joins them into interior faces, one per overlap of a face of each side, with the corners put into the edges of the faces next to them, so the mesh is conformal there (a fixed interface, or a frozen rotor for `[[mrf]]`), and `sliding` writes them as FoehnCraft's two sliding boundaries `<rotor>_rotor_interface` and `<rotor>_stator_interface` (one pair per rotor, holding all its sliding interfaces). Every other boundary zone becomes the patch `<part>_<zone name or boundary type>`, copies and zones of one name joined; `rename` (zone name or pattern with `*` → new name, an exact name before a pattern, a longer pattern before a shorter) gives zones new names, so many wall zones become one patch. Writes `output/` with `foehncraft.vtkhdf`, `report.json` (`koflcraft.connect`), `foehncraft-tables.toml` and `mesh-evidence.json`.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            let three =
                json!({"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3});
            schemas::input(
                json!({
                    "parts": {"type": "array", "minItems": 1, "items": {
                        "type": "object", "additionalProperties": false, "required": ["name", "mesh"],
                        "properties": {
                            "name": {"type": "string", "minLength": 1},
                            "mesh": schemas::path(),
                            "scale": {"type": "number", "exclusiveMinimum": 0},
                            "copies": {"type": "integer", "minimum": 1, "maximum": 1000},
                            "axis": three, "origin": three,
                            "rotating": {"type": "object", "additionalProperties": false, "required": ["rpm"],
                                "properties": {"rpm": {"type": "number"}, "axis": three, "origin": three}},
                            "rename": {"type": "object", "description": "zone name or pattern with `*`: new name",
                                "additionalProperties": {"type": "string", "minLength": 1}}
                        }}},
                    "interfaces": {"type": "array", "items": {
                        "type": "object", "additionalProperties": false, "required": ["name", "between"],
                        "properties": {
                            "name": {"type": "string", "minLength": 1},
                            "between": {"type": "array", "items": {"type": "string", "pattern": "^[^:]+:.+$"}, "minItems": 2, "maxItems": 2},
                            "join": {"enum": ["patches", "imprint", "sliding"]},
                            "axis": three, "origin": three
                        }}},
                    "output": schemas::path()
                }),
                &["interfaces"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.connect-result` with the written files and the report (`koflcraft.connect`)"}),
        run: connect::connect,
    },
    Tool {
        id: "block.propose",
        version: 1,
        action: Action::WriteFiles,
        summary: "Propose the blocking of a part (automatic rough blocking, BS-22): from a closed STL or a MurmelCraft surface file (`.vtkhdf`) with its patch map (found as `mesh.build` finds it; an inlet and an outlet are needed, except for a part without openings that is one closed tube, a ring or a coil: its map has walls only, and it is cut open at one section and blocked as a pipe that closes on itself; and except for a sector of a part of revolution, whose two cut faces through its axis have the role `symmetry`: it is blocked round its axis, the layout of its meridional section carried from one cut face to the other and the blocks at the axis split into a kite and two blocks, so none collapses; a rounding of its section counts as a corner, a fillet as one, a half round as two, also right beside a sharp corner, and the corners are followed round the axis; such a section also gets the layout `cross_field_ring`, a ring of thin blocks along the wall that keeps the wall spacing on the roundings; a half model, a part of revolution cut by one plane through its axis, has one such face and is blocked the same way through half a turn, about the line in that plane that its walls turn about, when at least half of them do and the face lies on both sides of it, or about the line that `axis` (or `mesher.axis` of the settings: a point and a direction in that plane) names, whatever share of its walls turns about it, for a part with bumps or pockets over most of its wall; the result's `sector.axis_from` says which; a whole part of revolution, without openings and without symmetry faces and with no handle (a bowl, a tank, a dome under a flat head), is blocked the same way through a whole turn that closes on itself, about the line its walls turn about anywhere in space, when at least half of them do, or about the line `axis` names (a ball, deep bumps, a pocket on one side that pulls the walls' line off); `sector.whole_part` says so; and except for one passage of a vaned wheel, whose two cut faces are a periodic pair turned about its axis, with an inlet, an outlet and one vane from hub to shroud: it is blocked whole as a stack from hub to shroud, a ring round the vane and H blocks out to the inlet, the outlet and the cut faces, which keep the pair, with at least as many cells from hub to shroud as from cut face to cut face and, with a wall spacing asked, layers on the vane, the hub and the shroud; `passage` names the axis, the pitch and the cut faces, and the region's `cells` the counts), find the regions of the part (the fields of `regions.propose`) and give every pipe region blocks: a section layout carried along the pipe, broken where a bend or a change of section starts and ends and every 30° of a bend. The layouts of a region are those of the template catalogue (`ogrid` for round sections, `h_block` for four-cornered ones) and `cross_field`, the layout of the section's cross field, which also lays out sections the catalogue has no entry for (a half round, a quarter round, an L-shape; any number of sharp corners, the same along the pipe). Every layout of a region is measured on a trial grid that is not written (`block.check`, the variational smoother without a fold, smallest scaled Jacobian: 0.4 and above good, 0.2 to 0.4 kept and flagged, below 0.2 not kept) and the best one is recommended, a template on a near tie; with a wall spacing asked, a layout whose tallest wall cell is more than 2 times smaller is recommended first; the others are named with their numbers. A round T-junction (a branch at a right angle to a straight round pipe, whole or cut in half by a symmetry plane through both axes, its edge sharp or rounded) is blocked whole by a template, layout `tee_ogrid`, and `tee` in the report names its axes and radii. Other junctions, chambers and bodies in the flow (but the vane of such a passage) are not blocked yet and are listed with the reason. Writes the new plan folder `output`: `blocks.json` (a `koflcraft.block-topology` with the state `proposal`, not confirmed), `blocks.svg` (the part from four sides with the block edges, solid in view and dashed behind the surface, and a line per region), `proposal.json` (`koflcraft.block-proposal`: every region with its layout, alternatives, segments and gate numbers), a copy of the surface and `patches.json` (the topology's wall surface reads both), and `settings.json` (every choice written out: `mesher.layouts` holds the layout of each region; edit it and pass it as `settings` to propose again; `layouts`, region number to layout name, switches regions in the call itself). The settings keys of a proposal are `size.level` (or `level`: 16, 24, 32 cells around a section), `mesher.sweep.cells_around` and `core_fraction`, `layers.first_height` and `growth` (the wall spacing of the block edges; uniform without; the wall spacing the trial grid of a region reached is its `gate.wall_spacing` with `asked`, `median` and `largest`, a wall cell's height measured normal to the wall), `mesher.layouts` and `mesher.axis`. Nothing is meshed: `mesh.build` grids `blocks.json` only after the person's confirm (`confirm`: true there, or `block.confirm`). `kofl mesh PART DIR --mesher block --plan` runs the same.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"surface": schemas::path(), "output": schemas::path(),
                       "patches": schemas::path(), "settings": schemas::path(),
                       "level": {"enum": ["coarse", "medium", "fine"]},
                       "units": {"enum": ["mm", "cm", "m", "in"]},
                       "layouts": {"type": "object",
                                   "description": "region number: layout name",
                                   "additionalProperties": {"type": "string"}},
                       "axis": {"type": "object",
                                "description": "the axis of a part of revolution, named by hand: a line in the symmetry plane of a half model, or the axis of a whole part without symmetry faces",
                                "properties": {
                                    "point": {"type": "array", "items": {"type": "number"},
                                              "minItems": 3, "maxItems": 3},
                                    "direction": {"type": "array", "items": {"type": "number"},
                                                  "minItems": 3, "maxItems": 3}},
                                "required": ["point", "direction"],
                                "additionalProperties": false}}),
                &["patches", "settings", "level", "units", "layouts", "axis"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.block-proposal` with `output`, `files`, `made` and `next`"}),
        run: propose::propose,
    },
    Tool {
        id: "block.confirm",
        version: 1,
        action: Action::WriteFiles,
        summary: "Confirm a proposed blocking (BS-30): the decision of the person who has looked at the picture of the proposal (`blocks.svg` beside `blocks.json`), never of an assistant on its own; the MCP server asks the person before this call runs (policy `confirm_blocking`). Reads a proposal that `block.propose` wrote and writes the same topology with `proposal.confirmed` true into the same folder, which `mesh.build` grids. A proposal that blocks only part of the domain is refused (its grid would be a mesh with holes) unless `incomplete` is true: for a grid of the blocked regions alone, or after the missing blocks were added by hand (`block.add_block`). A topology that is not a proposal, or is confirmed already, is refused.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"topology": schemas::path(), "output": schemas::path(),
                       "incomplete": {"type": "boolean"}}),
                &["incomplete"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.block-result` with the written file, its check and `proposal`"}),
        run: propose::confirm,
    },
    Tool {
        id: "block.check",
        version: 1,
        action: Action::Read,
        summary: "Check a block topology before any grid is built (BS-05): indices, right-handed blocks, edge curves and laws, one cell count per chain of opposite edges, faces shared by at most two blocks, every boundary face in exactly one patch. Reports cells, points and the chains, or every issue with the blocks, edge or face it concerns.",
        legacy_name: None,
        outputs: &[],
        input_schema: || schemas::input(json!({"topology": schemas::path()}), &[]),
        output_schema: || json!({"type": "object", "description": "`koflcraft.block-result` with `check`"}),
        run: block::check,
    },
    Tool {
        id: "block.list",
        version: 1,
        action: Action::Read,
        summary: "List a block topology for editing (BS-04): vertices with their points, blocks with vertices and cell counts, edges with curve and law, patches with role and face count, surfaces, and the check with every chain of opposite edges.",
        legacy_name: None,
        outputs: &[],
        input_schema: || schemas::input(json!({"topology": schemas::path()}), &[]),
        output_schema: || json!({"type": "object", "description": "`koflcraft.block-result` with vertices, blocks, edges, patches, surfaces, reference and check"}),
        run: block::list,
    },
    Tool {
        id: "block.set_count",
        version: 1,
        action: Action::WriteFiles,
        summary: "Set the cell count of the chain of opposite edges through one edge (given by its two vertex indices): every block edge in the chain gets the count, so the topology stays consistent (BS-05). Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_count,
        output_schema: schemas::block_edit_result,
        run: block::set_count,
    },
    Tool {
        id: "block.set_distribution",
        version: 1,
        action: Action::WriteFiles,
        summary: "Set the law of one block edge: `uniform`, `geometric` (`first` or `last` spacing), `tanh` (both), `growth` (`first`/`first_ratio` and `last`/`last_ratio` per end, optional `largest` cell: cells grow from each given end by its ratio up to the largest cell, even between; where they cannot fit, the ratios are lowered and the report says so) or `tabulated` (`fractions`: node positions 0 to 1, as many as the edge has nodes), read from the edge's first vertex to its second as given; it is stored in the file's edge direction. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_distribution,
        output_schema: schemas::block_edit_result,
        run: block::set_distribution,
    },
    Tool {
        id: "block.set_edge_curve",
        version: 1,
        action: Action::WriteFiles,
        summary: "Set the curve of one block edge: `line`, `arc` through a point, or `spline` through points from the edge's first vertex to its second. The template's analytic reference volume is removed. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_edge_curve,
        output_schema: schemas::block_edit_result,
        run: block::set_edge_curve,
    },
    Tool {
        id: "block.set_tie",
        version: 1,
        action: Action::WriteFiles,
        summary: "Tie a corner (vertex) to an STL or STEP surface of the topology, or free it (no `tie`): `fixed` at a point it does not leave (`at` line_corner, where kept lines meet, or triangle_corner), `line` to slide along a line (numbered as block.check lists them under surface_edges), `wall` to slide on the surface. A recipe of format 1.3 for the blocking editor (BE-31); the grid does not read it. The corner does not move. Writes a new checked topology, as 1.3 while it holds a recipe and at its former version again when the last one goes.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_tie,
        output_schema: schemas::block_edit_result,
        run: block::set_tie,
    },
    Tool {
        id: "block.set_edge_way",
        version: 1,
        action: Action::WriteFiles,
        summary: "Set how one block edge finds its way on the geometry and the `must_pass` points it passes through (from the edge's first vertex as given, stored in the file's edge direction), or take its recipe away (no `way`): `rule` (along a kept line where both ends lie on it, else the shortest path on the wall, else straight), `line` (along a line of a surface; `forward` false the other way round), `shortest`, `plane_cut` (with a `normal`), `nearest`, `straight`, `mean_bend` (bent as four other edges bend on average: an O-grid's inner edge). A recipe of format 1.3 for the blocking editor (BE-32, BE-33); the curve stays as it is and the grid reads only the curve. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_edge_way,
        output_schema: schemas::block_edit_result,
        run: block::set_edge_way,
    },
    Tool {
        id: "block.set_block_name",
        version: 1,
        action: Action::WriteFiles,
        summary: "Name a block of a topology, or take its name away (no `name`); a name is the block's own (format 1.3). After a split the half that keeps the block's index keeps its name. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_block_name,
        output_schema: schemas::block_edit_result,
        run: block::set_block_name,
    },
    Tool {
        id: "block.move_vertex",
        version: 1,
        action: Action::WriteFiles,
        summary: "Move one vertex `to` a point or `by` an offset. A move that turns a block left-handed or takes a projected face's corner off its surface is refused and nothing is written. The analytic reference volume is removed. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_move_vertex,
        output_schema: schemas::block_edit_result,
        run: block::move_vertex,
    },
    Tool {
        id: "block.add_vertex",
        version: 1,
        action: Action::WriteFiles,
        summary: "Append a vertex to a block topology; its index is the old vertex count. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_add_vertex,
        output_schema: schemas::block_edit_result,
        run: block::add_vertex,
    },
    Tool {
        id: "block.remove_vertex",
        version: 1,
        action: Action::WriteFiles,
        summary: "Remove a vertex that no block, edge, patch or surface uses; higher vertex indices move down by one. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_remove_vertex,
        output_schema: schemas::block_edit_result,
        run: block::remove_vertex,
    },
    Tool {
        id: "block.weld_vertices",
        version: 1,
        action: Action::WriteFiles,
        summary: "Weld vertices: the first vertex of each pair is put onto the second, which takes its place in every block, edge, patch and surface face, and the first is removed (higher vertex indices move down). Block faces the welds bring together become shared and leave their patches and surfaces, so four pairs weld two blocks at a face. The kept vertex keeps its position and its tie. Refused when a weld would put two corners of one block on one point, a vertex is welded twice or both welded and welded onto. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_weld_vertices,
        output_schema: schemas::block_edit_result,
        run: block::weld_vertices,
    },
    Tool {
        id: "block.add_block",
        version: 1,
        action: Action::WriteFiles,
        summary: "Append a hexahedral block by its eight vertices and cell counts. Its faces that meet another block's face become shared and leave their patches (a patch left empty is removed); its other faces go to `patch` (created with `role` when new). Counts must match the chains it joins (BS-05). Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_add_block,
        output_schema: schemas::block_edit_result,
        run: block::add_block,
    },
    Tool {
        id: "block.remove_block",
        version: 1,
        action: Action::WriteFiles,
        summary: "Remove a block. Faces it shared with neighbours become boundary faces of `patch`; its own boundary faces leave their patches and surfaces; edge entries no block uses any more are dropped. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_remove_block,
        output_schema: schemas::block_edit_result,
        run: block::remove_block,
    },
    Tool {
        id: "block.split_block",
        version: 1,
        action: Action::WriteFiles,
        summary: "Split a block along an axis after `at` cells. Every block of the chain through that axis is split too, so faces stay point-matched (BS-05). New vertices sit on the TFI grid nodes, and the halves' curves and laws are fitted to the grid (arcs stay arcs), so the grid keeps its nodes. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_split_block,
        output_schema: schemas::block_edit_result,
        run: block::split_block,
    },
    Tool {
        id: "block.split_triangle",
        version: 1,
        action: Action::WriteFiles,
        summary: "Split a block whose cross-section is a triangle (a corner of at least 120° at `vertex`) into three blocks around a centre of valence 3, the tri-center map (MB1h): the side from corner i to corner j gets n_i + n_j cells. The new count enters as a row of `cells` cells (from the triangle's spacing when absent) that runs from two of the triangle's sides through the neighbouring blocks to the boundary, cutting each in two on its own grid. In 3D the flat corner is a block edge (from `vertex` to `along`, the flattest edge at `vertex` when absent): every block stacked along it becomes three too and the row is a sheet through the neighbours. Writes a new checked topology. With `stop` `t_junction` the row stops at the neighbouring blocks instead: they stay whole with a T-junction on their edges (BS-21) and carry the new cells in their counts, which a count solve fits (one integer per chain, the counts of an edge with T-junctions adding up).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_split_triangle,
        output_schema: schemas::block_edit_result,
        run: block::split_triangle,
    },
    Tool {
        id: "block.split_tet",
        version: 1,
        action: Action::WriteFiles,
        summary: "Split a block shaped like a tetrahedron into the four hexahedra of the tetrahedron, one per corner around a centre of valence 4 (BS-20). A block is a tet when three of its faces meet at a corner P0 (`corner`, the best one when absent) and are triangles, each with one corner of at least 120° (nearly flat), and its other three faces form the fourth triangle. The fourth triangle keeps its grid, so a block on it still meets the tet node for node; the three edges at P0 get `cells` more cells (the mean of the block's counts when absent) and the triangles at P0 become three quadrilaterals each. A block on one of those triangles is split into three with it (a triangle split along its edge away from the tet, with every block stacked on it), so the faces stay point-matched; the new cells run on as one row, through the blocks on the edges at P0 and beyond, ended as `stop` says (`sheet` cuts them, `t_junction` keeps them whole and fits the counts). Where a neighbour cannot take that split, `join` `auto` (the default) leaves the neighbours as they are and makes each shared triangle a non-conformal interface (BS-16): the tet gets the coarsest `cells` from half its largest count up whose cells reach a scaled Jacobian of 0.4 (the closest to the neighbours' size at that quality) and the grid joins the two sides into polyhedra; `conformal_only` refuses instead, `non_conformal` always joins so. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_split_tet,
        output_schema: schemas::block_edit_result,
        run: block::split_tet,
    },
    Tool {
        id: "block.optimize_layout",
        version: 1,
        action: Action::WriteFiles,
        summary: "Optimise the layout of an extruded block topology (MB1g): blocks on wall patches stay; other vertices move (boundary ones slide on straight boundaries), interior edges bend and end spacings scale so that the TFI grid comes closer to orthogonal. With `triangle_splits` (default true) every block corner of 150° or more is tried as a triangle split (`block.split_triangle`) and kept only when its blocks' worst angle drops by 2° or more and the whole grid gets no worse (worst angle, cells above 70°, folds, growth). Reports the non-orthogonality before and after and every split kept or skipped with why. Writes a new checked topology. A topology that is not extruded along z (or has T-junctions) gets the 3D trigger instead (BS-20), without layout optimisation: every block edge flatter than 150° at both ends is tried as a prism split, and every tet-shaped block as a tet split (`block.split_tet`), each with the T-junction stop and with the sheet, measured on the 3D TFI grid, and kept only when its blocks' worst angle drops by 2° or more, their worst scaled Jacobian reaches 0.4, and the grid gets no worse and grows by at most 10 % of its cells (`mode` 3d in the report).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_optimize_layout,
        output_schema: || json!({"type": "object", "description": "`koflcraft.block-result` with the written file, its check and `layout` (non-orthogonality before and after, triangle splits kept and skipped)"}),
        run: block::optimize_layout,
    },
    Tool {
        id: "block.set_patch",
        version: 1,
        action: Action::WriteFiles,
        summary: "Rename a patch of a block topology and/or set its role (wall, inlet, outlet, symmetry, interface, unspecified); the faces stay. A patch of a periodic pair keeps the pair when renamed, and another role ends the pair: its partner is left with the role unspecified (`change.unpaired`). The role periodic is not set here: a pair is given in the topology (`periodic` on both patches: partner and motion, BS-26). Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_patch,
        output_schema: schemas::block_edit_result,
        run: block::set_patch,
    },
    Tool {
        id: "block.set_zone",
        version: 1,
        action: Action::WriteFiles,
        summary: "Say what a zone of a block topology is (MD-07): its `kind` (fluid, solid, porous) and the name of its `material` (water, aluminium; FoehnCraft gives it properties, KoflCraft sets none), and with `blocks` put those blocks into it. The grid holds the surfaces between two zones exactly (flat and circular ones to rounding), and a contact between a solid and a fluid is a wall for the fluid. Writes a new checked topology (version 1.2, or 1.3 with recipes of the blocking editor).",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_zone,
        output_schema: schemas::block_edit_result,
        run: block::set_zone,
    },
    Tool {
        id: "block.set_faces",
        version: 1,
        action: Action::WriteFiles,
        summary: "Put boundary faces of blocks onto a patch (created with `role` when new) and onto a surface or none (`surface` absent): they leave their old patch and surface, patches and surfaces left empty are removed. This is how faces new blocks leave on the outside are sorted, wall faces onto the wall surface and the rest to `open`. Refused for a face of no block, a face two blocks share, or an unknown surface. Writes a new checked topology.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_faces,
        output_schema: schemas::block_edit_result,
        run: block::set_faces,
    },
    Tool {
        id: "block.set_surface",
        version: 1,
        action: Action::WriteFiles,
        summary: "Put boundary faces of a block topology on a surface (B2, BS-07): `shape` is an STL (`{\"kind\": \"stl\", \"file\", \"patches\"}`, optional `patch_map`; files relative to the topology's folder, open STLs work), the exact faces of a STEP file (`{\"kind\": \"step\", \"file\", \"bodies\", \"faces\"}`: the faces numbered `faces` of the named `bodies`, all when empty; `step.inspect` lists them; sharp edges between the faces are creases the nodes slide along), a `cylinder` or a `torus`; `patch` (a block patch, all its faces) or `faces` puts those faces on it, away from any other surface. TFI projects the faces' grids onto the surface and the variational grid slides wall nodes on it; every face corner must lie on it (within 1e-4 of an STL's bounding box diagonal; `block.move_vertex` otherwise). Only `name` removes the surface. Writes a new checked topology into the same folder.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_surface,
        output_schema: schemas::block_edit_result,
        run: block::set_surface,
    },
    Tool {
        id: "block.set_edges",
        version: 1,
        action: Action::WriteFiles,
        summary: "Keep or relax edges of an STL or STEP surface of a block topology (virtual topology, B2). Every edge where two faces of the surface meet (STEP edge numbers; STL crease numbers) has a class that `block.check` lists with its reason under `surface_edges`: proposed automatically (split lines, tangent fillet borders and edges up to 30° are relaxed; sharper ones kept, unless shorter than a grid cell there or beside a face narrower than one). A kept edge is exact: straight block edges whose ends lie on it follow it and the grid nodes on it slide only along it. A relaxed edge is crossed: its two faces act as one surface. `class` keep, relax or auto (back to the proposal) for the `edges` named, or for every edge between two of the STEP `faces` (a face group). Writes a new checked topology into the same folder and lists each edge's class before and after.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: schemas::block_set_edges,
        output_schema: schemas::block_edit_result,
        run: block::set_edges,
    },
    Tool {
        id: "step.inspect",
        version: 1,
        action: Action::Read,
        summary: "List what a STEP file holds for block surfaces of kind `step` (B2, STP-07): its unit, precision and originating system, its bodies (solids and surface models) with their face numbers, and every face by number (the file's reading order) with its body, surface kind and size (plane normal, cylinder and cone radius and axis, sphere, torus radii, B-spline degrees), loop and edge counts, a point on it and its approximate box in metres. A face whose loops cannot be trimmed says why (`not_trimmed`); faces on surfaces without an exact form here are listed under `skipped`. Writes nothing.",
        legacy_name: None,
        outputs: &[],
        input_schema: || schemas::input(json!({"file": schemas::path()}), &[]),
        output_schema: || json!({"type": "object", "description": "`koflcraft.step-result` with unit, to_metre, precision, originating_system, bodies, faces and skipped"}),
        run: block::step_inspect,
    },
    Tool {
        id: "domain.bodies",
        version: 1,
        action: Action::Read,
        summary: "List the bodies of a STEP assembly and how they touch, as the start of a mesh with several regions (MD-06, MD-09, MD-10, MD-15, MD-19). The bodies are joined on their CAD faces: where two solids touch on the same plane or cylinder, the common area is found exactly (edges that lie on each other become one, faces are cut along each other) and listed as a contact with its area and the patch names its two sides get (`<a>_to_<b>`, `<b>_to_<a>`); the room that solids and caps (surface bodies over openings) close between them is a space, a fluid of the model, with its volume, the solids round it and its caps, named after the word its caps share (`water` for `water_inlet` and `water_outlet`). Every solid is listed with volume, box, its measured thickness, whether it can be swept from one face to the face opposite (`sweep`: a plate or a tube wall, else `refused` with the reason), the solids it touches and the spaces it bounds, every cap with its area and the space it closes. Nothing is moved or closed to make bodies touch: bodies that run into each other, faces that could not be joined (contacts on cones, spheres, tori and free-form faces are not joined yet) and open bodies are listed under `problems`, and `summary.joined` is false then. Areas and volumes are measured on triangles at `resolution` (default normal). Writes nothing.",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"file": schemas::path(), "resolution": schemas::resolution()}),
                &["resolution"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.domain-result` with unit, to_metre, resolution, summary (solids, caps, contacts, spaces, faces read and joined, triangles, joined), solids, caps, contacts, spaces, problems and notes"}),
        run: domain::bodies,
    },
    Tool {
        id: "domain.propose",
        version: 1,
        action: Action::Read,
        summary: "The table of regions of a STEP assembly, to accept or to change row by row before the mesh is built (MD-23, MD-24, MD-26). One row per region (every solid body and every closed space between the bodies, named as its cell zone will be): kind (a space is a fluid, a body a solid), material tag (of a body from the file, of a space from the name its openings share), the suggested mesher with the reason in a sentence, the wall layers, its volume and its interfaces (the regions it touches, each with the area; all are conformal). A fluid gets `polyhedral_layers`; a solid gets `polyhedral`, or `thin_prisms` when it is thin (its thickness, measured on its own surface as `domain.bodies` gives it, is under 4 cells of the largest cell size and under a quarter of its longest side) and can be swept: a plate between two parallel planes with upright sides, or a tube wall between two cylinders about one axis (`sweep` of the row: shape, exact thickness, direction, faces). A thin solid that cannot be swept (a housing with nozzles, a tank, a part with a step or a fillet) keeps `polyhedral`, and `reason` names the CAD face that is in the way. The sizes are `size.min` and `size.max` as in the mesh settings, else those `kofl mesh` takes at `size.level` (default coarse). Swept prisms are three cells through the thickness of a plate or a tube wall: `meshed_as` says what `kofl mesh` builds for the row and `cells_across` how well polyhedral cells would resolve the wall. To change kind, material or mesher give `regions`, the same list the mesh settings take as `domains.regions` (a name or a pattern with `*`, `kind`, `material`, `mesher`; a mesher that does not fit the row is refused); the answer is the table with the changes applied and, under `settings`, that list filled in for every region, ready to save as the settings file of `kofl mesh`. Refused when the bodies do not join (`domain.bodies` lists why). Writes nothing.",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({
                    "file": schemas::path(),
                    "resolution": schemas::resolution(),
                    "size": {
                        "type": "object",
                        "additionalProperties": false,
                        "description": "The cell sizes of the mesh, as `size` of the mesh settings; without them the sizes of `kofl mesh`",
                        "properties": {
                            "level": {"enum": ["coarse", "medium", "fine"]},
                            "min": {"type": "number", "exclusiveMinimum": 0},
                            "max": {"type": "number", "exclusiveMinimum": 0}
                        }
                    },
                    "regions": {
                        "type": "array",
                        "description": "The rows to change, as `domains.regions` of the mesh settings",
                        "items": {
                            "type": "object",
                            "additionalProperties": false,
                            "required": ["name"],
                            "properties": {
                                "name": {"type": "string", "minLength": 1, "description": "The name of a region, or a pattern with * for any run of characters"},
                                "kind": {"enum": ["fluid", "solid", "porous"]},
                                "material": {"type": "string", "minLength": 1},
                                "mesher": {"enum": ["polyhedral_layers", "polyhedral", "thin_prisms"], "description": "Your own pick for the row: a fluid takes polyhedral_layers, a solid polyhedral or thin_prisms (a body that can be swept)"}
                            }
                        }
                    }
                }),
                &["resolution", "size", "regions"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.domain-proposal` with unit, to_metre, resolution, size (min, max, level, from, thin_below), summary (regions, fluids, solids, thin, swept), regions (name, kind, material, material_from, mesher, meshed_as, layers, volume, interfaces, reason, changed; a solid also thickness, cells_across and outside, a fluid its openings), settings (domains.regions) and notes"}),
        run: domain::propose,
    },
    Tool {
        id: "motion.build",
        version: 1,
        action: Action::StartBuild,
        summary: "Write a motion bundle (`koflcraft.motion-bundle` 0.4, docs/motion-bundle.md, MOT-01 to MOT-12, MOT-16, MOT-18 to MOT-23, MOT-25) into a new directory: the meshes of one cycle of a flow with a body on a prescribed periodic path, for FoehnCraft. `config.case` = `mesh` takes mesh files of any geometry (`meshes`: a file and its `rest` angle each; `bodies`: patches, sliding patches, axis and law of each body; `weights`: `rbf` by default, or `harmonic`, `graded`, `biharmonic`, `idw`) and certifies each against `limits` raised to its own worst value at rest; `config.case` = `stl` plans the meshes itself: it moves an STL (`geometry`, its patch map, `kofl mesh` `settings`) with the bodies (body facets rigid, sliding facets stretched along the axis), meshes it with `kofl mesh` where the plan needs a mesh, marches each mesh until a limit breaks and starts the next epoch there (`plan`: `step`, `placement` `both_ways` (default: the mesh is stored ahead and serves both ways) or `start`, `max_epoch`, `max_meshes`, or the `epochs` of an earlier plan); the moved STLs, their meshes and `plan.json` go to `work` (default `<output>-plan`); every other `config.case` is a generated test geometry, built by the block mesher as rings about the x axis: `cylinder_piston` (a closed cylinder between a flat head and a piston on a crank-slider; `bore`, `stroke`, `rod`, `pin_offset`, `crank_offset`, `compression_ratio`) or `valve_in_pipe` (a pipe with a narrower port, a stem and a flat valve head that opens into the pipe; the radii, lengths and `lift_min`, `lift_max`; `closed` (`from`, `to`, degrees) closes the valve in that part of the cycle: the gap at the smallest lift is cut along the edge of the port into the two walls `seat_port` and `seat_pipe`, so no gas passes, with one event where it closes and one where it opens). `motion` replaces the default law (`crank_slider` with `pin_offset` and `crank_offset` and the crank angle from true top dead centre, `harmonic`, or a periodic `table` with `linear`, `cubic_periodic` or `monotone_cubic` interpolation). Without `layers` the bundle has one mesh (`epoch_000.vtkhdf`) whose nodes follow the body by their weight (the point array `weight_<body>`); with `layers` (`spacing`, `growth`, `min`) the cell layers between head and piston, or seat and valve head, stay near `spacing`: an event renews the mesh when a layer leaves `spacing / growth` to `spacing * growth`, and a transfer file (`transfer_<k>.h5`) holds the overlap volumes and centroids between the cells of the two meshes: exact layer overlaps (`transfer` = `layers`, the default), or overlaps of general polyhedra as `motion.transfer` computes them (`polyhedral`). `alternate` (`radial_cells`, `core_fraction`) gives every second mesh another cross-section between the same walls, so its events are polyhedral. Every mesh is moved through its valid range without flow and certified (`certificate` in `motion.json`: smallest volume ratio, non-orthogonality, aspect ratio, clearance, boundary deviation, against `limits`); the build fails with `MOT001` when a limit breaks or a transfer does not close. Also writes `motion.json` (the index) and `mesh-evidence.json`.",
        legacy_name: None,
        outputs: &["output", "work"],
        input_schema: || {
            schemas::input(
                json!({"config": schemas::motion_config(), "output": schemas::path(),
                       "work": schemas::path()}),
                &["work"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.motion-result`: epochs, events with their closure, the worst certificate numbers, files with their BLAKE3 digest, `next`"}),
        run: motion::build,
    },
    Tool {
        id: "motion.check",
        version: 1,
        action: Action::Read,
        summary: "Replay a motion bundle from its files alone, without flow (docs/motion-bundle.md, section 8): the BLAKE3 digest of every file, every motion law against its check values, the chain of epochs over one period, the weights of every patch against the four patch lists (exactly 1 on a body's own patches, exactly 0 on fixed ones), every certificate row and expected domain volume computed again from the moved nodes, and the four closure measures (rows, columns, moments, identity) and the domain volume of every transfer. A bundle that cannot be read fails with `MOT002`; a bundle that reads but fails a check fails with `MOT003`, and the result holds the full report with every failure as a sentence.",
        legacy_name: None,
        outputs: &[],
        input_schema: || schemas::input(json!({"bundle": schemas::path()}), &[]),
        output_schema: || json!({"type": "object", "description": "`koflcraft.motion-result`: `passed`, `failures`, and what was measured per law, epoch and event"}),
        run: motion::check,
    },
    Tool {
        id: "motion.transfer",
        version: 1,
        action: Action::StartBuild,
        summary: "Write the hand-over between two meshes of the same domain into a new directory (MOT-14 to MOT-17, docs/motion-bundle.md, sections 6 and 8): for every cell of the mesh `new` the overlap volume and the overlap centroid with every cell of the mesh `old` it meets, as `transfer.h5` (`koflcraft.motion-transfer` 0.3, the file of an event of a motion bundle) with the report `transfer.json`. `old` and `new` are mesh files as KoflCraft writes them (`foehncraft.vtkhdf` of a mesh directory, `epoch_<k>.vtkhdf` of a motion bundle) or SU2 meshes as FoehnCraft reads them (cells in the order of the file; a 2D file is extruded one layer from z = 0 to `thickness`, FoehnCraft's `mesh.thickness`), with any cells: hexahedra, prisms, polyhedra, also cells that are not convex. A cell that is the same in both meshes becomes an identity cell. Every side decision of the clipping is exact, so faces in one plane and shared edges need no tolerance. The operator is measured before it is written (rows, columns, moments, identity and the two domain volumes); above `closure` (default 1e-10) the call fails with `MOT004` and writes nothing, which is what two meshes that do not bound the same domain give. `back` adds `transfer_back.h5`, the same overlaps from `new` to `old`. The estimate counts the cells of `new`. Boundary faces have no transfer.",
        legacy_name: None,
        outputs: &["output"],
        input_schema: || {
            schemas::input(
                json!({"old": schemas::path(), "new": schemas::path(), "output": schemas::path(),
                       "closure": {"type": "number", "exclusiveMinimum": 0},
                       "back": {"type": "boolean"},
                       "thickness": {"type": "number", "exclusiveMinimum": 0}}),
                &["closure", "back", "thickness"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.motion-result`: `cells` (identity, rows, pairs), `closure` (rows, columns, moments, identity, domain_volume), `method`, `back` when asked for, files with their BLAKE3 digest, `next`"}),
        run: motion::transfer,
    },
    Tool {
        id: "mesh.estimate",
        version: 1,
        action: Action::Read,
        summary: "Estimate a build before it runs (AG-15): the cell count of a start-build tool's input (exact unless `cells_basis` says otherwise: polyhedral ducts), rough memory and output bytes, and the files it would write. `kofl --check COMMAND` prints it instead of running the build.",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"tool": {"type": "string"}, "input": {"type": "object"}}),
                &[],
            )
        },
        output_schema: || {
            schemas::object_schema(json!({
                "format": {"const": "koflcraft.estimate"}, "format_version": {"type": "string"},
                "tool": {"type": "string"}, "cells": {"type": "integer", "minimum": 0},
                "cells_basis": {"type": "string"}, "memory_bytes": {"type": "integer", "minimum": 0},
                "output_bytes": {"type": "integer", "minimum": 0}, "bytes_basis": {"type": "string"},
                "files": {"type": "array", "items": {"type": "string"}}
            }))
        },
        run: estimate::estimate,
    },
    Tool {
        id: "journal.replay",
        version: 1,
        action: Action::StartBuild,
        summary: "Run the calls of a journal again and report each one whose status, exit code or result digest differs from its record (AG-13). Outputs of the journal must not exist yet.",
        legacy_name: None,
        outputs: &[],
        input_schema: || {
            schemas::input(
                json!({"script": schemas::path(), "keep_going": {"type": "boolean"}}),
                &["keep_going"],
            )
        },
        output_schema: || json!({"type": "object", "description": "`koflcraft.replay`"}),
        run: journal::replay,
    },
];

/// The tool with this id (or legacy `mesh-mcp` name).
pub fn find(id: &str) -> Option<&'static Tool> {
    TOOLS
        .iter()
        .find(|t| t.id == id || t.legacy_name == Some(id))
}

fn nearest(id: &str) -> Option<&'static str> {
    // the id with the longest common prefix, as a hint
    TOOLS
        .iter()
        .map(|t| {
            let common =
                t.id.chars()
                    .zip(id.chars())
                    .take_while(|(a, b)| a == b)
                    .count();
            (common, t.id)
        })
        .max_by_key(|&(c, _)| c)
        .filter(|&(c, _)| c > 0)
        .map(|(_, id)| id)
}

/// The result envelope of a call.
#[derive(Clone, Debug, Serialize, PartialEq)]
pub struct Envelope {
    pub format: String,
    pub format_version: String,
    pub tool: String,
    pub tool_version: u32,
    /// `finished` or `error`.
    pub status: String,
    pub exit_code: i32,
    pub result: Value,
    pub diagnostics: Vec<Diagnostic>,
    pub limitations: Vec<String>,
    #[serde(skip)]
    pub seconds: f64,
}

impl Envelope {
    pub fn error(tool: &str, version: u32, d: Diagnostic) -> Self {
        Self {
            format: RESULT_FORMAT.into(),
            format_version: FORMAT_VERSION.into(),
            tool: tool.into(),
            tool_version: version,
            status: "error".into(),
            exit_code: 1,
            result: Value::Null,
            diagnostics: vec![d],
            limitations: Vec::new(),
            seconds: 0.0,
        }
    }

    pub fn ok(&self) -> bool {
        self.status == "finished"
    }
}

/// Run a tool by id with a JSON input.
pub fn call(id: &str, input: Value, ctx: &Context) -> Envelope {
    let Some(tool) = find(id) else {
        let hint = nearest(id).map_or(String::new(), |n| format!(" (nearest: {n})"));
        return Envelope::error(
            id,
            0,
            Diagnostic::new("unknown_tool", format!("no tool {id}{hint}")),
        );
    };
    let start = Instant::now();
    let input = if input.is_null() { json!({}) } else { input };
    let mut envelope = match (tool.run)(input, ctx) {
        Ok(result) => Envelope {
            format: RESULT_FORMAT.into(),
            format_version: FORMAT_VERSION.into(),
            tool: tool.id.into(),
            tool_version: tool.version,
            status: "finished".into(),
            exit_code: 0,
            limitations: mesh::limitations(tool.id, &result),
            result,
            diagnostics: Vec::new(),
            seconds: 0.0,
        },
        Err(mut d) => {
            let report = d.report.take();
            let mut e = Envelope::error(tool.id, tool.version, d);
            if let Some(r) = report {
                e.result = *r;
            }
            e
        }
    };
    envelope.seconds = start.elapsed().as_secs_f64();
    envelope
}

/// Print the progress lines of long steps (a smoother that runs longer
/// than half a minute) on standard error, for the rest of the process.
/// The command line does; the MCP server does not.
pub fn show_progress_on_stderr() {
    mesh_engine::progress::set_sink(|line| eprintln!("{line}"));
}

/// `system.info`.
pub fn system_info() -> Value {
    json!({
        "format": "koflcraft.info",
        "format_version": FORMAT_VERSION,
        "version": env!("CARGO_PKG_VERSION"),
        "commit": option_env!("KOFL_COMMIT").unwrap_or("unknown"),
        "platform": format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH),
        "debug_assertions": cfg!(debug_assertions),
    })
}

/// `system.commands`: the catalogue (`koflcraft.tool-catalogue`).
pub fn catalogue() -> Value {
    json!({
        "format": CATALOGUE_FORMAT,
        "format_version": FORMAT_VERSION,
        "tools": TOOLS.iter().map(|t| json!({
            "id": t.id,
            "version": t.version,
            "action": t.action,
            "summary": t.summary,
            "legacy_name": t.legacy_name,
            "input_schema": t.input_schema(),
            "output_schema": t.output_schema(),
        })).collect::<Vec<_>>()
    })
}

/// `diag.codes` (`koflcraft.codes`).
pub fn codes() -> Value {
    json!({ "format": "koflcraft.codes", "format_version": FORMAT_VERSION, "codes": CODES })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: ids are unique, dotted `area.verb`, and so are legacy
    /// names; a duplicate id would make dispatch ambiguous.
    #[test]
    fn ids_are_unique_and_dotted() {
        let mut ids: Vec<_> = TOOLS.iter().map(|t| t.id).collect();
        assert!(ids.iter().all(|id| {
            let (a, b) = id.split_once('.').unwrap();
            !a.is_empty()
                && !b.is_empty()
                && id
                    .chars()
                    .all(|c| c.is_ascii_lowercase() || c == '.' || c == '_')
        }));
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), TOOLS.len());
    }

    /// Invariant: an unknown id and a wrong input end in an error envelope
    /// with TOOL001 / TOOL002, never a panic or a success.
    #[test]
    fn unknown_tools_and_bad_inputs_are_diagnosed() {
        let ctx = Context::cli();
        let e = call("mesh.genrate", json!({}), &ctx);
        assert_eq!(
            (e.status.as_str(), e.diagnostics[0].code),
            ("error", "TOOL001")
        );
        assert!(e.diagnostics[0].message.contains("mesh.generate"));
        let e = call("mesh.check", json!({"artifact": 3}), &ctx);
        assert_eq!(e.diagnostics[0].code, "TOOL002");
        let e = call("mesh.check", json!({"artifact": "a", "extra": 1}), &ctx);
        assert_eq!(e.diagnostics[0].code, "TOOL002");
    }

    /// Invariant: every input schema is a closed object whose required
    /// fields exist, so the MCP listing and `docs/tools.md` are usable.
    #[test]
    fn schemas_are_closed_objects() {
        for t in TOOLS {
            let s = t.input_schema();
            assert_eq!(s["type"], "object", "{}", t.id);
            assert_eq!(s["additionalProperties"], false, "{}", t.id);
            for r in s["required"].as_array().unwrap() {
                assert!(s["properties"][r.as_str().unwrap()].is_object(), "{}", t.id);
            }
        }
    }
}
