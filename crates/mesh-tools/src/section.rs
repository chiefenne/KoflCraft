//! The 2D route of `mesh.build` and the tools of the section file
//! (`section.propose`, `section.set`; requirements section 4h).
//!
//! `kofl mesh PART OUT` finds out itself whether the part is 2D (PL-01): a
//! STEP file or a bare STL that is one section of a constant thickness,
//! thinner than its section is wide in any direction, with no patch map
//! given or beside it, is meshed in 2D, and the answer says so and names
//! the switch (`dimension`). A section file (`koflcraft.section`) as the
//! geometry is always meshed in 2D.

use std::path::Path;

use mesh_engine::mesh2d::blocks::{self, BLOCKS_FORMAT};
use mesh_engine::mesh2d::edit::{self, Change};
use mesh_engine::mesh2d::settings::{BlockLayout, Cells, Dimension, Plan, Quads, Sides};
use mesh_engine::mesh2d::{self, Part, SECTION_FORMAT, Section, build, change};
use mesh_engine::settings::{self, MeshSettings};
use mesh_engine::{Units, step_input, surface};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::build::{BuildInput, has_extension, is_surface, pretty, sibling_map, write_into};
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

/// A 2D build, ready to run.
pub(crate) struct Prepared2d {
    pub section: Section,
    pub plan: Plan,
    pub settings: MeshSettings,
    /// How the part came to be meshed in 2D, in words.
    pub why: String,
    /// Where the names are from, in words.
    pub names_from: String,
    /// Only the proposal of the blocks, no mesh (`plan`, PL-22).
    pub plan_only: bool,
    /// The blocks were just changed: what the engineer is told about it,
    /// and none of them may be given up (PL-23).
    pub changed: Option<Vec<String>>,
}

/// The settings of a build with the overrides of the call.
fn settings_of(i: &BuildInput, ctx: &Context) -> Result<MeshSettings, Diagnostic> {
    let mut s: MeshSettings = match &i.settings {
        Some(path) => json_file(ctx, path)?,
        None => MeshSettings::default(),
    };
    if i.level.is_some() {
        s.size.level = i.level;
    }
    if i.min_size.is_some() {
        s.size.min = i.min_size;
    }
    if i.max_size.is_some() {
        s.size.max = i.max_size;
    }
    if i.handoff.is_some() {
        s.output.handoff = i.handoff;
    }
    if i.paraview.is_some() {
        s.output.paraview = i.paraview;
    }
    if i.gmsh.is_some() {
        s.output.gmsh = i.gmsh;
    }
    if i.units.is_some() {
        s.units = i.units;
    }
    if i.dimension.is_some() {
        s.dimension = i.dimension;
    }
    if i.cells.is_some() {
        s.mesh2d.cells = i.cells;
    }
    Ok(s)
}

fn not_2d(what: &str) -> Diagnostic {
    Diagnostic::new(
        "invalid_arguments",
        format!(
            "{what} belongs to the 3D meshers, and this part is meshed in 2D; leave it out, or mesh the part in 3D with --dimension 3d"
        ),
    )
}

/// The section file beside a part: `<name>.section.json`, when it was made
/// from this very file.
fn sibling_section(
    ctx: &Context,
    geometry: &str,
    digest: &str,
) -> (Option<(String, Section)>, Option<String>) {
    let path = Path::new(geometry);
    let Some(stem) = path.file_stem() else {
        return (None, None);
    };
    let candidate = path
        .with_file_name(format!("{}.section.json", stem.to_string_lossy()))
        .to_string_lossy()
        .into_owned();
    let Ok(bytes) = ctx.read(&candidate) else {
        return (None, None);
    };
    match build::read_section(&bytes) {
        Ok(s) if s.source.sha256.as_deref() == Some(digest) => (Some((candidate, s)), None),
        Ok(_) => (
            None,
            Some(format!(
                "{candidate} was made from another version of {geometry} and was not used"
            )),
        ),
        Err(_) => (
            None,
            Some(format!(
                "{candidate} is not a section file and was not used"
            )),
        ),
    }
}

fn in_words(section: &Section) -> String {
    let n = section.plane.normal;
    let plane = if n == [0.0, 0.0, 1.0] {
        "the x-y plane".to_owned()
    } else if n == [1.0, 0.0, 0.0] {
        "the y-z plane".to_owned()
    } else if n == [0.0, 1.0, 0.0] {
        "the z-x plane".to_owned()
    } else {
        format!("the plane across ({:.4}, {:.4}, {:.4})", n[0], n[1], n[2])
    };
    match section.thickness {
        Some(t) => format!(
            "one section in {plane}, {} {} thick",
            round(t),
            section.units.name()
        ),
        None => format!("a flat face in {plane}, without thickness"),
    }
}

fn round(x: f64) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    let digits = 6 - x.abs().log10().ceil() as i32;
    let f = 10f64.powi(digits);
    (x * f).round() / f
}

/// Whether the call is a 2D build, and if so everything it needs. `None`:
/// the 3D meshers take it.
pub(crate) fn prepare(i: &BuildInput, ctx: &Context) -> Result<Option<Prepared2d>, Diagnostic> {
    let found = prepare_2d(i, ctx)?;
    if found.is_none() && i.cells.is_some() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "--cells chooses the cells of a 2D part, and {} is meshed in 3D (--dimension 2d meshes the section of a part that has one)",
                i.geometry
            ),
        )
        .with_path(&i.geometry));
    }
    Ok(found)
}

fn prepare_2d(i: &BuildInput, ctx: &Context) -> Result<Option<Prepared2d>, Diagnostic> {
    let is_json = has_extension(&i.geometry, "json");
    let given: Option<Section> = if is_json {
        let value: Value = json_file(ctx, &i.geometry)?;
        if value["format"] == BLOCKS_FORMAT {
            return prepare_blocks(i, value, ctx).map(Some);
        }
        if value["format"] == SECTION_FORMAT {
            let section: Section = serde_json::from_value(value)
                .map_err(|e| Diagnostic::new("invalid_json", e).with_path(&i.geometry))?;
            section.check()?;
            Some(section)
        } else {
            return Ok(None);
        }
    } else {
        None
    };
    if given.is_none() && (!is_surface(&i.geometry) || crate::flow::is_flow_file(&i.geometry)) {
        return Ok(None);
    }
    let s = settings_of(i, ctx)?;
    let asked = s.dimension;
    // the keys of the 2D mesher in the settings; the flag --cells alone
    // is answered by `prepare`
    let keys_2d = {
        let mut m = s.mesh2d.clone();
        if i.cells.is_some() {
            m.cells = None;
        }
        m != MeshSettings::default().mesh2d
    };
    // what speaks for 3D in the call itself
    let call_3d = [
        (i.patches.is_some(), "--patches"),
        (i.mesher.is_some(), "--mesher"),
        (i.confirm == Some(true), "--confirm"),
        (i.resolution.is_some(), "--resolution"),
        (i.space.is_some(), "--space"),
    ]
    .into_iter()
    .find(|c| c.0)
    .map(|c| c.1);
    let (section, why, names_from) = match given {
        Some(section) => {
            if asked == Some(Dimension::Three) {
                return Err(Diagnostic::new(
                    "invalid_arguments",
                    format!("{} is a section file, a 2D part; --dimension 3d meshes the part it was made from", i.geometry),
                )
                .with_path(&i.geometry));
            }
            let from = format!(
                "{}{}",
                i.geometry,
                if section.confirmed {
                    ""
                } else {
                    " (proposed by the tool, not confirmed)"
                }
            );
            (section, "the geometry is a section file".to_owned(), from)
        }
        None => {
            if asked == Some(Dimension::Three) {
                if keys_2d {
                    return Err(Diagnostic::new(
                        "invalid_arguments",
                        "mesh2d holds the settings of the 2D mesher, and dimension is 3d",
                    ));
                }
                return Ok(None);
            }
            let forced = asked == Some(Dimension::Two);
            // not asked: only a part that nothing marks as 3D
            if !forced && (call_3d.is_some() || has_extension(&i.geometry, "vtkhdf")) {
                if keys_2d {
                    return Err(Diagnostic::new(
                        "invalid_arguments",
                        "mesh2d holds the settings of the 2D mesher; --dimension 2d meshes this part in 2D",
                    ));
                }
                return Ok(None);
            }
            let data = ctx.read(&i.geometry)?;
            let digest = surface::source_digest(&data)?;
            let named_3d = !forced
                && (sibling_map(ctx, &i.geometry, &digest).is_some() || named_solids(&data));
            let units = if step_input::is_step(&data) {
                Units::Metres
            } else {
                settings::units_of(&data, &s)?.0
            };
            let found = if named_3d {
                None
            } else {
                Some(mesh2d::part(&data, units)?)
            };
            let (section, why) = match found {
                Some(Part::Section(section, _)) if forced || mesh2d::thin(&section)? => {
                    let why = if forced {
                        format!(
                            "dimension 2d was asked for; the part is {}",
                            in_words(&section)
                        )
                    } else if section.thickness.is_none() {
                        format!("the part is {}, so it is meshed in 2D", in_words(&section))
                    } else {
                        format!(
                            "the part is {}: thinner than its section is wide, so it is meshed in 2D (--dimension 3d meshes it in 3D)",
                            in_words(&section)
                        )
                    };
                    (*section, why)
                }
                other => {
                    let reason = match other {
                        Some(Part::No(reason)) => reason,
                        Some(Part::Section(..)) => "it is one section, but not thinner than that section is wide: a duct along its length (--dimension 2d meshes its section)".to_owned(),
                        None => "its faces carry names for a 3D mesh (a patch map beside it, or named solids)".to_owned(),
                    };
                    if forced {
                        return Err(Diagnostic::new(
                            "invalid_arguments",
                            format!("{} is not a 2D part: {reason}", i.geometry),
                        )
                        .with_path(&i.geometry));
                    }
                    if keys_2d {
                        return Err(Diagnostic::new(
                            "invalid_arguments",
                            format!(
                                "mesh2d holds the settings of the 2D mesher, and {} is meshed in 3D: {reason}",
                                i.geometry
                            ),
                        ));
                    }
                    return Ok(None);
                }
            };
            // the names: the section file beside the part, else proposed
            match sibling_section(ctx, &i.geometry, &digest) {
                (Some((path, mut named)), _) => {
                    // the geometry of the part as it is read now, the
                    // names of the file
                    named.units = section.units;
                    let from = format!(
                        "{path}{}",
                        if named.confirmed {
                            ""
                        } else {
                            " (proposed by the tool, not confirmed)"
                        }
                    );
                    (named, why, from)
                }
                (None, note) => {
                    let mut from = "proposed by the tool (section.set changes them)".to_owned();
                    if let Some(note) = note {
                        from = format!("{from}; {note}");
                    }
                    (section, why, from)
                }
            }
        }
    };
    if let Some(flag) = call_3d {
        return Err(not_2d(flag));
    }
    let plan = mesh2d::settings::plan(&section, &s, i.level)?;
    let plan_only = i.plan == Some(true);
    if plan_only {
        // the plan of a 2D part is the proposal of its blocks
        let without = match (plan.cells, plan.quads) {
            (Cells::Triangles, _) => Some(
                "a mesh of triangles has no blocks; add --cells quads to see the blocks of a mesh of quads before it is made",
            ),
            (Cells::Quads, Quads::Free) => Some(
                "mesh2d.quads is \"free\" in the settings, which asks for free quads without blocks; take the key out to see the blocks",
            ),
            (Cells::Quads, Quads::Blocks) => None,
        };
        if let Some(without) = without {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!("--plan shows the blocks of a 2D part, and {without}"),
            ));
        }
    }
    Ok(Some(Prepared2d {
        section,
        plan,
        settings: s,
        why,
        names_from,
        plan_only,
        changed: None,
    }))
}

/// A build from a file of blocks (`koflcraft.section-blocks`, PL-23): the
/// section and the blocks are the file's, the settings those of the call or
/// the `settings.json` beside it.
fn prepare_blocks(i: &BuildInput, file: Value, ctx: &Context) -> Result<Prepared2d, Diagnostic> {
    let (section, given) =
        blocks::read(file).map_err(|e| Diagnostic::from(e).with_path(&i.geometry))?;
    let refuse = |what: &str| {
        Err(Diagnostic::new(
            "invalid_arguments",
            format!("{} is a file of 2D blocks: {what}", i.geometry),
        )
        .with_path(&i.geometry))
    };
    let mut i = i.clone();
    if i.settings.is_none() {
        let beside = Path::new(&i.geometry)
            .with_file_name("settings.json")
            .to_string_lossy()
            .into_owned();
        if ctx.read(&beside).is_err() {
            return refuse(&format!(
                "the sizes and the wall layers are read from the settings.json beside it, and {beside} is not there; name the settings with --settings FILE"
            ));
        }
        i.settings = Some(beside);
    }
    let from = i.settings.clone().unwrap_or_default();
    let mut s = settings_of(&i, ctx)?;
    if s.dimension == Some(Dimension::Three) || s.mesh2d.cells == Some(Cells::Triangles) {
        return refuse("it is meshed in 2D and with quads only");
    }
    if s.mesh2d.quads == Some(Quads::Free) {
        return refuse(&format!(
            "mesh2d.quads is \"free\" in {from}, which asks for no blocks; take the key out"
        ));
    }
    if let Some(flag) = [
        (i.patches.is_some(), "--patches"),
        (i.mesher.is_some(), "--mesher"),
        (i.confirm == Some(true), "--confirm"),
        (i.resolution.is_some(), "--resolution"),
        (i.space.is_some(), "--space"),
    ]
    .into_iter()
    .find(|c| c.0)
    {
        return Err(not_2d(flag.1));
    }
    s.mesh2d.cells = Some(Cells::Quads);
    let mut plan = mesh2d::settings::plan(&section, &s, i.level)?;
    plan.given = Some(given);
    Ok(Prepared2d {
        names_from: format!("the section in {}", i.geometry),
        section,
        plan,
        settings: s,
        why: format!(
            "the geometry is a file of 2D blocks; its sizes and wall layers are from {from}"
        ),
        plan_only: i.plan == Some(true),
        changed: None,
    })
}

/// An ASCII STL of several named solids: its faces were named for 3D.
fn named_solids(data: &[u8]) -> bool {
    if step_input::is_step(data) || surface::is_surface_file(data) {
        return false;
    }
    mesh_engine::mesh2d::stl_solids(data) > 1
}

/// The settings as they were used, every choice written out: `laid` is the
/// layout the blocks have, so the same settings lay the same blocks.
fn written(p: &Prepared2d, laid: Option<BlockLayout>) -> MeshSettings {
    let mut s = p.settings.clone();
    let plan = &p.plan;
    s.format = Some(settings::SETTINGS_FORMAT.to_owned());
    s.format_version = Some(settings::SETTINGS_VERSION_2D);
    s.dimension = Some(Dimension::Two);
    s.units = (p.section.source.kind != "step").then_some(p.section.units);
    s.size.level = Some(plan.level);
    s.size.max = Some(plan.size.max);
    s.size.min = Some(plan.size.min);
    s.mesh2d.cells = Some(plan.cells);
    s.mesh2d.quads = matches!(plan.cells, Cells::Quads).then_some(plan.quads);
    // the layout only where there are blocks to lay
    s.mesh2d.layout = matches!((plan.cells, plan.quads), (Cells::Quads, Quads::Blocks))
        .then(|| laid.or(plan.layout).unwrap_or_default());
    s.mesh2d.cells_per_circle = Some(plan.size.per_circle);
    s.mesh2d.cells_across_gap = Some(plan.size.across_gap);
    s.mesh2d.growth = Some(plan.size.growth);
    s.mesh2d.fan_above = Some(plan.fan_above_deg);
    s.layers.count = Some(plan.wall_layers.0);
    s.layers.first_height = plan.wall_layers.1;
    s.layers.growth = Some(plan.wall_layers.2);
    s.mesh2d.extrude.layers = Some(plan.levels.len() - 1);
    s.mesh2d.extrude.sides = Some(plan.sides);
    s.mesh2d.extrude.thickness = plan.levels.last().copied();
    s.output.handoff = Some(s.output.handoff.unwrap_or_default());
    s
}

/// The cells a 2D build would make: the section is meshed for it.
pub(crate) fn cells(p: &Prepared2d) -> Result<usize, Diagnostic> {
    let (flat, _) = build::mesh(&p.section, &p.plan)?;
    Ok(flat.cells.len() * (p.plan.levels.len() - 1))
}

/// The two layouts of the blocks in the answer of a plan: their numbers,
/// the better one and how the other is picked (PL-19, PL-20, PL-22).
fn layouts_note(this: BlockLayout, summary: &Value, comparison: &Value) -> String {
    let that = this.other();
    let other = &comparison["alternatives"][0];
    if other["laid"] != true {
        return format!(
            " The blocks are laid from the {}; the {} no layout for this part: {}.",
            this.words(),
            match that {
                BlockLayout::CentreLines => "centre lines give",
                BlockLayout::CrossField => "cross field gives",
            },
            other["why_not"].as_str().unwrap_or("no reason was given")
        );
    }
    let numbers = |s: &Value| {
        format!(
            "{} blocks, {} cells in the section, worst cell {:.2}{}, {} irregular nodes",
            s["blocks"],
            s["cells"],
            s["least_scaled_jacobian"].as_f64().unwrap_or(0.0),
            match s["flagged_cells"].as_u64().unwrap_or(0) {
                0 => String::new(),
                n => format!(" ({n} below the good limit)"),
            },
            s["irregular_nodes"]["total"]
        )
    };
    let better = if comparison["better"]["layout"] == that.name() {
        that
    } else {
        this
    };
    format!(
        " Two layouts were laid, both in the picture. 1, chosen, from the {}: {}. 2, the alternative, from the {}: {}. The better one is the {}: {}.",
        this.words(),
        numbers(summary),
        that.words(),
        numbers(&other["summary"]),
        better.words(),
        comparison["better"]["why"].as_str().unwrap_or(""),
    )
}

/// `mesh.build` of a 2D part.
pub(crate) fn run(i: &BuildInput, p: Prepared2d, ctx: &Context) -> Run {
    let (dir, name) = ctx.target(&i.output)?;
    let asked = &p.settings.output;
    let out = build::Output {
        handoff: asked.handoff.unwrap_or_default(),
        paraview: asked.paraview.unwrap_or(false),
        gmsh: asked.gmsh.unwrap_or(false),
        dir: &dir,
        name: &name,
        keep_blocks: p.changed.is_some(),
    };
    let to = i.output.trim_end_matches('/');
    let names: Vec<Value> = p
        .section
        .boundaries
        .iter()
        .map(|b| json!({"name": b.name, "role": b.role, "moving": b.moving, "why": b.why}))
        .collect();
    if p.plan_only {
        let made = build::propose(&p.section, &p.plan, &out)?;
        let layout = made.layout.unwrap_or_default();
        let s = written(&p, Some(layout));
        let settings_file = write_into(ctx, &i.output, "settings.json", &pretty(&s)?)?;
        let blocks = made.blocks.unwrap_or(Value::Null);
        let places = blocks["free_quads"]["places"].as_u64().unwrap_or(0);
        let free_note = match places {
            0 => String::new(),
            n => format!(
                " {} free quads in place of blocks, {:.1} % of the area, orange and numbered in the picture, with the reason below it.",
                if n == 1 {
                    "1 place gets".to_owned()
                } else {
                    format!("{n} places get")
                },
                100.0
                    * blocks["free_quads"]["share_of_area"]
                        .as_f64()
                        .unwrap_or(0.0)
            ),
        };
        let flagged_note = match blocks["flagged_blocks"].as_u64().unwrap_or(0) {
            0 => String::new(),
            1 => " 1 block has a cell below the good limit of the scaled Jacobian (yellow)."
                .to_owned(),
            n => format!(
                " {n} blocks have a cell below the good limit of the scaled Jacobian (yellow)."
            ),
        };
        let irregular = &blocks["irregular_nodes"];
        let comparison = made.comparison.unwrap_or(Value::Null);
        let given = p.plan.given.is_some();
        let layouts = if given {
            String::new()
        } else {
            layouts_note(layout, &blocks, &comparison)
        };
        let pick = if comparison["alternatives"][0]["laid"] == true {
            format!(
                " To mesh the alternative instead, set mesh2d.layout to \"{}\" in {to}/settings.json and run the same command.",
                layout.other().name()
            )
        } else {
            String::new()
        };
        // blocks that were given are meshed from their file
        let command = if given {
            format!("kofl mesh {to}/blocks.json NEW_OUTPUT_DIR")
        } else {
            format!(
                "kofl mesh {} NEW_OUTPUT_DIR --settings {to}/settings.json",
                i.geometry
            )
        };
        let next = format!(
            "Open {to}/blocks.svg: the blue lines are the edges of the {} blocks, the text in a block its number and its cells along the text and across, the blue numbers the corners, the dots the {} inner nodes where three or five cells meet (a mesh of quads of this section needs {} at least).{free_note}{flagged_note}{layouts} No mesh was written. To mesh these blocks: {command}.{pick} To set the cells of a block by hand: kofl section set-blocks {to}/blocks.json NEW_PLAN_DIR --cells NUMBER=ALONGxACROSS (12=20x8 gives block 12 20 cells along its text in the picture and 8 across); to move a corner: --move NUMBER=X,Y (17=2,-1 moves corner 17 by 2 in x and -1 in y; the picture has a ruler); to cut a block in two: --split NUMBER=across, or along its text (--split-row through the whole row); to give its place to free quads: --delete NUMBER. To change all blocks, edit {to}/settings.json (sizes, layers and zones move the blocks and their cells; mesh2d.quads = \"free\" gives free quads without blocks) and run --plan again. {to}/blocks.json lists every block with its corners, edges and cells.",
            blocks["blocks"].as_u64().unwrap_or(0),
            irregular["total"].as_u64().unwrap_or(0),
            irregular["fewest_possible"].as_u64().unwrap_or(0),
        );
        let next = match &p.changed {
            Some(notes) if !notes.is_empty() => format!("{}. {next}", notes.join(". ")),
            _ => next,
        };
        let mut files = made.files.clone();
        files.push("settings.json".to_owned());
        return Ok(json!({
            "schema_version": mesh_engine::SCHEMA_VERSION,
            "output": i.output,
            "mesher": {
                "default": "2d",
                "made": if given {
                    "plan only, no mesh: the blocks of the file, as kofl mesh makes them with these settings"
                } else {
                    "plan only, no mesh: the blocks of a mesh of quads, as kofl mesh makes them with these settings"
                },
                "why": p.why,
            },
            "patches": p.names_from,
            "names": names,
            "size_basis": p.plan.basis,
            "units": {
                "units": p.section.units.name(),
                "note": "the lengths of the settings and of blocks.json are in this unit",
            },
            "settings": settings_file,
            "section": format!("{to}/section.json"),
            "picture": format!("{to}/blocks.svg"),
            "blocks": {
                "file": format!("{to}/blocks.json"),
                "summary": blocks,
                "better": comparison["better"],
                "alternatives": comparison["alternatives"],
            },
            "would_mesh": {
                "cells": made.report["mesh"]["cells"],
                "cells_in_section": made.report["mesh"]["cells_in_section"],
                "quality": made.report["quality"],
            },
            // no mesh, so no report: the key stays, as in every answer
            "report": Value::Null,
            "files": files,
            "next": next,
        }));
    }
    let made = build::generate(&p.section, &p.plan, &out)?;
    let s = written(&p, made.layout);
    let settings_file = write_into(ctx, &i.output, "settings.json", &pretty(&s)?)?;
    let layers = p.plan.levels.len() - 1;
    let sides = match (p.plan.sides, layers) {
        (Sides::Symmetry, 1) => "One layer of cells over the thickness with a symmetry plane on either side (front, back): a 2D flow. mesh2d.extrude in the settings gives more layers and walls at the sides.".to_owned(),
        (Sides::Symmetry, n) => format!("{n} layers of cells over the thickness with a symmetry plane on either side (front, back)."),
        (Sides::Walls, n) => format!("{n} layers of cells over the thickness with walls at the two sides (front, back)."),
    };
    let listed = p
        .section
        .boundaries
        .iter()
        .map(|b| b.name.as_str())
        .collect::<Vec<_>>()
        .join(", ");
    let names_note = if p.section.confirmed {
        format!("The boundaries are {listed}.")
    } else {
        format!(
            "The names of the boundaries were proposed: {listed}. Look at them in {to}/mesh.svg; to change one, kofl section set {to}/section.json NEW.section.json --rename OLD=NEW (or --role, --moving, --split, --join, --pick), then kofl mesh NEW.section.json OUT."
        )
    };
    let quality = &made.report["quality"];
    let poor = quality["quad_scaled_jacobian"]["poor"]
        .as_u64()
        .unwrap_or(0)
        + quality["triangle_shape"]["poor"].as_u64().unwrap_or(0);
    let quality_note = if poor > 0 {
        format!(" {poor} cells are poor (see quality in {to}/report.json).")
    } else {
        String::new()
    };
    let (made_as, cells_note) = match p.plan.cells {
        Cells::Triangles => (
            "triangles with quad layers at the walls, pushed through the thickness (prisms and hexahedra)",
            " --cells quads makes quads only.".to_owned(),
        ),
        Cells::Quads => {
            let quads = &made.report["quads"];
            let irregular = &quads["irregular_nodes"];
            let total = irregular["total"].as_u64().unwrap_or(0);
            let fewest = irregular["fewest_possible"].as_u64().unwrap_or(0);
            let field = made.layout == Some(BlockLayout::CrossField);
            let from_file = format!(" The blocks are those of {}.", i.geometry);
            let by_itself = if p.plan.given.is_some() {
                from_file.as_str()
            } else if field && p.plan.layout.is_none() {
                " The centre lines, taken unless mesh2d.layout says otherwise, give no block for this part, so the blocks are from the cross field."
            } else {
                ""
            };
            if quads["method"] == "blocks and free quads" {
                let free = &quads["free_quads"];
                let places = free["regions"].as_array().map_or(0, Vec::len);
                (
                    if field {
                        "quads only: quad layers at the walls, blocks between the lines of the cross field of the rest and free quads where the blocks fail, pushed through the thickness (hexahedra)"
                    } else {
                        "quads only: quad layers at the walls, blocks along the centre lines of the rest and free quads where the blocks fail, pushed through the thickness (hexahedra)"
                    },
                    format!(
                        " The inside is meshed in {} blocks (their edges and cells: {to}/blocks.svg).{by_itself} {} free quads, {:.1} % of the area, tinted in {to}/mesh.svg: {}. At {total} inner nodes not four cells meet (a mesh of quads of this section needs {fewest} at least, a node with six cells counting as two). mesh2d.quads = \"free\" in the settings fills the inside with free quads instead.",
                        quads["blocks"]["count"].as_u64().unwrap_or(0),
                        if places == 1 {
                            "1 place has".to_owned()
                        } else {
                            format!("{places} places have")
                        },
                        100.0 * free["share_of_area"].as_f64().unwrap_or(0.0),
                        free["regions"][0]["why"]
                            .as_str()
                            .unwrap_or("see quads.free_quads in report.json")
                    ),
                )
            } else if quads["method"] == "blocks" {
                (
                    if field {
                        "quads only: quad layers at the walls and blocks between the lines of the cross field of the rest, pushed through the thickness (hexahedra)"
                    } else {
                        "quads only: quad layers at the walls and blocks along the centre lines of the rest, pushed through the thickness (hexahedra)"
                    },
                    format!(
                        " The inside is meshed in {} blocks (their edges and cells: {to}/blocks.svg; --plan shows them before a mesh is made, kofl section set-blocks changes single ones).{by_itself} At {total} inner nodes not four cells meet (a mesh of quads of this section needs {fewest} at least, a node with six cells counting as two). mesh2d.quads = \"free\" in the settings fills the inside with free quads instead.",
                        quads["blocks"]["count"].as_u64().unwrap_or(0)
                    ),
                )
            } else {
                let why = match quads["backup"]["why"].as_str() {
                    Some(why) => format!(" The blocks were tried first and not kept: {why}."),
                    None => String::new(),
                };
                (
                    "quads only: quad layers at the walls and free quads in the rest, pushed through the thickness (hexahedra)",
                    format!(
                        " The inside is filled with free quads: at {total} inner nodes not four cells meet (a mesh of quads of this section needs {fewest} at least, a node with six cells counting as two).{why}"
                    ),
                )
            }
        }
    };
    let next = format!(
        "Open {to}/mesh.svg to see the mesh, or {to}/{} in MurmelCraft; hand it to FoehnCraft. {names_note} {sides}{quality_note}{cells_note} To change the mesh, edit {to}/settings.json and run kofl mesh again with --settings.",
        out.handoff.file_name()
    );
    Ok(json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": i.output,
        "mesher": {
            "default": "2d",
            "made": made_as,
            "why": p.why,
        },
        "patches": p.names_from,
        "names": names,
        "size_basis": p.plan.basis,
        "units": {
            "units": p.section.units.name(),
            "note": "the mesh is written in metres; the lengths of the settings and of the report are in this unit",
        },
        "settings": settings_file,
        "section": format!("{to}/section.json"),
        "picture": format!("{to}/mesh.svg"),
        "blocks": made.blocks.as_ref().map(|summary| json!({
            "file": format!("{to}/blocks.json"),
            "picture": format!("{to}/blocks.svg"),
            "summary": summary,
        })),
        "report": made.report,
        "next": next,
    }))
}

// ------------------------------------------------------------ the tools

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ProposeInput {
    /// A STEP file, an STL or a surface file.
    pub geometry: String,
    /// The new section file (`NAME.section.json`).
    pub output: String,
    /// The unit of an STL's numbers (millimetres when absent).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<Units>,
}

pub(crate) fn picture_path(output: &str) -> String {
    let stem = output.strip_suffix(".json").unwrap_or(output).to_owned();
    format!("{stem}.svg")
}

fn write_new(ctx: &Context, path: &str, bytes: &[u8]) -> Result<Value, Diagnostic> {
    let (dir, name) = ctx.target(path)?;
    dir.write_new(&name, bytes)
        .map_err(|e| Diagnostic::io(e).with_path(path))?;
    Ok(json!({ "path": path, "blake3": mesh_engine::file_digest(bytes) }))
}

fn listing(section: &Section) -> Result<Value, Diagnostic> {
    let (lo, hi) = section.extent()?;
    let kinds = section.curve_counts();
    let lengths = section.lengths()?;
    let boundaries: Vec<Value> = section
        .boundaries
        .iter()
        .zip(lengths)
        .map(|(b, length)| {
            json!({
                "name": b.name,
                "role": b.role,
                "moving": b.moving,
                "edges": b.edges.len(),
                "length": length,
                "why": b.why,
            })
        })
        .collect();
    Ok(json!({
        "units": section.units.name(),
        "plane": section.plane,
        "thickness": section.thickness,
        "size": [hi[0] - lo[0], hi[1] - lo[1]],
        "loops": section.loops.len(),
        "curves": {"lines": kinds[0], "arcs": kinds[1], "smooth": kinds[2]},
        "recognised": section.source.recognised,
        "confirmed": section.confirmed,
        "boundaries": boundaries,
    }))
}

/// `section.propose`: the section of a part with the names proposed.
pub(crate) fn propose(input: Value, ctx: &Context) -> Run {
    let i: ProposeInput = decode(input)?;
    let data = ctx.read(&i.geometry)?;
    let units = if step_input::is_step(&data) {
        if i.units.is_some_and(|u| u != Units::Metres) {
            return Err(Diagnostic::new(
                "invalid_arguments",
                "a STEP file says its unit itself and is read in metres; leave units out",
            ));
        }
        Units::Metres
    } else {
        let s = MeshSettings {
            units: i.units,
            ..MeshSettings::default()
        };
        settings::units_of(&data, &s)?.0
    };
    let section = match mesh2d::part(&data, units)? {
        Part::Section(section, _) => *section,
        Part::No(reason) => {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!("{} is not a 2D part: {reason}", i.geometry),
            )
            .with_path(&i.geometry));
        }
    };
    let file = write_new(ctx, &i.output, &pretty(&section)?)?;
    let picture = picture_path(&i.output);
    let picture_file = write_new(ctx, &picture, section.picture()?.as_bytes())?;
    let needs: Vec<&str> = section
        .boundaries
        .iter()
        .filter(|b| b.role == mesh_engine::patches::PatchRole::Unspecified)
        .map(|b| b.name.as_str())
        .collect();
    let open = section.boundaries.iter().any(|b| {
        matches!(
            b.role,
            mesh_engine::patches::PatchRole::Inlet | mesh_engine::patches::PatchRole::Outlet
        )
    });
    let mut next = format!(
        "Open {picture} and check the names. Change them with section.set (kofl section set {} NEW.section.json --rename OLD=NEW, --role NAME=ROLE, --moving NAME, --split NAME, --join NEW=A,B, --pick NAME=X,Y); mesh with kofl mesh {} OUT.",
        i.output, i.output
    );
    if !open {
        next = format!(
            "No open end was found: every edge of the outer loop is a wall. Give the inlet and the outlet their role with --pick and --role. {next}"
        );
    }
    if !needs.is_empty() {
        next = format!("{} need a role. {next}", needs.join(", "));
    }
    Ok(json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": file,
        "picture": picture_file,
        "found": in_words(&section),
        "section": listing(&section)?,
        "next": next,
    }))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetInput {
    pub section: String,
    /// The new section file.
    pub output: String,
    /// The changes, applied in order; none confirms the names as they are.
    #[serde(default)]
    pub changes: Vec<Change>,
}

/// `section.set`: change the names of a section; the new file is confirmed.
pub(crate) fn set(input: Value, ctx: &Context) -> Run {
    let i: SetInput = decode(input)?;
    let mut section = build::read_section(&ctx.read(&i.section)?)
        .map_err(|e| Diagnostic::from(e).with_path(&i.section))?;
    for (k, change) in i.changes.iter().enumerate() {
        edit::apply(&mut section, change).map_err(|e| {
            let d = Diagnostic::from(e);
            Diagnostic::new(d.name, format!("change {}: {}", k + 1, d.message))
        })?;
    }
    section.check()?;
    section.confirmed = true;
    let file = write_new(ctx, &i.output, &pretty(&section)?)?;
    let picture = picture_path(&i.output);
    let picture_file = write_new(ctx, &picture, section.picture()?.as_bytes())?;
    Ok(json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": file,
        "picture": picture_file,
        "changes": i.changes.len(),
        "section": listing(&section)?,
        "next": format!("The names are confirmed. Mesh with kofl mesh {} OUT.", i.output),
    }))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetBlocksInput {
    /// The file of the blocks (`blocks.json` of a plan).
    pub blocks: String,
    /// The new plan directory.
    pub output: String,
    #[serde(default)]
    pub changes: Vec<change::Change>,
    /// The settings; the `settings.json` beside the blocks when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settings: Option<String>,
}

/// `section.set_blocks`: change the blocks of a 2D part by hand (PL-23).
pub(crate) fn set_blocks(input: Value, ctx: &Context) -> Run {
    let i: SetBlocksInput = decode(input)?;
    let file: Value = json_file(ctx, &i.blocks)?;
    if file["format"] != BLOCKS_FORMAT {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{} is not a file of 2D blocks; kofl mesh PART PLAN --cells quads --plan writes one (PLAN/blocks.json)",
                i.blocks
            ),
        )
        .with_path(&i.blocks));
    }
    if i.changes.is_empty() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "no change was given; --cells NUMBER=ALONGxACROSS sets the cells of a block, --move NUMBER=X,Y moves a corner, --split NUMBER=across cuts a block in two (--split-row its whole row), --delete NUMBER takes one out",
        ));
    }
    let build: BuildInput = decode(json!({
        "geometry": i.blocks,
        "output": i.output,
        "settings": i.settings,
        "plan": true,
    }))?;
    let mut p = prepare_blocks(&build, file, ctx)?;
    let done = change::apply(&p.section, &mut p.plan, &i.changes)?;
    let (before, of, in_parts) = (&done.before, &done.of, &done.cut);
    p.changed = Some(done.notes.clone());
    let mut answer = run(&build, p, ctx)?;
    // what the change took along, read from the file as it was written
    let after: Value = json_file(
        ctx,
        &format!("{}/blocks.json", i.output.trim_end_matches('/')),
    )?;
    let none = Vec::new();
    let blocks = after["blocks"].as_array().unwrap_or(&none);
    // every block with the one it was, but for the parts of a cut one
    let same: Vec<(usize, &Value)> = of
        .iter()
        .copied()
        .zip(blocks)
        .filter(|(b, _)| !in_parts.contains(b))
        .filter(|(b, after)| json!(before[*b]) != after["cells"])
        .collect();
    let changed: Vec<Value> = same
        .iter()
        .map(
            |(b, after)| json!({"block": after["number"], "from": before[*b], "to": after["cells"]}),
        )
        .collect();
    let along: Vec<String> = same
        .iter()
        .filter(|(b, _)| !done.cells.iter().any(|c| c.0 == *b))
        .map(|(_, after)| after["number"].to_string())
        .collect();
    let parts: Vec<Value> = in_parts
        .iter()
        .map(|&cut| {
            let parts: Vec<Value> = of
                .iter()
                .zip(blocks)
                .filter(|(b, _)| **b == cut)
                .map(|(_, after)| json!({"block": after["number"], "cells": after["cells"]}))
                .collect();
            json!({"block": cut + 1, "from": before[cut], "into": parts})
        })
        .collect();
    let in_two: String = parts
        .iter()
        .map(|p| {
            let into: Vec<String> = p["into"]
                .as_array()
                .unwrap_or(&none)
                .iter()
                .map(|b| b["block"].to_string())
                .collect();
            format!(
                "Block {} is now blocks {}. ",
                p["block"],
                into.join(" and ")
            )
        })
        .collect();
    let took = match along.len() {
        0 if done.cells.is_empty() => "The cells of the blocks stay.".to_owned(),
        0 => "No other block changed.".to_owned(),
        n => format!(
            "{} {} changed along, as blocks that share an edge share its cells.",
            if n == 1 { "Block" } else { "Blocks" },
            along.join(", ")
        ),
    };
    answer["next"] = json!(format!(
        "{in_two}{took} {}",
        answer["next"].as_str().unwrap_or_default()
    ));
    answer["changed"] = json!(changed);
    answer["split"] = json!(parts);
    answer["deleted"] = done.deleted.iter().map(|b| b + 1).collect();
    // the corners can have new numbers: the one that is where it was put
    let place =
        |c: &Value| -> Option<[f64; 2]> { Some([c["at"][0].as_f64()?, c["at"][1].as_f64()?]) };
    let off = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);
    answer["moved"] = done
        .moves
        .iter()
        .map(|m| {
            let at = after["corners"]
                .as_array()
                .unwrap_or(&none)
                .iter()
                .filter_map(place)
                .min_by(|a, b| off(*a, m.to).total_cmp(&off(*b, m.to)));
            json!({"corner": m.corner + 1, "from": m.from, "to": at})
        })
        .collect();
    Ok(answer)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A blocks file changed in memory (`Edited`, the way of MurmelCraft's
    /// window) is, byte for byte, the file `section.set_blocks` writes for
    /// the same changes, also for a second change on top of the first;
    /// opened and not changed it is the file it was; a refused change
    /// leaves it as it is.
    /// Breaks when: the window starts a change from the blocks as they
    /// were laid again on opening (up to 7 mm off in the channel), or
    /// takes its sizes from elsewhere than the settings beside the file.
    /// No other test compares the two ways in.
    #[test]
    fn blocks_changed_in_memory_are_those_of_the_tool() {
        let dir = std::env::temp_dir().join(format!("kofl-edited-{}", std::process::id()));
        std::fs::remove_dir_all(&dir).ok();
        std::fs::create_dir_all(&dir).unwrap();
        let at = |name: &str| dir.join(name).to_str().unwrap().to_owned();
        let part = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/flue-gas-channel/Flue_Gas_Channel.step"
        );
        let ctx = Context::cli();
        let done = |tool: &str, input: Value| {
            let e = crate::call(tool, input, &ctx);
            assert!(e.ok(), "{tool}: {:?}", e.diagnostics);
        };
        done(
            "mesh.build",
            json!({"geometry": part, "output": at("plan"), "cells": "quads", "level": "coarse", "plan": true}),
        );
        let file = |plan: &str| std::fs::read(dir.join(plan).join("blocks.json")).unwrap();
        let settings = std::fs::read(dir.join("plan/settings.json")).unwrap();
        // a MurmelCraft that reads up to version 2 opens these too, and
        // settings that say 3 are read as well
        let mut newest: Value = serde_json::from_slice(&settings).unwrap();
        assert_eq!(newest["format_version"], 2);
        newest["format_version"] = json!(mesh_engine::settings::SETTINGS_VERSION);
        change::Edited::open(&file("plan"), newest.to_string().as_bytes()).unwrap();
        let mut open = change::Edited::open(&file("plan"), &settings).unwrap();
        assert_eq!(open.text().unwrap(), file("plan"));
        let mut from = "plan";
        for (to, changes) in [
            (
                "one",
                json!([
                    {"split": {"block": 4, "line": "across"}},
                    {"move": {"corner": 60, "by": [0.005, 0.002]}},
                    {"cells": {"block": 9, "cells": [20, 8]}},
                ]),
            ),
            (
                "two",
                json!([
                    {"split": {"block": 12, "line": "across", "at": 0.3, "row": true}},
                    {"delete": {"block": 30}},
                ]),
            ),
        ] {
            done(
                "section.set_blocks",
                json!({"blocks": format!("{}/blocks.json", at(from)), "output": at(to), "changes": changes}),
            );
            let changes: Vec<change::Change> = serde_json::from_value(changes).unwrap();
            open = open.change(&changes).unwrap().0;
            assert!(open.text().unwrap() == file(to), "{to}: another file");
            from = to;
        }
        let gone = change::Change::Delete { block: 999 };
        assert!(open.change(&[gone]).is_err());
        assert!(open.text().unwrap() == file("two"));
        std::fs::remove_dir_all(&dir).ok();
    }
}
