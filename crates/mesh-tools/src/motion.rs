//! The motion bundle tools (`motion.*`, requirements section 16a,
//! `docs/motion-bundle.md`): `motion.build` writes the meshes of one cycle
//! of a generated test geometry with the weight of every node and the
//! hand-over between meshes into a new directory, `motion.check` replays
//! a bundle from its files alone, and `motion.transfer` writes the overlap
//! operator between two mesh files of one domain.

use mesh_engine::motion::{self, MotionConfig, TransferOptions};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use mesh_engine::duct::PatchMap;

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode};

pub const MOTION_RESULT_FORMAT: &str = "koflcraft.motion-result";

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BuildInput {
    pub config: MotionConfig,
    pub output: String,
    /// `case` `stl`: the new directory for the moved STL and the mesh of
    /// every mesh of the plan, and `plan.json`; default `<output>-plan`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub work: Option<String>,
}

/// The work directory of an STL case.
pub(crate) fn work_dir(output: &str, work: Option<&str>) -> String {
    work.map_or_else(
        || format!("{}-plan", output.trim_end_matches('/')),
        str::to_string,
    )
}

/// The STL of an STL case, its patch map and where the map came from.
fn stl_input(
    case: &motion::StlCase,
    ctx: &Context,
) -> Result<(Vec<u8>, mesh_engine::patches::PatchMap), Diagnostic> {
    let stl = ctx.read(&case.geometry)?;
    let digest = mesh_engine::settings::source_digest(&stl)?;
    let (from, map) = match &case.patches {
        Some(path) => (path.clone(), crate::mesh::json_file::<PatchMap>(ctx, path)?),
        None => crate::build::sibling_map(ctx, &case.geometry, &digest).ok_or_else(|| {
            Diagnostic::new(
                "invalid_patch_map",
                format!(
                    "{}: no patch map beside the STL belongs to it; give `patches` (a koflcraft.patch-map whose source_sha256 is the STL's)",
                    case.geometry
                ),
            )
            .with_path(&case.geometry)
        })?,
    };
    let PatchMap::Map(map) = map else {
        return Err(Diagnostic::new(
            "invalid_patch_map",
            format!("{from}: the stl case needs a koflcraft.patch-map, not a port file"),
        )
        .with_path(&from));
    };
    if map.source_sha256 != digest {
        return Err(Diagnostic::new(
            "invalid_patch_map",
            format!(
                "{from} belongs to another STL than {} (source_sha256)",
                case.geometry
            ),
        )
        .with_path(&from));
    }
    Ok((stl, map))
}

/// The input of `mesh.build` for one mesh of the plan.
fn mesh_input(case: &motion::StlCase, folder: &str) -> Value {
    let mut input = json!({
        "geometry": format!("{folder}/geometry.stl"),
        "patches": format!("{folder}/geometry.patches.json"),
        "output": format!("{folder}/mesh"),
        "handoff": "vtkhdf",
        // the laws of the bodies and the bundle have the numbers of the STL
        "units": "m",
    });
    if let Some(settings) = &case.settings {
        input["settings"] = json!(settings);
    }
    input
}

/// `motion.build` with `case` `stl`: plan, mesh every epoch with
/// `kofl mesh` into the work directory, write the bundle.
fn build_stl(case: &motion::StlCase, i: &BuildInput, ctx: &Context) -> Run {
    case.check()?;
    let (stl, map) = stl_input(case, ctx)?;
    let work = work_dir(&i.output, i.work.as_deref());
    let (out_dir, out_name) = ctx.target(&i.output)?;
    if ctx.resolve(&i.output).exists() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!("{} exists: the bundle goes into a new directory", i.output),
        )
        .with_path(&i.output));
    }
    if ctx.resolve(&work).exists() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{work} exists: the moved STLs and meshes of the plan go into a new directory; remove it or name another with `work` (kofl motion build ... --work DIR)"
            ),
        )
        .with_path(&work));
    }
    {
        let (dir, name) = ctx.target(&work)?;
        dir.bundle(&name)
            .map_err(|e| Diagnostic::new("io_error", format!("{work}: {e}")).with_path(&work))?
            .finish();
    }
    let mut mesher = |m: motion::EpochMesh<'_>| -> Result<(Vec<u8>, Value), String> {
        let folder = format!("{work}/mesh_{:03}", m.index);
        let (dir, name) = ctx.target(&folder).map_err(|d| d.message)?;
        let map_bytes = serde_json::to_vec(m.map).map_err(|e| e.to_string())?;
        let mut files = dir.bundle(&name).map_err(|e| format!("{folder}: {e}"))?;
        files
            .stream("geometry.stl", |w| w.write_all(m.stl))
            .and_then(|()| files.stream("geometry.patches.json", |w| w.write_all(&map_bytes)))
            .map_err(|e| format!("{folder}: {e:?}"))?;
        files.finish();
        let built = crate::build::build(mesh_input(case, &folder), ctx).map_err(|d| {
            format!(
                "kofl mesh of the STL moved to theta = {} ({folder}/geometry.stl) failed: {}",
                m.theta, d.message
            )
        })?;
        let file = format!("{folder}/mesh/foehncraft.vtkhdf");
        let bytes = ctx.read(&file).map_err(|d| d.message)?;
        Ok((
            bytes,
            json!({"folder": folder, "mesh": file,
                   "seconds": built["report"]["generation_seconds"]}),
        ))
    };
    let mut so_far = Value::Null;
    let built = motion::build_stl(
        case,
        &stl,
        &map,
        &mut mesher,
        &out_dir,
        &out_name,
        &mut so_far,
    );
    let plan_file = format!("{work}/plan.json");
    // plan.json also when the build stops, with what the plan found
    let written = if so_far.is_null() {
        Ok(())
    } else {
        let plan = json!({
            "format": "koflcraft.motion-plan",
            "format_version": "0.1",
            "bundle": i.output,
            "plan": so_far,
        });
        let mut text = serde_json::to_vec_pretty(&plan)
            .map_err(|e| Diagnostic::new("serialization_failed", e))?;
        text.push(b'\n');
        let (dir, name) = ctx.target(&plan_file)?;
        dir.write_new(&name, &text).map_err(|e| {
            Diagnostic::new("io_error", format!("{plan_file}: {e}")).with_path(&plan_file)
        })
    };
    let mut result = match built {
        Ok(result) => result,
        Err(e) => {
            let mut d = Diagnostic::from(e).with_path(&i.output);
            if written.is_ok() && !so_far.is_null() {
                d.message = format!(
                    "{} (the meshes made so far and what the plan found are in {work}: {plan_file})",
                    d.message
                );
            }
            return Err(d);
        }
    };
    written?;
    result["work"] = json!(work);
    result["plan_file"] = json!(plan_file);
    Ok(result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CheckInput {
    pub bundle: String,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct TransferInput {
    /// The mesh the solution lives on.
    pub old: String,
    /// The mesh it is handed to.
    pub new: String,
    pub output: String,
    #[serde(flatten)]
    pub options: TransferOptions,
}

/// The cells `motion.transfer` would give a row or an identity: the cells
/// of the new mesh, read from its file.
pub(crate) fn transfer_cells(input: Value, ctx: &Context) -> Result<usize, Diagnostic> {
    let i: TransferInput = decode(input)?;
    let new = ctx.read(&i.new)?;
    motion::transfer_cells(&new, i.options.thickness)
        .map_err(|e| Diagnostic::from(e).with_path(&i.new))
}

pub(crate) fn transfer(input: Value, ctx: &Context) -> Run {
    let i: TransferInput = decode(input)?;
    let (old, new) = (ctx.read(&i.old)?, ctx.read(&i.new)?);
    let cells = motion::transfer_cells(&new, i.options.thickness)
        .map_err(|e| Diagnostic::from(e).with_path(&i.new))?;
    ctx.limit("cells", cells, |l| l.max_build_cells)?;
    let (dir, name) = ctx.target(&i.output)?;
    let mut result = motion::transfer(&old, &new, &i.options, &dir, &name).map_err(|e| {
        // a mesh that cannot be read names itself in the message
        let path = if e.message.starts_with("the old mesh") {
            &i.old
        } else if e.message.starts_with("the new mesh") {
            &i.new
        } else {
            &i.output
        };
        Diagnostic::from(e).with_path(path)
    })?;
    let out = i.output.trim_end_matches('/');
    if let Some(files) = result["files"].as_array_mut() {
        for file in files {
            if let Some(path) = file["path"].as_str() {
                file["path"] = json!(format!("{out}/{path}"));
            }
        }
    }
    result["report_format"] = result["format"].take();
    result["report_format_version"] = result["format_version"].take();
    result["format"] = json!(MOTION_RESULT_FORMAT);
    result["format_version"] = json!(crate::FORMAT_VERSION);
    result["old"]["path"] = json!(i.old);
    result["new"]["path"] = json!(i.new);
    result["output"] = json!(i.output);
    result["next"] = json!(format!(
        "{out}/{} holds the operator (docs/motion-bundle.md, section 6): a solver hands a solution from the old mesh to the new one with it. The four closure measures are in `closure`.",
        motion::TRANSFER_FILE
    ));
    Ok(result)
}

/// The mesh files of a mesh case, read in order.
fn mesh_files(case: &motion::MeshCase, ctx: &Context) -> Result<Vec<Vec<u8>>, Diagnostic> {
    case.meshes.iter().map(|m| ctx.read(&m.mesh)).collect()
}

/// The cells of every epoch `motion.build` would write, for the estimate.
pub(crate) fn cells(input: Value, ctx: &Context) -> Result<usize, Diagnostic> {
    let i: BuildInput = decode(input)?;
    if let MotionConfig::Mesh(case) = &i.config {
        return Ok(motion::mesh_cell_count(case, &mesh_files(case, ctx)?)?);
    }
    if let MotionConfig::Stl(case) = &i.config {
        return stl_cells(case, ctx);
    }
    Ok(motion::cell_count(&i.config)?)
}

/// The estimate of an STL case: the cells of one mesh of the STL as
/// `kofl mesh` estimates it (the number of epochs comes from the plan).
pub(crate) fn stl_cells(case: &motion::StlCase, ctx: &Context) -> Result<usize, Diagnostic> {
    case.check()?;
    // the planner's own words on the patch map before those of kofl mesh
    stl_input(case, ctx)?;
    let input: crate::build::BuildInput = decode(json!({
        "geometry": case.geometry, "output": "estimate", "patches": case.patches,
        "settings": case.settings,
    }))?;
    let p = crate::build::prepare(&input, ctx)?;
    Ok(mesh_engine::duct::cell_count(
        &p.stl,
        &p.map,
        &p.resolved.partition,
    )?)
}

pub(crate) fn build(input: Value, ctx: &Context) -> Run {
    let i: BuildInput = decode(input)?;
    if let MotionConfig::Stl(case) = &i.config {
        let cells = stl_cells(case, ctx)?;
        ctx.limit("cells", cells, |l| l.max_build_cells)?;
        let mut result = build_stl(case, &i, ctx)?;
        return Ok(finish_build(&mut result, &i));
    }
    let mut result = if let MotionConfig::Mesh(case) = &i.config {
        let files = mesh_files(case, ctx)?;
        let cells = motion::mesh_cell_count(case, &files)?;
        ctx.limit("cells", cells, |l| l.max_build_cells)?;
        let (dir, name) = ctx.target(&i.output)?;
        motion::build_mesh(case, &files, &dir, &name)
            .map_err(|e| Diagnostic::from(e).with_path(&i.output))?
    } else {
        let cells = motion::cell_count(&i.config)?;
        ctx.limit("cells", cells, |l| l.max_build_cells)?;
        let (dir, name) = ctx.target(&i.output)?;
        motion::build(&i.config, &dir, &name)
            .map_err(|e| Diagnostic::from(e).with_path(&i.output))?
    };
    Ok(finish_build(&mut result, &i))
}

/// The paths, the format and `next` of a build's result.
fn finish_build(result: &mut Value, i: &BuildInput) -> Value {
    let out = i.output.trim_end_matches('/');
    if let Some(files) = result["files"].as_array_mut() {
        for file in files {
            if let Some(path) = file["path"].as_str() {
                file["path"] = json!(format!("{out}/{path}"));
            }
        }
    }
    result["format"] = json!(MOTION_RESULT_FORMAT);
    result["format_version"] = json!(crate::FORMAT_VERSION);
    result["output"] = json!(i.output);
    result["next"] = json!(format!(
        "Replay the bundle with kofl motion check {out} (motion.check); hand {out} to FoehnCraft as [mesh_motion] bundle. docs/motion-bundle.md is the format."
    ));
    result.take()
}

pub(crate) fn check(input: Value, ctx: &Context) -> Run {
    let i: CheckInput = decode(input)?;
    let dir = i.bundle.trim_end_matches('/');
    let mut read = |name: &str| ctx.read(&format!("{dir}/{name}")).map_err(|d| d.message);
    let mut report =
        motion::check(&mut read).map_err(|e| Diagnostic::from(e).with_path(&i.bundle))?;
    report["format"] = json!(MOTION_RESULT_FORMAT);
    report["format_version"] = json!(crate::FORMAT_VERSION);
    report["bundle"] = json!(i.bundle);
    if report["passed"] == json!(true) {
        return Ok(report);
    }
    let failures = report["failures"].as_array().map_or(0, Vec::len);
    let first = report["failures"][0].as_str().unwrap_or("").to_string();
    let noun = if failures == 1 { "check" } else { "checks" };
    Err(Diagnostic::new(
        "motion_check_failed",
        format!(
            "{failures} {noun} of the replay failed; the first: {first} (kofl call motion.check prints the full report)"
        ),
    )
    .with_path(&i.bundle)
    .with_report(report))
}
