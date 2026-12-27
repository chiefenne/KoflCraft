//! The block-structured tools (`block.*`, BS-03, BS-04, BS-05, BS-14): a
//! template writes a topology file, `block.check` reads one and reports
//! counts and chains or every issue, and `kofl mesh TOPOLOGY OUT`
//! (`mesh.build`) builds and validates the hexahedral mesh into a new
//! directory. The edit tools (`block.set_*`,
//! `block.move_vertex`) read a topology, apply one edit and write a new,
//! checked topology, so every step is journalled and replayable (BS-04);
//! `block.list` only reads.

use mesh_engine::block::{
    self, CurveFile, DistributionFile, TemplateConfig, TopologyFile, ZoneKind,
};
use mesh_engine::block_edit::{self, Edit};
use mesh_engine::patches::PatchRole;
use mesh_engine::skeleton::topology_skeleton;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

pub const BLOCK_RESULT_FORMAT: &str = "koflcraft.block-result";

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct TemplateInput {
    pub config: TemplateConfig,
    pub output: String,
    /// Also write the FoehnCraft case skeleton of the topology (BC-05).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub case: Option<String>,
    /// The mesh file that case reads (default `foehncraft.vtkhdf`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh: Option<String>,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CheckInput {
    pub topology: String,
}

pub(crate) fn topology(ctx: &Context, path: &str) -> Result<TopologyFile, Diagnostic> {
    let mut file: TopologyFile = json_file(ctx, path)?;
    load_meshes(ctx, path, &mut file)?;
    Ok(file)
}

/// Read the STL (or surface file) and patch map of every STL surface and
/// the STEP file of every STEP surface of a topology, relative to the
/// topology file's folder (B2).
pub(crate) fn load_meshes(
    ctx: &Context,
    path: &str,
    file: &mut TopologyFile,
) -> Result<(), Diagnostic> {
    let folder = std::path::Path::new(path)
        .parent()
        .map(|p| p.to_path_buf())
        .unwrap_or_default();
    let mut bytes: std::collections::BTreeMap<String, Vec<u8>> = std::collections::BTreeMap::new();
    for s in &file.surfaces {
        for name in s.shape.files() {
            if !bytes.contains_key(name) {
                let full = folder.join(name);
                let full = full.to_string_lossy();
                bytes.insert(name.clone(), ctx.read(&full)?);
            }
        }
    }
    block::load_meshes(file, &bytes).map_err(|e| Diagnostic::from(e).with_path(path))
}

pub(crate) fn template(input: Value, ctx: &Context) -> Run {
    let i: TemplateInput = decode(input)?;
    let mut texts = std::collections::BTreeMap::new();
    for path in i.config.coordinate_files() {
        let text = String::from_utf8(ctx.read(path)?)
            .map_err(|e| Diagnostic::new("invalid_arguments", e).with_path(path))?;
        texts.insert(path.to_string(), text);
    }
    let file = block::template_with(&i.config, &texts)?;
    let Some(case) = &i.case else {
        return write_topology(ctx, &i.output, &file);
    };
    if *case == i.output {
        return Err(
            Diagnostic::new("invalid_arguments", "case and output are the same file")
                .with_path(case),
        );
    }
    let mesh = i.mesh.as_deref().unwrap_or(crate::patch::BLOCK_MESH);
    let skeleton = topology_skeleton(&file, mesh)?;
    // the target first: no topology is left behind a case that has no place
    let (dir, name) = ctx.target(case)?;
    let mut result = write_topology(ctx, &i.output, &file)?;
    let bytes = skeleton.text.as_bytes();
    dir.write_new(&name, bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(case))?;
    if let Some(files) = result["files"].as_array_mut() {
        files.push(json!({ "path": case, "blake3": mesh_engine::file_digest(bytes) }));
    }
    result["case"] = json!(skeleton);
    Ok(result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct IcemImportInput {
    /// The ICEM CFD blocking (`.blk`).
    pub blocking: String,
    /// Its geometry (`.tin`): the families of the boundary faces.
    #[serde(default)]
    pub geometry: Option<String>,
    /// Factor on coordinates and cell sizes (ICEM CFD files carry no unit).
    #[serde(default = "one")]
    pub scale: f64,
    pub output: String,
}

fn one() -> f64 {
    1.0
}

/// Read an ICEM CFD blocking into a checked block topology.
pub(crate) fn icem_import(input: Value, ctx: &Context) -> Run {
    let i: IcemImportInput = decode(input)?;
    let text = |path: &str| -> Result<String, Diagnostic> {
        let bytes = ctx.read(path)?;
        Ok(String::from_utf8_lossy(&bytes).into_owned())
    };
    let blk = text(&i.blocking)?;
    let tin = i.geometry.as_deref().map(text).transpose()?;
    let (file, report) = mesh_engine::icem::import(&blk, tin.as_deref(), i.scale)
        .map_err(|e| Diagnostic::from(e).with_path(&i.blocking))?;
    // Straight edges cannot follow a curved part: many blocks of a real
    // blocking fail the check's corner test. The file is written anyway
    // (the import is a translation) and the failure is part of the result.
    let mut result = match block::check(&file) {
        Ok(check) => write_checked(ctx, &i.output, &file, check)?,
        Err(d) => {
            let check = json!({
                "passed": false,
                "diagnostic": d.message,
                "note": "the topology as read fails block.check; the file is written as read (straight edges, no projection onto the geometry yet)",
            });
            write_checked(ctx, &i.output, &file, check)?
        }
    };
    result["import"] = report;
    Ok(result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StepInspectInput {
    pub file: String,
}

/// List a STEP file's bodies and faces for `step` block surfaces.
pub(crate) fn step_inspect(input: Value, ctx: &Context) -> Run {
    let i: StepInspectInput = decode(input)?;
    let bytes = ctx.read(&i.file)?;
    let mut out =
        block::inspect_step(&bytes).map_err(|e| Diagnostic::from(e).with_path(&i.file))?;
    out["format"] = json!("koflcraft.step-result");
    out["format_version"] = json!(crate::FORMAT_VERSION);
    out["file"] = json!(i.file);
    Ok(out)
}

pub(crate) fn check(input: Value, ctx: &Context) -> Run {
    let i: CheckInput = decode(input)?;
    let file = topology(ctx, &i.topology)?;
    let check = block::check(&file).map_err(|e| Diagnostic::from(e).with_path(&i.topology))?;
    let mut result = json!({
        "format": BLOCK_RESULT_FORMAT,
        "format_version": crate::FORMAT_VERSION,
        "topology": i.topology,
        "check": check,
    });
    // a proposed blocking says whether it is confirmed (BS-30)
    if let Some(state) = &file.proposal {
        result["proposal"] = json!(state);
    }
    Ok(result)
}

/// Write a topology and report the file with its check.
pub(crate) fn write_topology(
    ctx: &Context,
    output: &str,
    file: &TopologyFile,
) -> Result<Value, Diagnostic> {
    let check = block::check(file)?;
    write_checked(ctx, output, file, check)
}

/// Write a topology with the result of its check (or of the check's failure).
fn write_checked(
    ctx: &Context,
    output: &str,
    file: &TopologyFile,
    check: Value,
) -> Result<Value, Diagnostic> {
    // at the version it needs: a file without recipes stays as it was
    let bytes = file.to_text()?.into_bytes();
    let (dir, name) = ctx.target(output)?;
    dir.write_new(&name, &bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(output))?;
    let mut result = json!({
        "format": BLOCK_RESULT_FORMAT,
        "format_version": crate::FORMAT_VERSION,
        "output": output,
        "files": [{ "path": output, "blake3": mesh_engine::file_digest(&bytes) }],
        "check": check,
    });
    if let Some(layout) = file.reference.as_ref().and_then(|r| r.layout.as_ref()) {
        result["layout"] = layout.clone();
    }
    Ok(result)
}

pub(crate) fn list(input: Value, ctx: &Context) -> Run {
    let i: CheckInput = decode(input)?;
    let file = topology(ctx, &i.topology)?;
    let mut listed =
        block_edit::list(&file).map_err(|e| Diagnostic::from(e).with_path(&i.topology))?;
    listed["format"] = json!(BLOCK_RESULT_FORMAT);
    listed["format_version"] = json!(crate::FORMAT_VERSION);
    listed["topology"] = json!(i.topology);
    Ok(listed)
}

fn edit(ctx: &Context, topology_path: &str, output: &str, e: Edit) -> Run {
    let file = topology(ctx, topology_path)?;
    let (new, change) = block_edit::apply(&file, &e)
        .map_err(|err| Diagnostic::from(err).with_path(topology_path))?;
    beside(topology_path, output, &new)?;
    let mut result = write_topology(ctx, output, &new)?;
    result["change"] = json!(change);
    Ok(result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetCountInput {
    pub topology: String,
    pub output: String,
    pub edge: [usize; 2],
    pub cells: usize,
}

pub(crate) fn set_count(input: Value, ctx: &Context) -> Run {
    let i: SetCountInput = decode(input)?;
    let e = Edit::SetCount {
        edge: i.edge,
        cells: i.cells,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetDistributionInput {
    pub topology: String,
    pub output: String,
    pub edge: [usize; 2],
    pub distribution: DistributionFile,
}

pub(crate) fn set_distribution(input: Value, ctx: &Context) -> Run {
    let i: SetDistributionInput = decode(input)?;
    let e = Edit::SetDistribution {
        edge: i.edge,
        distribution: i.distribution,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetCurveInput {
    pub topology: String,
    pub output: String,
    pub edge: [usize; 2],
    pub curve: CurveFile,
}

pub(crate) fn set_edge_curve(input: Value, ctx: &Context) -> Run {
    let i: SetCurveInput = decode(input)?;
    let e = Edit::SetCurve {
        edge: i.edge,
        curve: i.curve,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetTieInput {
    pub topology: String,
    pub output: String,
    pub vertex: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tie: Option<mesh_engine::block::Tie>,
}

pub(crate) fn set_tie(input: Value, ctx: &Context) -> Run {
    let i: SetTieInput = decode(input)?;
    let e = Edit::SetTie {
        vertex: i.vertex,
        tie: i.tie,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetEdgeWayInput {
    pub topology: String,
    pub output: String,
    pub edge: [usize; 2],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub way: Option<mesh_engine::block::Way>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub must_pass: Vec<[f64; 3]>,
}

pub(crate) fn set_edge_way(input: Value, ctx: &Context) -> Run {
    let i: SetEdgeWayInput = decode(input)?;
    let e = Edit::SetEdgeWay {
        edge: i.edge,
        way: i.way,
        must_pass: i.must_pass,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetBlockNameInput {
    pub topology: String,
    pub output: String,
    pub block: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
}

pub(crate) fn set_block_name(input: Value, ctx: &Context) -> Run {
    let i: SetBlockNameInput = decode(input)?;
    let e = Edit::SetBlockName {
        block: i.block,
        name: i.name,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MoveVertexInput {
    pub topology: String,
    pub output: String,
    pub vertex: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to: Option<[f64; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub by: Option<[f64; 3]>,
}

pub(crate) fn move_vertex(input: Value, ctx: &Context) -> Run {
    let i: MoveVertexInput = decode(input)?;
    let e = Edit::MoveVertex {
        vertex: i.vertex,
        to: i.to,
        by: i.by,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetPatchInput {
    pub topology: String,
    pub output: String,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rename: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<PatchRole>,
}

pub(crate) fn set_patch(input: Value, ctx: &Context) -> Run {
    let i: SetPatchInput = decode(input)?;
    let e = Edit::SetPatch {
        name: i.name,
        rename: i.rename,
        role: i.role,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetZoneInput {
    pub topology: String,
    pub output: String,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<ZoneKind>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blocks: Option<Vec<usize>>,
}

pub(crate) fn set_zone(input: Value, ctx: &Context) -> Run {
    let i: SetZoneInput = decode(input)?;
    let e = Edit::SetZone {
        name: i.name,
        kind: i.kind,
        material: i.material,
        blocks: i.blocks,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetFacesInput {
    pub topology: String,
    pub output: String,
    pub faces: Vec<[usize; 4]>,
    pub patch: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<PatchRole>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface: Option<String>,
}

pub(crate) fn set_faces(input: Value, ctx: &Context) -> Run {
    let i: SetFacesInput = decode(input)?;
    let e = Edit::SetFaces {
        faces: i.faces,
        patch: i.patch,
        role: i.role,
        surface: i.surface,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct AddVertexInput {
    pub topology: String,
    pub output: String,
    pub point: [f64; 3],
}

/// An STL or STEP surface's files are named relative to the topology's
/// folder, so an edited topology with one is written into the same folder.
pub(crate) fn beside(
    topology_path: &str,
    output: &str,
    file: &TopologyFile,
) -> Result<(), Diagnostic> {
    let folder = |p: &str| std::path::Path::new(p).parent().map(|q| q.to_path_buf());
    let stl = file.surfaces.iter().any(|s| s.shape.is_mesh());
    if stl && folder(topology_path) != folder(output) {
        return Err(Diagnostic::new(
            "invalid_input",
            "the topology names STL or STEP files relative to its folder; write `output` into the same folder",
        )
        .with_path(output));
    }
    Ok(())
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetSurfaceInput {
    pub topology: String,
    pub output: String,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shape: Option<block::SurfaceShape>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patch: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub faces: Option<Vec<[usize; 4]>>,
}

pub(crate) fn set_surface(input: Value, ctx: &Context) -> Run {
    let i: SetSurfaceInput = decode(input)?;
    let file = topology(ctx, &i.topology)?;
    let (mut new, change) = block_edit::set_surface(
        &file,
        &i.name,
        i.shape.as_ref(),
        i.patch.as_deref(),
        i.faces.as_deref(),
    )
    .map_err(|err| Diagnostic::from(err).with_path(&i.topology))?;
    beside(&i.topology, &i.output, &new)?;
    load_meshes(ctx, &i.topology, &mut new)?;
    let mut result = write_topology(ctx, &i.output, &new)?;
    result["change"] = json!(change);
    Ok(result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetEdgesInput {
    pub topology: String,
    pub output: String,
    pub surface: String,
    pub class: mesh_engine::block_edit::EdgeChoice,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub edges: Vec<usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub faces: Vec<usize>,
}

pub(crate) fn set_edges(input: Value, ctx: &Context) -> Run {
    let i: SetEdgesInput = decode(input)?;
    let file = topology(ctx, &i.topology)?;
    let (mut new, change) = block_edit::set_edges(&file, &i.surface, i.class, &i.edges, &i.faces)
        .map_err(|err| Diagnostic::from(err).with_path(&i.topology))?;
    beside(&i.topology, &i.output, &new)?;
    load_meshes(ctx, &i.topology, &mut new)?;
    let mut result = write_topology(ctx, &i.output, &new)?;
    result["change"] = change;
    Ok(result)
}

pub(crate) fn add_vertex(input: Value, ctx: &Context) -> Run {
    let i: AddVertexInput = decode(input)?;
    edit(
        ctx,
        &i.topology,
        &i.output,
        Edit::AddVertex { point: i.point },
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RemoveVertexInput {
    pub topology: String,
    pub output: String,
    pub vertex: usize,
}

pub(crate) fn remove_vertex(input: Value, ctx: &Context) -> Run {
    let i: RemoveVertexInput = decode(input)?;
    edit(
        ctx,
        &i.topology,
        &i.output,
        Edit::RemoveVertex { vertex: i.vertex },
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct WeldVerticesInput {
    pub topology: String,
    pub output: String,
    pub pairs: Vec<[usize; 2]>,
}

pub(crate) fn weld_vertices(input: Value, ctx: &Context) -> Run {
    let i: WeldVerticesInput = decode(input)?;
    edit(
        ctx,
        &i.topology,
        &i.output,
        Edit::WeldVertices { pairs: i.pairs },
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct AddBlockInput {
    pub topology: String,
    pub output: String,
    pub vertices: [usize; 8],
    pub cells: [usize; 3],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub domain: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patch: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<PatchRole>,
}

pub(crate) fn add_block(input: Value, ctx: &Context) -> Run {
    let i: AddBlockInput = decode(input)?;
    let e = Edit::AddBlock {
        vertices: i.vertices,
        cells: i.cells,
        domain: i.domain,
        patch: i.patch,
        role: i.role,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RemoveBlockInput {
    pub topology: String,
    pub output: String,
    pub block: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patch: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<PatchRole>,
}

pub(crate) fn remove_block(input: Value, ctx: &Context) -> Run {
    let i: RemoveBlockInput = decode(input)?;
    let e = Edit::RemoveBlock {
        block: i.block,
        patch: i.patch,
        role: i.role,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SplitBlockInput {
    pub topology: String,
    pub output: String,
    pub block: usize,
    pub axis: usize,
    pub at: usize,
}

pub(crate) fn split_block(input: Value, ctx: &Context) -> Run {
    let i: SplitBlockInput = decode(input)?;
    let e = Edit::SplitBlock {
        block: i.block,
        axis: i.axis,
        at: i.at,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SplitTriangleInput {
    pub topology: String,
    pub output: String,
    pub block: usize,
    pub vertex: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub along: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stop: Option<mesh_engine::block_triangle::RowStop>,
}

pub(crate) fn split_triangle(input: Value, ctx: &Context) -> Run {
    let i: SplitTriangleInput = decode(input)?;
    let e = Edit::SplitTriangle {
        block: i.block,
        vertex: i.vertex,
        along: i.along,
        cells: i.cells,
        stop: i.stop,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SplitTetInput {
    pub topology: String,
    pub output: String,
    pub block: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub corner: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stop: Option<mesh_engine::block_triangle::RowStop>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub join: Option<mesh_engine::block_tet::Join>,
}

pub(crate) fn split_tet(input: Value, ctx: &Context) -> Run {
    let i: SplitTetInput = decode(input)?;
    let e = Edit::SplitTet {
        block: i.block,
        corner: i.corner,
        cells: i.cells,
        stop: i.stop,
        join: i.join,
    };
    edit(ctx, &i.topology, &i.output, e)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct OptimizeLayoutInput {
    pub topology: String,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub triangle_splits: Option<bool>,
}

pub(crate) fn optimize_layout(input: Value, ctx: &Context) -> Run {
    let i: OptimizeLayoutInput = decode(input)?;
    let file = topology(ctx, &i.topology)?;
    let (new, layout) =
        mesh_engine::block_triangle::optimize_layout(&file, i.triangle_splits.unwrap_or(true))
            .map_err(|e| Diagnostic::from(e).with_path(&i.topology))?;
    let mut result = write_topology(ctx, &i.output, &new)?;
    result["layout"] = layout;
    Ok(result)
}
