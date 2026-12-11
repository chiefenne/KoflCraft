//! `mesh.build`: the one meshing command (`kofl mesh`). The geometry file
//! says what it is, the settings (`koflcraft.mesh-settings`, every key
//! optional) say how to mesh it; the bundle gets the settings with every
//! choice written out, so a rerun with them builds the same mesh.
//!
//! It builds closed STL surfaces with the polyhedral mesher (median-dual
//! core and wall layers) or, with `mesher.default: auto`, with hexahedra
//! where a sweep fits and polyhedra in the rest, and block topologies
//! (`koflcraft.block-topology`) with the block mesher; the surface file
//! joins the same tool.

use std::path::Path;

use mesh_engine::ErrorCode;
use mesh_engine::block::{self, TOPOLOGY_FORMAT, TopologyFile, VolumeAlgorithm};
use mesh_engine::duct::{self, PatchMap};
use std::collections::BTreeMap;

use mesh_engine::fill::{self, RegionMesher};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::patches::{PatchRole, PatchSurface};
use mesh_engine::settings::{self, BlockResolved, Level, MeshSettings, MesherKind, Resolved};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BuildInput {
    /// A closed STL or a block topology (`koflcraft.block-topology`).
    pub geometry: String,
    /// The new bundle directory.
    pub output: String,
    /// The patch map; default: `<name>.patches.json` or `patches.json`
    /// beside the geometry when it belongs to it, else the STL solid names.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    /// A settings file (`koflcraft.mesh-settings`); default: all automatic.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settings: Option<String>,
    /// Overrides `size.level` of the settings.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<Level>,
    /// Overrides `mesher.default`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesher: Option<MesherKind>,
    /// Overrides `size.min`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_size: Option<f64>,
    /// Overrides `size.max`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_size: Option<f64>,
    /// Overrides `output.handoff`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub handoff: Option<HandoffFormat>,
    /// Overrides `output.paraview`: also write the ParaView files.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paraview: Option<bool>,
    /// Overrides `output.gmsh`: also write `mesh.msh`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gmsh: Option<bool>,
    /// Only the plan of `auto` (which region gets hexahedra, which
    /// polyhedra): `plan.svg`, `plan.json` and `settings.json`, no mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plan: Option<bool>,
}

/// What a build runs on.
pub(crate) struct Prepared {
    pub stl: Vec<u8>,
    pub map: PatchMap,
    /// Where the patch map came from.
    pub patches_from: String,
    pub resolved: Resolved,
}

fn has_extension(path: &str, extension: &str) -> bool {
    Path::new(path)
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case(extension))
}

/// A closed STL or a MurmelCraft surface file (`.vtkhdf`, facets and
/// patches in one file).
fn is_surface(path: &str) -> bool {
    has_extension(path, "stl")
        || has_extension(path, "vtkhdf")
        || has_extension(path, "step")
        || has_extension(path, "stp")
}

/// A `.json` geometry is a block topology (or refused as one).
pub(crate) fn is_topology(path: &str) -> bool {
    has_extension(path, "json")
}

/// A block topology and its settings: the topology holds the blocks, the
/// cell counts and the patches, so what sizes or names a surface mesh is
/// refused here, naming the tool that sets it in the topology.
pub(crate) struct PreparedBlock {
    pub file: TopologyFile,
    pub resolved: BlockResolved,
}

pub(crate) fn prepare_block(i: &BuildInput, ctx: &Context) -> Result<PreparedBlock, Diagnostic> {
    let value: Value = json_file(ctx, &i.geometry)?;
    let format = value["format"].as_str().unwrap_or("");
    if format != TOPOLOGY_FORMAT {
        let what = if format.is_empty() {
            "has no format".to_string()
        } else {
            format!("is {format}")
        };
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{}: kofl mesh reads a closed STL or a block topology ({TOPOLOGY_FORMAT}, written by block.template), and this file {what}",
                i.geometry
            ),
        )
        .with_path(&i.geometry));
    }
    let mut file: TopologyFile = serde_json::from_value(value)
        .map_err(|e| Diagnostic::new("invalid_json", e).with_path(&i.geometry))?;
    crate::block::load_meshes(ctx, &i.geometry, &mut file)?;
    let counts = "its cell counts and spacings are set in the topology (kofl call block.set_count, block.set_distribution)";
    for (flag, given, why) in [
        (
            "--patches",
            i.patches.is_some(),
            "its patches and their roles are set in the topology (kofl call block.set_patch)",
        ),
        ("--level", i.level.is_some(), counts),
        ("--min-size", i.min_size.is_some(), counts),
        ("--max-size", i.max_size.is_some(), counts),
        (
            "--plan",
            i.plan == Some(true),
            "its blocks are the plan (kofl call block.list)",
        ),
    ] {
        if given {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!("{flag} does not apply to a block topology: {why}"),
            ));
        }
    }
    if let Some(m) = i.mesher
        && m != MesherKind::Block
    {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "--mesher {}: a block topology is meshed by the block mesher (--mesher block, or leave it out)",
                serde_json::to_value(m)
                    .unwrap_or_default()
                    .as_str()
                    .unwrap_or("")
            ),
        ));
    }
    let mut s: MeshSettings = match &i.settings {
        Some(path) => json_file(ctx, path)?,
        None => MeshSettings::default(),
    };
    if let Some(m) = i.mesher {
        s.mesher.default = Some(m);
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
    let resolved = settings::resolve_block(&s)?;
    Ok(PreparedBlock { file, resolved })
}

pub(crate) fn block_cells(i: &BuildInput, file: &TopologyFile) -> Result<usize, Diagnostic> {
    block::cell_count(file).map_err(|e| Diagnostic::from(e).with_path(&i.geometry))
}

/// `kofl mesh TOPOLOGY OUT`: the block grid in the settings' algorithm.
fn build_block(i: &BuildInput, ctx: &Context) -> Run {
    let p = prepare_block(i, ctx)?;
    ctx.limit("block cells", block_cells(i, &p.file)?, |l| {
        l.max_build_cells
    })?;
    let (dir, name) = ctx.target(&i.output)?;
    let r = &p.resolved;
    let mut settings = r.settings.clone();
    let mut why = None;
    let mut algorithm = r.algorithm.clone();
    if r.defaulted && !block::has_wall(&p.file) {
        // Without a wall the default grid has no wall spacing to keep:
        // smoothing only.
        algorithm = VolumeAlgorithm::Variational {
            wall_orthogonality: Some(false),
            wall_sliding: None,
            volume_weight: None,
            wall_weight: None,
            max_iterations: None,
        };
        settings.mesher.block = Some(algorithm.clone());
        why = Some(
            "the topology has no wall patch, so the variational grid has no wall orthogonality or wall spacing terms".to_string(),
        );
    }
    let report = match block::generate_with(&p.file, &algorithm, r.handoff, r.extra, &dir, &name) {
        // The default grid cannot be built (a folded cell): TFI, said why, and the settings
        // written with TFI so that they rebuild this mesh. An algorithm
        // the settings name is never replaced.
        Err(e)
            if r.defaulted
                && matches!(
                    e.code,
                    ErrorCode::GenerationFailed | ErrorCode::ValidationFailed
                ) =>
        {
            let tfi = VolumeAlgorithm::Tfi;
            let report = block::generate_with(&p.file, &tfi, r.handoff, r.extra, &dir, &name)?;
            settings.mesher.block = Some(tfi);
            why = Some(format!(
                "the default variational grid could not be built ({}), so the grid is TFI",
                e.message
            ));
            report
        }
        other => other?,
    };
    let settings_file = write_into(ctx, &i.output, "settings.json", &pretty(&settings)?)?;
    let out = i.output.trim_end_matches('/');
    let made = if p.file.interfaces.is_empty() {
        "block-structured hexahedra"
    } else {
        "block-structured hexahedra, joined into polyhedra at the non-conformal interfaces"
    };
    let mut mesher = json!({"default": "block", "made": made});
    if let Some(why) = why {
        mesher["why"] = json!(why);
    }
    Ok(json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": i.output,
        "mesher": mesher,
        "patches": "the topology",
        "size_basis": {"from": "the topology: its cell counts and spacings (block.set_count, block.set_distribution)"},
        "settings": settings_file,
        "report": report,
        "next": format!(
            "Open {out}/{} in MurmelCraft or hand it to FoehnCraft. To change the grid, edit the topology (kofl call block.set_count, block.set_distribution, block.move_vertex) or mesher.block in {out}/settings.json, and run kofl mesh again with --settings; output.paraview and output.gmsh (or --paraview, --gmsh) add the viewer files.",
            p.resolved.handoff.file_name()
        ),
    }))
}

/// The patch map beside the geometry that belongs to it, if any.
pub(crate) fn sibling_map(
    ctx: &Context,
    geometry: &str,
    digest: &str,
) -> Option<(String, PatchMap)> {
    let path = Path::new(geometry);
    let stem = path.file_stem()?.to_string_lossy().into_owned();
    for name in [format!("{stem}.patches.json"), "patches.json".to_string()] {
        let candidate = path.with_file_name(&name).to_string_lossy().into_owned();
        let Ok(bytes) = ctx.read(&candidate) else {
            continue;
        };
        let Ok(value) = serde_json::from_slice::<Value>(&bytes) else {
            continue;
        };
        if value["source_sha256"].as_str() != Some(digest) {
            continue;
        }
        if let Ok(map) = serde_json::from_value::<PatchMap>(value) {
            return Some((candidate, map));
        }
    }
    None
}

/// Patches whose role a duct cannot mesh yet, refused with the fix.
fn check_roles(map: &PatchMap, from: &str) -> Result<(), Diagnostic> {
    let PatchMap::Map(m) = map else {
        return Ok(());
    };
    let open: Vec<&str> = m
        .patches
        .iter()
        .filter(|p| p.role == PatchRole::Unspecified)
        .map(|p| p.name.as_str())
        .collect();
    if open.is_empty() {
        return Ok(());
    }
    Err(Diagnostic::new(
        "invalid_patch_map",
        format!(
            "{} from {from} {} no role: set it with `kofl call patch.set_role` (inlet, outlet or wall), or find the openings with `kofl call patch.propose`; a closed domain has walls only",
            open.join(", "),
            if open.len() == 1 { "has" } else { "have" }
        ),
    ))
}

pub(crate) fn prepare(i: &BuildInput, ctx: &Context) -> Result<Prepared, Diagnostic> {
    if !is_surface(&i.geometry) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{}: kofl mesh reads a closed STL, a MurmelCraft surface file (.vtkhdf), a STEP file (.step, .stp) or a block topology (.json, written by block.template)",
                i.geometry
            ),
        )
        .with_path(&i.geometry));
    }
    let stl = ctx.read(&i.geometry)?;
    let digest = settings::source_digest(&stl)?;
    let (patches_from, map) = match &i.patches {
        Some(path) => (path.clone(), json_file::<PatchMap>(ctx, path)?),
        None => match sibling_map(ctx, &i.geometry, &digest) {
            Some(found) => found,
            None => match mesh_engine::surface::embedded_patch_map(&stl)? {
                Some(map) => (
                    "the patches of the surface file".to_string(),
                    PatchMap::Map(map),
                ),
                None => {
                    let surface = PatchSurface::import(&stl, None)?;
                    let map = serde_json::to_value(surface.initial_map())
                        .and_then(serde_json::from_value::<PatchMap>)
                        .map_err(|e| Diagnostic::new("serialization_failed", e))?;
                    ("the STL solid names".to_string(), map)
                }
            },
        },
    };
    check_roles(&map, &patches_from)?;
    ctx.limit("source facets", map.facet_count(), |l| l.max_duct_facets)?;
    let mut s: MeshSettings = match &i.settings {
        Some(path) => json_file(ctx, path)?,
        None => MeshSettings::default(),
    };
    if i.level.is_some() {
        s.size.level = i.level;
    }
    if let Some(m) = i.mesher {
        s.mesher.default = Some(m);
    }
    if i.plan == Some(true) {
        if let Some(m) = i.mesher
            && m != MesherKind::Auto
        {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "--plan shows the regions of --mesher auto; --mesher {} has none",
                    serde_json::to_value(m)
                        .unwrap_or_default()
                        .as_str()
                        .unwrap_or("")
                ),
            ));
        }
        s.mesher.default = Some(MesherKind::Auto);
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
    let resolved = settings::resolve(&stl, &map, &s)?;
    ctx.limit("layers", resolved.partition.layers, |l| l.max_duct_layers)?;
    Ok(Prepared {
        stl,
        map,
        patches_from,
        resolved,
    })
}

/// What a build made: the mesher's report, which mesher made the mesh
/// and, when auto meshed the domain polyhedral, why; with auto, the plan
/// (a row per region) and the mesher of every region for settings.json.
struct Built {
    report: Value,
    mesher: Value,
    plan: Option<Plan>,
}

/// The plan of an auto build.
struct Plan {
    rows: Vec<Value>,
    svg: String,
    /// `plan.vtu`, with the ParaView files.
    vtu: Option<Vec<u8>>,
    regions: BTreeMap<usize, RegionMesher>,
}

impl Plan {
    fn of(
        f: &fill::Filled,
        geometry: &str,
        note: &str,
        paraview: bool,
    ) -> Result<Self, Diagnostic> {
        let rows = fill::plan(&f.report);
        let regions = rows
            .iter()
            .filter_map(|r| {
                let id = r["region"].as_u64()? as usize;
                let m = if r["mesher"] == "sweep" {
                    RegionMesher::Sweep
                } else {
                    RegionMesher::Polyhedral
                };
                Some((id, m))
            })
            .collect();
        let svg = fill::plan_picture(
            &f.view,
            &rows,
            &format!("Plan of {geometry}: hexahedra (blue) and polyhedra (orange)"),
            note,
        );
        let vtu = if paraview {
            Some(fill::plan_vtu(&f.view, &rows)?)
        } else {
            None
        };
        Ok(Self {
            rows,
            svg,
            vtu,
            regions,
        })
    }
}

/// The polyhedral mesh of the whole domain.
fn polyhedral(
    p: &Prepared,
    dir: &mesh_engine::MeshDirectory,
    name: &std::ffi::OsStr,
) -> Result<Value, Diagnostic> {
    Ok(duct::generate_with(
        &p.stl,
        &p.map,
        &p.resolved.partition,
        dir,
        name,
        p.resolved.handoff,
        p.resolved.extra,
    )?)
}

/// The wall tolerance a build tightened (the scaffold of a polyhedral
/// mesh, or of the polyhedra behind the cuts of an auto mesh; of several
/// shells there, the tightest), if it did.
fn wall_tolerance(report: &Value) -> Option<&Value> {
    let surfaces = &report["remainder"]["surface"];
    let behind_cuts = match surfaces.as_array() {
        Some(all) => all.iter().collect(),
        None => vec![surfaces],
    };
    std::iter::once(&report["scaffold"]["build"]["wall_tolerance"])
        .chain(
            behind_cuts
                .into_iter()
                .map(|s| &s["scaffold"]["wall_tolerance"]),
        )
        .filter(|w| w["used"].is_f64())
        .min_by(|a, b| {
            a["used"]
                .as_f64()
                .partial_cmp(&b["used"].as_f64())
                .unwrap_or(std::cmp::Ordering::Equal)
        })
}

/// Whether the domain has an inlet and an outlet, which the flow potential
/// of the sweeps runs between.
fn flows(map: &PatchMap) -> bool {
    match map {
        PatchMap::Ports(_) => true,
        PatchMap::Map(m) => [PatchRole::Inlet, PatchRole::Outlet]
            .iter()
            .all(|r| m.patches.iter().any(|p| p.role == *r)),
    }
}

/// `auto`: the sweep fill with the polyhedra behind the cuts sized from
/// the settings; the whole domain polyhedral when the fill is not a whole
/// mesh, with the reason (maintainer, 2026-11-30).
fn auto(
    p: &Prepared,
    opts: fill::FillOptions,
    geometry: &str,
    dir: &mesh_engine::MeshDirectory,
    name: &std::ffi::OsStr,
) -> Result<Built, Diagnostic> {
    let filled = fill_regions(p, opts)?;
    let reason = match &filled {
        Ok(f) => fill::incomplete(f),
        Err(e) => Some(e.clone()),
    };
    match (filled, reason) {
        (Ok(f), None) => {
            let mesh = f
                .mesh
                .as_ref()
                .ok_or_else(|| Diagnostic::new("generation_failed", "no mesh"))?;
            fill::write(
                mesh,
                &f.report,
                p.resolved.handoff,
                p.resolved.extra,
                dir,
                name,
            )?;
            let sweeps = f.report["sweeps"].as_array().map_or(0, Vec::len);
            let hexahedra: u64 = f.report["sweeps"]
                .as_array()
                .map_or(0, |a| a.iter().filter_map(|s| s["cells"].as_u64()).sum());
            let polyhedra = f.report["remainder"]["cells"].as_u64().unwrap_or(0);
            let plan = Plan::of(&f, geometry, "", p.resolved.extra.paraview)?;
            Ok(Built {
                mesher: json!({
                    "default": "auto",
                    "made": if polyhedra > 0 { "hexahedra in the sweeps, polyhedra in the rest, joined at the cuts" } else { "hexahedra from port to port" },
                    "sweeps": sweeps,
                    "hexahedra": hexahedra,
                    "polyhedra": polyhedra,
                }),
                report: f.report,
                plan: Some(plan),
            })
        }
        (filled, reason) => {
            let reason = reason.unwrap_or_default();
            let note = format!("The whole domain was meshed polyhedral: {reason}");
            let plan = filled
                .ok()
                .map(|f| Plan::of(&f, geometry, &note, p.resolved.extra.paraview))
                .transpose()?;
            let report = polyhedral(p, dir, name)?;
            Ok(Built {
                mesher: json!({
                    "default": "auto",
                    "made": "polyhedral everywhere",
                    "why": reason,
                }),
                report,
                plan,
            })
        }
    }
}

/// The sweep fill of `auto` with the settings' sizes and region choice;
/// `Err` holds why the domain cannot be filled (a wrong `mesher.regions`
/// is refused instead: it is the engineer's to fix).
fn fill_regions(
    p: &Prepared,
    opts: fill::FillOptions,
) -> Result<Result<fill::Filled, String>, Diagnostic> {
    let map =
        serde_json::to_value(&p.map).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    let filled = if flows(&p.map) {
        match fill::fill_with(
            &p.stl,
            &map,
            opts,
            p.resolved.partition.volume_scaffold.as_ref(),
            &p.resolved.regions,
        ) {
            // a wrong mesher.regions is the engineer's to fix, not a reason
            // to mesh polyhedral
            Err(e) if e.code == ErrorCode::InvalidArguments => return Err(e.into()),
            other => other.map_err(|e| e.message),
        }
    } else {
        Err("a sweep follows the flow from an inlet to an outlet, and this domain has no inlet or no outlet".into())
    };
    Ok(filled)
}

/// Write a small file into the bundle directory `output`.
fn write_into(ctx: &Context, output: &str, file: &str, bytes: &[u8]) -> Result<Value, Diagnostic> {
    let path = format!("{}/{file}", output.trim_end_matches('/'));
    let (bundle, name) = ctx.target(&path)?;
    bundle
        .write_new(&name, bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(&path))?;
    Ok(json!({ "path": path, "blake3": mesh_engine::file_digest(bytes) }))
}

fn pretty(v: &impl Serialize) -> Result<Vec<u8>, Diagnostic> {
    let mut bytes =
        serde_json::to_vec_pretty(v).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    bytes.push(b'\n');
    Ok(bytes)
}

/// `--plan`: the regions of auto and the mesher each gets, no mesh. The
/// remainder is not meshed (the join is checked when meshing).
fn plan_only(
    p: &Prepared,
    opts: fill::FillOptions,
    geometry: &str,
) -> Result<(Value, Option<Plan>), Diagnostic> {
    let preview = fill::FillOptions {
        join: false,
        ..opts
    };
    Ok(match fill_regions(p, preview)? {
        Ok(f) => {
            let plan = Plan::of(
                &f,
                geometry,
                "To change it, edit mesher.regions in settings.json (a pipe region sweep or polyhedral) and run kofl mesh with --settings.",
                p.resolved.extra.paraview,
            )?;
            (
                json!({"default": "auto", "made": "plan only, no mesh"}),
                Some(plan),
            )
        }
        Err(why) => (
            json!({"default": "auto", "made": "plan only, no mesh", "why": format!("auto would mesh the whole domain polyhedral: {why}")}),
            None,
        ),
    })
}

pub(crate) fn build(input: Value, ctx: &Context) -> Run {
    let i: BuildInput = decode(input)?;
    if is_topology(&i.geometry) {
        return build_block(&i, ctx);
    }
    let p = prepare(&i, ctx)?;
    let only_plan = i.plan == Some(true);
    let (dir, name) = ctx.target(&i.output)?;
    let built = match p.resolved.fill {
        Some(opts) if only_plan => {
            let (mesher, plan) = plan_only(&p, opts, &i.geometry)?;
            dir.bundle(&name)
                .map_err(|e| Diagnostic::new("io_error", e).with_path(&i.output))?
                .finish();
            Built {
                report: Value::Null,
                mesher,
                plan,
            }
        }
        Some(opts) => auto(&p, opts, &i.geometry, &dir, &name)?,
        None => Built {
            report: polyhedral(&p, &dir, &name)?,
            mesher: json!({"default": "polyhedral", "made": "polyhedral everywhere"}),
            plan: None,
        },
    };
    let mut settings = p.resolved.settings.clone();
    let mut size_basis = p.resolved.size_basis.clone();
    // a wall remeshed with a tighter tolerance: settings.json keeps the
    // tolerance used, so building with it gives the same mesh
    if let Some(w) = wall_tolerance(&built.report) {
        settings.advanced.tolerance = w["used"].as_f64();
        size_basis["wall_tolerance"] = w.clone();
    }
    let mut files = Vec::new();
    if let Some(plan) = &built.plan {
        settings.mesher.regions = plan.regions.clone();
        files.push(write_into(ctx, &i.output, "plan.svg", plan.svg.as_bytes())?);
        if let Some(vtu) = &plan.vtu {
            files.push(write_into(ctx, &i.output, "plan.vtu", vtu)?);
        }
        let doc = json!({
            "format": "koflcraft.mesh-plan",
            "format_version": 1,
            "geometry": i.geometry,
            "mesher": built.mesher,
            "regions": plan.rows,
        });
        files.push(write_into(ctx, &i.output, "plan.json", &pretty(&doc)?)?);
    }
    let bytes = pretty(&settings)?;
    let settings_file = write_into(ctx, &i.output, "settings.json", &bytes)?;
    let out = i.output.trim_end_matches('/');
    let next = if only_plan {
        format!(
            "Open {out}/plan.svg: blue regions get hexahedra, orange ones polyhedra. To change a region, edit mesher.regions in {out}/settings.json; then run kofl mesh {} NEW_OUTPUT_DIR --settings {out}/settings.json.",
            i.geometry
        )
    } else {
        format!(
            "Open {out}/{} in MurmelCraft or hand it to FoehnCraft. To change the mesh, edit {out}/settings.json and run kofl mesh again with --settings; output.paraview and output.gmsh (or --paraview, --gmsh) add the viewer files.",
            p.resolved.handoff.file_name()
        )
    };
    let mut result = json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": i.output,
        "mesher": built.mesher,
        "patches": p.patches_from,
        "size_basis": size_basis,
        "settings": settings_file,
        "report": built.report,
        "next": next,
    });
    if let Some(plan) = built.plan {
        result["plan"] = json!({ "regions": plan.rows, "files": files });
    }
    Ok(result)
}
