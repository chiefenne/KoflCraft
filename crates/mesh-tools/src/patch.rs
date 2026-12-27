//! The boundary patch tools (`patch.*`, BC-01, BC-02): each reads an STL
//! and a patch map (or a MurmelCraft surface file, which carries both),
//! applies one operation and writes a new patch map, so an
//! agent defines the boundary of a FoehnCraft case step by step and the
//! journal replays every step (AG-13). `patch.list` only reads.

use mesh_engine::Resolution;
use mesh_engine::patches::{
    self, Contain, Motion, PatchMap, PatchRole, PatchSurface, Selection, Target,
};
use mesh_engine::skeleton::topology_skeleton;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

pub const PATCH_RESULT_FORMAT: &str = "koflcraft.patch-result";

/// The surface in the file `path`; `resolution` is that of a STEP file.
fn surface(
    ctx: &Context,
    path: &str,
    resolution: Option<Resolution>,
) -> Result<PatchSurface, Diagnostic> {
    import(
        ctx,
        &crate::flow::read_geometry(ctx, path, None)?,
        resolution,
    )
}

fn import(
    ctx: &Context,
    bytes: &[u8],
    resolution: Option<Resolution>,
) -> Result<PatchSurface, Diagnostic> {
    // the file size limit bounds the import; the facet limit follows
    let surface = PatchSurface::import_at(bytes, resolution, None)?;
    ctx.limit("patch facets", surface.facet_count(), |l| {
        l.max_patch_facets
    })?;
    Ok(surface)
}

/// The patch map of a call: the file `patches`, or, without it, the
/// patches a MurmelCraft surface file carries. An STL has no roles, so it
/// needs a map.
pub(crate) fn patch_map(
    ctx: &Context,
    surface: &str,
    patches: Option<&str>,
) -> Result<PatchMap, Diagnostic> {
    if let Some(p) = patches {
        return json_file(ctx, p);
    }
    let bytes = crate::flow::read_geometry(ctx, surface, None)?;
    embedded(&bytes, surface)
}

/// The patches the surface file or the flow space file itself holds.
fn embedded(bytes: &[u8], surface: &str) -> Result<PatchMap, Diagnostic> {
    mesh_engine::surface::embedded_patch_map(bytes)?.ok_or_else(|| {
        Diagnostic::new(
            "invalid_arguments",
            "an STL carries no patch roles: give a patch map as `patches`, or a MurmelCraft surface file (.vtkhdf) as `surface`",
        )
        .with_path(surface)
    })
}

/// Write the new map and report it with its evidence.
fn write(
    ctx: &Context,
    surface: &PatchSurface,
    output: &str,
    (map, change): (PatchMap, patches::Change),
) -> Run {
    let summary = surface.summary(&map)?;
    let mut bytes =
        serde_json::to_vec_pretty(&map).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    bytes.push(b'\n');
    let (dir, name) = ctx.target(output)?;
    dir.write_new(&name, &bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(output))?;
    Ok(json!({
        "format": PATCH_RESULT_FORMAT,
        "format_version": crate::FORMAT_VERSION,
        "output": output,
        "files": [{ "path": output, "blake3": mesh_engine::file_digest(&bytes) }],
        "change": change,
        "summary": summary,
    }))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct InitInput {
    pub surface: String,
    pub output: String,
    /// How finely a STEP file is cut into triangles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
}

pub(crate) fn init(input: Value, ctx: &Context) -> Run {
    let i: InitInput = decode(input)?;
    let s = surface(ctx, &i.surface, i.resolution)?;
    let map = s.initial_map();
    let created = map.patches.iter().map(|p| p.name.clone()).collect();
    write(
        ctx,
        &s,
        &i.output,
        (
            map,
            patches::Change {
                facets_changed: s.facet_count(),
                created,
                removed: Vec::new(),
                unpaired: Vec::new(),
            },
        ),
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ListInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
}

pub(crate) fn list(input: Value, ctx: &Context) -> Run {
    let i: ListInput = decode(input)?;
    let map: PatchMap = patch_map(ctx, &i.surface, i.patches.as_deref())?;
    let s = surface(ctx, &i.surface, map.resolution)?;
    Ok(json!(s.summary(&map)?))
}

/// The fields every selection tool shares.
#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SelectInput<S> {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    /// The patch the selected facets move to; created when new.
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<PatchRole>,
    /// Move only facets of these patches.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub within: Option<Vec<String>>,
    #[serde(flatten)]
    pub selection: S,
}

#[derive(Deserialize, Serialize)]
pub struct PlaneArgs {
    pub point: [f64; 3],
    pub normal: [f64; 3],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerance: Option<f64>,
}

#[derive(Deserialize, Serialize)]
pub struct BoxArgs {
    pub min: [f64; 3],
    pub max: [f64; 3],
    #[serde(default)]
    pub contain: Contain,
}

#[derive(Deserialize, Serialize)]
pub struct NormalArgs {
    pub direction: [f64; 3],
    pub max_angle_deg: f64,
}

#[derive(Deserialize, Serialize)]
pub struct GrowArgs {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seed_facet: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seed_point: Option<[f64; 3]>,
    pub feature_angle_deg: f64,
}

/// `serde(flatten)` does not refuse unknown fields, so compare the keys
/// with the schema's.
fn closed(input: &Value, schema: Value) -> Result<(), Diagnostic> {
    let known = &schema["properties"];
    if let Some(object) = input.as_object()
        && let Some(extra) = object.keys().find(|k| known.get(k.as_str()).is_none())
    {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!("unknown field `{extra}`"),
        ));
    }
    Ok(())
}

fn select<S: serde::de::DeserializeOwned>(
    input: Value,
    ctx: &Context,
    schema: fn() -> Value,
    selection: impl FnOnce(S) -> Selection,
) -> Run {
    closed(&input, schema())?;
    let i: SelectInput<S> = decode(input)?;
    let map: PatchMap = patch_map(ctx, &i.surface, i.patches.as_deref())?;
    let s = surface(ctx, &i.surface, map.resolution)?;
    let target = Target {
        name: i.name,
        role: i.role,
        within: i.within,
    };
    let result = s.select(&map, &selection(i.selection), &target)?;
    write(ctx, &s, &i.output, result)
}

pub(crate) fn select_plane(input: Value, ctx: &Context) -> Run {
    select(input, ctx, crate::schemas::patch_plane, |a: PlaneArgs| {
        Selection::Plane {
            point: a.point,
            normal: a.normal,
            tolerance: a.tolerance,
        }
    })
}

pub(crate) fn select_box(input: Value, ctx: &Context) -> Run {
    select(input, ctx, crate::schemas::patch_box, |a: BoxArgs| {
        Selection::Box {
            min: a.min,
            max: a.max,
            contain: a.contain,
        }
    })
}

pub(crate) fn select_normal(input: Value, ctx: &Context) -> Run {
    select(input, ctx, crate::schemas::patch_normal, |a: NormalArgs| {
        Selection::Normal {
            direction: a.direction,
            max_angle_deg: a.max_angle_deg,
        }
    })
}

pub(crate) fn grow(input: Value, ctx: &Context) -> Run {
    select(input, ctx, crate::schemas::patch_grow, |a: GrowArgs| {
        Selection::Grow {
            seed_facet: a.seed_facet,
            seed_point: a.seed_point,
            feature_angle_deg: a.feature_angle_deg,
        }
    })
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SplitInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    pub patch: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub feature_angle_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub names: Option<Vec<String>>,
}

pub(crate) fn split(input: Value, ctx: &Context) -> Run {
    let i: SplitInput = decode(input)?;
    let map: PatchMap = patch_map(ctx, &i.surface, i.patches.as_deref())?;
    let s = surface(ctx, &i.surface, map.resolution)?;
    let result = s.split(&map, &i.patch, i.feature_angle_deg, i.names.as_deref())?;
    write(ctx, &s, &i.output, result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MergeInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    /// The patches to join.
    pub merge: Vec<String>,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<PatchRole>,
}

pub(crate) fn merge(input: Value, ctx: &Context) -> Run {
    let i: MergeInput = decode(input)?;
    let map: PatchMap = patch_map(ctx, &i.surface, i.patches.as_deref())?;
    let s = surface(ctx, &i.surface, map.resolution)?;
    s.check(&map)?;
    let result = patches::merge(&map, &i.merge, &i.name, i.role)?;
    write(ctx, &s, &i.output, result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RenameInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    pub from: String,
    pub to: String,
}

pub(crate) fn rename(input: Value, ctx: &Context) -> Run {
    let i: RenameInput = decode(input)?;
    let map: PatchMap = patch_map(ctx, &i.surface, i.patches.as_deref())?;
    let s = surface(ctx, &i.surface, map.resolution)?;
    s.check(&map)?;
    let result = patches::rename(&map, &i.from, &i.to)?;
    write(ctx, &s, &i.output, result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetRoleInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    pub name: String,
    pub role: PatchRole,
    /// With the role periodic: the patch it repeats on (BC-04).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub partner: Option<String>,
    /// With the role periodic: the motion that carries `name` onto
    /// `partner`; found from the two patches when both are planes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub motion: Option<Motion>,
}

pub(crate) fn set_role(input: Value, ctx: &Context) -> Run {
    let i: SetRoleInput = decode(input)?;
    let map: PatchMap = patch_map(ctx, &i.surface, i.patches.as_deref())?;
    let s = surface(ctx, &i.surface, map.resolution)?;
    s.check(&map)?;
    let result = match (i.role, &i.partner) {
        (PatchRole::Periodic, Some(partner)) => s.set_periodic(&map, &i.name, partner, i.motion)?,
        (PatchRole::Periodic, None) => {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "the role periodic needs `partner`, the patch {} repeats on",
                    i.name
                ),
            ));
        }
        (_, None) if i.motion.is_none() => patches::set_role(&map, &i.name, i.role)?,
        _ => {
            return Err(Diagnostic::new(
                "invalid_arguments",
                "`partner` and `motion` go with the role periodic only",
            ));
        }
    };
    write(ctx, &s, &i.output, result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct DetectPortsInput {
    pub surface: String,
    pub output: String,
    /// Candidate ids for the inlet and the outlet (default 0 and 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inlet: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outlet: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub planar_angle_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub candidates: Option<usize>,
    /// How finely a STEP file is cut into triangles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
}

/// Find the planar end caps of a bare closed STL and write a map with
/// `walls`, `inlet` and `outlet` (BC-03, ports).
pub(crate) fn detect_ports(input: Value, ctx: &Context) -> Run {
    let i: DetectPortsInput = decode(input)?;
    let s = surface(ctx, &i.surface, i.resolution)?;
    let defaults = mesh_engine::ports::PortOptions::default();
    let detection = s.detect_ports(mesh_engine::ports::PortOptions {
        planar_angle_deg: i.planar_angle_deg.unwrap_or(defaults.planar_angle_deg),
        candidates: i.candidates.unwrap_or(defaults.candidates),
    })?;
    let (inlet, outlet) = (i.inlet.unwrap_or(0), i.outlet.unwrap_or(1));
    let map = s.port_map(&detection, inlet, outlet)?;
    let ports = map.facet_patch.iter().filter(|&&p| p != 0).count();
    let change = patches::Change {
        facets_changed: s.facet_count(),
        created: vec!["walls".into(), "inlet".into(), "outlet".into()],
        removed: Vec::new(),
        unpaired: Vec::new(),
    };
    let mut result = write(ctx, &s, &i.output, (map, change))?;
    let strength = |c: &mesh_engine::ports::PortCandidate| c.score;
    let next = detection.candidates.get(2).map(strength).unwrap_or(0.0);
    result["detection"] = json!({
        "inlet": inlet,
        "outlet": outlet,
        "port_facets": ports,
        "planar_regions": detection.planar_regions,
        "disc_regions": detection.disc_regions,
        // how clearly the two picked caps stand out from the next candidate
        "margin": strength(&detection.candidates[inlet]).min(strength(&detection.candidates[outlet])) - next,
        "candidates": detection.candidates,
        "note": "Inlet and outlet are the two most pipe-end-like caps; which is which is a guess. Swap or pick others with `inlet` and `outlet` (candidate ids).",
    });
    Ok(result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ProposeInput {
    pub surface: String,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub feature_angle_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plane_angle_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fit_tolerance: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub merge_walls: Option<bool>,
    /// How finely a STEP file is cut into triangles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
}

/// Split a bare closed STL into the faces an engineer names (BC-03):
/// openings, box sides, the cut faces of a sector or a half model and
/// walls, each with its primitive and evidence.
pub(crate) fn propose(input: Value, ctx: &Context) -> Run {
    use mesh_engine::proposals::ProposalOptions;
    let i: ProposeInput = decode(input)?;
    let s = surface(ctx, &i.surface, i.resolution)?;
    let d = ProposalOptions::default();
    let proposal = s.propose_patches(ProposalOptions {
        feature_angle_deg: i.feature_angle_deg.unwrap_or(d.feature_angle_deg),
        plane_angle_deg: i.plane_angle_deg.unwrap_or(d.plane_angle_deg),
        fit_tolerance: i.fit_tolerance.unwrap_or(d.fit_tolerance),
        merge_walls: i.merge_walls.unwrap_or(d.merge_walls),
    })?;
    let created = proposal
        .map
        .patches
        .iter()
        .map(|p| p.name.clone())
        .collect();
    let change = patches::Change {
        facets_changed: s.facet_count(),
        created,
        removed: Vec::new(),
        unpaired: Vec::new(),
    };
    let mut result = write(ctx, &s, &i.output, (proposal.map.clone(), change))?;
    let mut next = if proposal.needs_role.is_empty() {
        "Every patch has a role. Rename patches with patch.rename, then write the FoehnCraft skeleton with bc.skeleton.".to_string()
    } else {
        format!(
            "Give {} a role with patch.set_role (an opening is usually an inlet or an outlet; a box side a wall, a symmetry plane or a far field), then write the FoehnCraft skeleton with bc.skeleton.",
            proposal.needs_role.join(", ")
        )
    };
    if let Some(sector) = &proposal.sector {
        next = format!("{} {next}", sector_note(sector));
    }
    result["proposal"] = json!({
        "feature_angle_deg": proposal.feature_angle_deg,
        "regions": proposal.regions,
        "needs_role": proposal.needs_role,
        "next": next,
    });
    if let Some(sector) = &proposal.sector {
        result["proposal"]["sector"] = json!(sector);
    }
    Ok(result)
}

/// What a person reads about the sector or the half model a part was
/// found to be: its angle, its axis, and what its cut faces were proposed
/// as.
fn sector_note(s: &mesh_engine::proposals::SectorCuts) -> String {
    // four significant digits, no trailing zeros, no -0
    let digits = |x: f64| {
        let t = format!("{x:.3e}").parse::<f64>().unwrap_or(x) + 0.0;
        if t.abs() < 1e-9 {
            "0".to_string()
        } else {
            format!("{t}")
        }
    };
    let triple = |p: [f64; 3]| format!("({}, {}, {})", digits(p[0]), digits(p[1]), digits(p[2]));
    if let [cut] = s.patches.as_slice() {
        // a half model: one cut face, and the axis found from the walls
        return format!(
            "The part looks like half of a {} about the line through {} along {}: its cut face {cut} is proposed as a symmetry plane. If it is a wall after all, change it with patch.set_role.",
            if s.revolved >= 0.99 {
                "body of revolution".to_string()
            } else {
                format!(
                    "body that turns ({} % of its walls are a surface of revolution)",
                    (100.0 * s.revolved).round()
                )
            },
            triple(s.axis_point),
            triple(s.axis),
        );
    }
    if s.paired {
        // the cut faces do not meet: a passage of a vaned wheel
        return format!(
            "The part looks like one passage of a wheel of {} vanes ({}\u{b0} each) about the line through {} along {}: its cut faces {} are proposed as a periodic pair, the first turned onto the second. If they are the two ends of a bent duct after all, change their roles with patch.set_role.",
            s.count,
            digits(s.angle_deg),
            triple(s.axis_point),
            triple(s.axis),
            s.patches.join(" and "),
        );
    }
    format!(
        "The part looks like one of {} sectors of {}\u{b0} of a {} about the line through {} along {}: its cut faces {} are proposed as symmetry planes, one patch each. If they are walls after all, change them with patch.set_role.",
        s.count,
        digits(s.angle_deg),
        if s.revolved >= 0.99 {
            "body of revolution"
        } else {
            "body that repeats"
        },
        triple(s.axis_point),
        triple(s.axis),
        s.patches.join(" and "),
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SkeletonInput {
    /// The surface of the patches, or in its place a block topology.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface: Option<String>,
    /// The one space of a flow space file that holds several.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub space: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub topology: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    /// The mesh file the case reads (default `foehncraft.vtu`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh: Option<String>,
    /// The unit of the surface and of the motions of its periodic patches;
    /// default: what the file says, else millimetres, as `mesh.build`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<mesh_engine::Units>,
}

/// Write the FoehnCraft boundary-condition skeleton of a patch map (BC-05).
/// The mesh file of a block mesh bundle.
pub(crate) const BLOCK_MESH: &str = "foehncraft.vtkhdf";

pub(crate) fn bc_skeleton(input: Value, ctx: &Context) -> Run {
    let i: SkeletonInput = decode(input)?;
    let k = match (&i.surface, &i.topology) {
        (Some(path), None) => {
            let bytes = crate::flow::read_geometry(ctx, path, i.space.as_deref())?;
            let map: PatchMap = match &i.patches {
                Some(p) => json_file(ctx, p)?,
                None => embedded(&bytes, path)?,
            };
            let s = import(ctx, &bytes, map.resolution)?;
            let units = match i.units {
                Some(u) => u,
                None => mesh_engine::surface::units_in(&bytes)?.unwrap_or_default(),
            };
            s.bc_skeleton(&map, i.mesh.as_deref().unwrap_or("foehncraft.vtu"), units)?
        }
        (None, Some(path)) if i.patches.is_none() && i.space.is_none() && i.units.is_none() => {
            topology_skeleton(
                &crate::block::topology(ctx, path)?,
                i.mesh.as_deref().unwrap_or(BLOCK_MESH),
            )?
        }
        _ => {
            return Err(Diagnostic::new(
                "invalid_arguments",
                "give either a surface (with its patch map, `patches`, and its `units`) or a block topology, whose patches and unit are in the file",
            ));
        }
    };
    let bytes = k.text.as_bytes();
    let (dir, name) = ctx.target(&i.output)?;
    dir.write_new(&name, bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(&i.output))?;
    let mut result = json!(k);
    result["format_version"] = json!(crate::FORMAT_VERSION);
    result["output"] = json!(i.output);
    result["files"] = json!([{ "path": i.output, "blake3": mesh_engine::file_digest(bytes) }]);
    Ok(result)
}
