//! The heal tools (`heal.check`, `heal.repair`; HEAL-13, HEAL-14) and the
//! check `kofl mesh` does before it meshes (BS-35, HEAL-15). MurmelCraft's
//! Heal step has the same tools on the same code.

use mesh_engine::heal::{self, ForMesh, HealRepair, Sizes};
use mesh_engine::patches::PatchMap;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

pub const HEAL_RESULT_FORMAT: &str = "koflcraft.heal-result";

fn sizes(cell_size: Option<f64>, weld_tol: Option<f64>) -> Result<Sizes, Diagnostic> {
    for (name, v) in [("cell_size", cell_size), ("weld_tol", weld_tol)] {
        if v.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!("{name} is a length above 0"),
            ));
        }
    }
    Ok(Sizes {
        cell_size,
        weld_tol,
    })
}

fn open(ctx: &Context, surface: &str, patches: Option<&str>) -> Result<heal::Broken, Diagnostic> {
    let bytes = ctx.read(surface)?;
    let map: Option<PatchMap> = patches.map(|p| json_file(ctx, p)).transpose()?;
    let broken =
        heal::open(&bytes, map.as_ref()).map_err(|e| Diagnostic::from(e).with_path(surface))?;
    ctx.limit("patch facets", broken.counts()[1], |l| l.max_patch_facets)?;
    Ok(broken)
}

/// Whether the mesher takes the bytes of a surface as they are.
fn ready(bytes: &[u8]) -> bool {
    mesh_engine::surface::import_closed(bytes, None).is_ok()
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CheckInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_size: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weld_tol: Option<f64>,
    /// Items listed at most.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub limit: Option<usize>,
}

/// List what is wrong with a surface.
pub(crate) fn check(input: Value, ctx: &Context) -> Run {
    let i: CheckInput = decode(input)?;
    let sizes = sizes(i.cell_size, i.weld_tol)?;
    let broken = open(ctx, &i.surface, i.patches.as_deref())?;
    let report = broken.check(&sizes)?;
    let takes = ready(&ctx.read(&i.surface)?);
    let next = match (takes, report.is_empty()) {
        (true, true) => "The surface is one closed shell: kofl mesh takes it as it is.".to_string(),
        (true, false) => format!(
            "kofl mesh takes the surface as it is. To mend what is listed: kofl heal {} NEW.vtkhdf --all.",
            i.surface
        ),
        (false, _) => format!(
            "kofl heal {0} NEW.vtkhdf does the safe repairs (points joined, duplicates out, wound outward); with --all it also removes fins and small loose pieces, fills holes and cuts crossings. For one item: heal.repair with `items` and `repair`.",
            i.surface
        ),
    };
    let mut result = heal::listing(&report, i.limit);
    if let Some(r) = result.as_object_mut() {
        r.insert("format".into(), json!("koflcraft.heal-list"));
        r.insert("format_version".into(), json!(crate::FORMAT_VERSION));
        r.insert("surface".into(), json!(i.surface));
        r.insert("mesher_takes_it".into(), json!(takes));
        r.insert("next".into(), json!(next));
    }
    Ok(result)
}

/// Which repairs a call does when it names no items.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Repairs {
    #[default]
    Safe,
    All,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RepairInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repairs: Option<Repairs>,
    /// Items of one kind, by their numbers in `heal.check`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub items: Vec<u32>,
    /// The repair of `items`; default: the one `heal.check` names.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repair: Option<HealRepair>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_size: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weld_tol: Option<f64>,
}

/// Repair a surface into a new file; the input stays as it is.
pub(crate) fn repair(input: Value, ctx: &Context) -> Run {
    let i: RepairInput = decode(input)?;
    let sizes = sizes(i.cell_size, i.weld_tol)?;
    if !i.items.is_empty() && i.repairs.is_some() || i.items.is_empty() && i.repair.is_some() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "give `repairs` (safe or all) for the whole surface, or `items` (with a `repair`, else each item's own) for chosen ones",
        ));
    }
    let as_stl = crate::build::has_extension(&i.output, "stl");
    if !as_stl && !crate::build::has_extension(&i.output, "vtkhdf") {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "the output is a surface file (.vtkhdf, with patches and the list of repairs) or an STL (.stl)",
        )
        .with_path(&i.output));
    }
    let (dir, name) = ctx.target(&i.output)?;
    let mut broken = open(ctx, &i.surface, i.patches.as_deref())?;
    let before = broken.check(&sizes)?;
    let earlier = broken.log().entries.len();
    if i.items.is_empty() {
        match i.repairs.unwrap_or_default() {
            Repairs::Safe => broken.safe(&sizes)?,
            Repairs::All => broken.all(&sizes)?,
        };
    } else {
        broken.apply(&i.items, i.repair, &sizes)?;
    }
    let bytes = if as_stl {
        broken.stl()?
    } else {
        mesh_engine::features::to_bytes(&broken.file()?)?
    };
    dir.write_new(&name, &bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(&i.output))?;
    // judged on the file as anyone will read it, not on what is in memory
    let after = heal::open(&bytes, None)?.check(&sizes)?;
    let takes = ready(&bytes);
    let mut done = heal::log_json(broken.log());
    if let Some(d) = done.as_array_mut() {
        d.drain(..earlier.min(d.len()));
    }
    let next = if takes {
        format!(
            "{0} is one closed shell. Patches without a role get one with patch.propose or patch.set_role; then kofl mesh {0} OUTPUT_DIR.",
            i.output
        )
    } else if !after.stops_mesh() && !after.loose_pieces.is_empty() {
        format!("Nothing is broken in {} any more. {ONE_SHELL}", i.output)
    } else {
        format!(
            "The mesher does not take {0} yet: `left` lists what is still wrong. kofl heal {0} NEW.vtkhdf --all does every default repair, heal.repair with `items` a chosen one; MurmelCraft shows the places.",
            i.output
        )
    };
    Ok(json!({
        "format": HEAL_RESULT_FORMAT,
        "format_version": crate::FORMAT_VERSION,
        "surface": i.surface,
        "output": i.output,
        "files": [{ "path": i.output, "blake3": mesh_engine::file_digest(&bytes) }],
        "found": heal::listing(&before, Some(0))["kinds"],
        "repairs": done,
        "left": heal::listing(&after, None),
        "mesher_takes_it": takes,
        "next": next,
    }))
}

/// What to do about a surface in several pieces.
const ONE_SHELL: &str = "The mesher takes one closed shell, so a surface in several pieces (a cavity is one too) is not meshed: remove the pieces that do not belong to it (heal.repair with `items` and the repair remove_pieces), or mesh them on their own.";

/// A surface healed for `kofl mesh`.
pub(crate) struct Healed {
    /// The surface file that is meshed.
    pub file: Vec<u8>,
    /// What was done.
    pub log: Value,
}

/// `kofl mesh` before it meshes (BS-35): `None` for a surface the mesher
/// takes as it is; a broken one healed when the safe repairs are enough,
/// with the patches of `map`; else refused with the whole list.
pub(crate) fn before_meshing(
    geometry: &str,
    data: &[u8],
    map: Option<&PatchMap>,
) -> Result<Option<Healed>, Diagnostic> {
    match heal::for_mesh(data, map).map_err(|e| Diagnostic::from(e).with_path(geometry))? {
        ForMesh::AsItIs => Ok(None),
        ForMesh::Healed { file, log } => Ok(Some(Healed { file, log })),
        ForMesh::Refused {
            report,
            why,
            all_would_do,
        } => {
            let list = heal::in_words(&report);
            let list = if list.is_empty() { why } else { list };
            let fix = if all_would_do {
                format!(
                    "This repairs it: kofl heal {geometry} NEW.vtkhdf --all. Look at the result, give an opening its role, and mesh NEW.vtkhdf. MurmelCraft shows every place."
                )
            } else if !report.loose_pieces.is_empty() {
                format!("{ONE_SHELL} kofl heal {geometry} lists every item.")
            } else {
                format!(
                    "The default repairs are not enough either: kofl heal {geometry} lists every item, heal.repair mends chosen ones, and MurmelCraft shows every place."
                )
            };
            Err(Diagnostic::new(
                "broken_surface",
                format!(
                    "The surface is broken, and the safe repairs (points joined, duplicates out, wound outward) do not make it whole. Nothing was meshed. What is wrong:\n{list}\n{fix}"
                ),
            )
            .with_path(geometry)
            .with_report(heal::listing(&report, None)))
        }
    }
}
