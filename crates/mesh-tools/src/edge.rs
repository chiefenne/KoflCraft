//! The feature line tools (`edge.*`, `feature.small`; FE-09): each reads
//! an STL (with a patch map) or a surface file, does one step of
//! "prepare for meshing" and writes a surface file 1.1 that holds the
//! surface, its patches, the lines with keep or relax and the small
//! features. MurmelCraft opens the same file; `kofl mesh` follows its
//! marks. `edge.list` only reads.

use mesh_engine::features::{self, PreparedSurface as SurfaceFile, Selection, SetClass};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

pub const EDGE_RESULT_FORMAT: &str = "koflcraft.edge-result";

fn open(ctx: &Context, surface: &str, patches: Option<&str>) -> Result<SurfaceFile, Diagnostic> {
    let bytes = crate::flow::read_geometry(ctx, surface, None)?;
    let map = match patches {
        Some(p) => Some(json_file(ctx, p)?),
        None => None,
    };
    let file = features::open(&bytes, map.as_ref())?;
    ctx.limit("patch facets", file.triangles.len(), |l| l.max_patch_facets)?;
    Ok(file)
}

/// Write the surface file and report it with the listing's summary.
fn write(ctx: &Context, file: &SurfaceFile, output: &str, extra: Value) -> Run {
    if !output.ends_with(".vtkhdf") {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "the output is a surface file: give it a name that ends in .vtkhdf",
        )
        .with_path(output));
    }
    let bytes = features::to_bytes(file)?;
    let (dir, name) = ctx.target(output)?;
    dir.write_new(&name, &bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(output))?;
    let listing = features::listing(file)?;
    let mut result = json!({
        "format": EDGE_RESULT_FORMAT,
        "format_version": crate::FORMAT_VERSION,
        "output": output,
        "files": [{ "path": output, "blake3": mesh_engine::file_digest(&bytes) }],
        "summary": listing["summary"],
        "settings": listing["settings"],
    });
    if let (Some(r), Some(e)) = (result.as_object_mut(), extra.as_object()) {
        for (k, v) in e {
            r.insert(k.clone(), v.clone());
        }
    }
    Ok(result)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct DetectInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub strong_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weak_deg: Option<f64>,
}

/// Find the feature lines and store them unmarked (FE-01).
pub(crate) fn detect(input: Value, ctx: &Context) -> Run {
    let i: DetectInput = decode(input)?;
    let mut file = open(ctx, &i.surface, i.patches.as_deref())?;
    let mut options = features::settings_of(&file)?.detect;
    if let Some(v) = i.strong_deg {
        options.strong_deg = v;
    }
    if let Some(v) = i.weak_deg {
        options.weak_deg = v;
    }
    if !(options.weak_deg > 0.0
        && options.weak_deg <= options.strong_deg
        && options.strong_deg < 180.0)
    {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "the angles must satisfy 0 < weak_deg <= strong_deg < 180",
        ));
    }
    let detection = features::detect(&mut file, options)?;
    let loose = detection
        .lines
        .iter()
        .flat_map(|l| l.ends)
        .filter(|e| matches!(e, features::LineEnd::Loose))
        .count();
    let closed = detection.lines.iter().filter(|l| l.closed).count();
    write(
        ctx,
        &file,
        &i.output,
        json!({"detection": {"closed_lines": closed, "loose_ends": loose,
               "continued_along_weak_edges": detection.continued},
               "next": "edge.propose with the cell size of the mesh proposes keep or relax for every line"}),
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ProposeInput {
    pub surface: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_size: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_size: Option<f64>,
}

fn stops_note(file: &SurfaceFile) -> Result<Value, Diagnostic> {
    let stops: Vec<Value> = features::small_of(file)?
        .iter()
        .filter(|s| s.feature.action == features::SmallAction::Stop)
        .map(|s| {
            json!({"number": s.number, "kind": features::kind_name(s.feature.kind),
                   "size": s.feature.size, "location": s.feature.location,
                   "resolved_by_min_size": 0.999 * s.feature.size / features::GAP_CELLS})
        })
        .collect();
    Ok(json!(stops))
}

/// Propose keep or relax for every line and list the small features
/// (FE-04 to FE-06).
pub(crate) fn propose(input: Value, ctx: &Context) -> Run {
    let i: ProposeInput = decode(input)?;
    let mut file = open(ctx, &i.surface, i.patches.as_deref())?;
    let prepared = features::propose(&mut file, i.cell_size, i.min_size)?;
    let mut reasons: std::collections::BTreeMap<&str, (usize, f64)> = Default::default();
    for (line, mark) in prepared.proposal.lines.iter().zip(&prepared.proposal.marks) {
        let entry = reasons.entry(mark.reason.text()).or_default();
        entry.0 += 1;
        entry.1 += line.length;
    }
    let reasons: Vec<Value> = reasons
        .into_iter()
        .map(
            |(reason, (lines, length))| json!({"reason": reason, "lines": lines, "length": length}),
        )
        .collect();
    let stops = stops_note(&file)?;
    write(
        ctx,
        &file,
        &i.output,
        json!({"by_reason": reasons, "stop_the_mesh": stops,
               "next": "edge.list shows every line; edge.set marks lines by hand; feature.small lists the small features; kofl mesh with this file follows the kept lines"}),
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SetInput {
    pub surface: String,
    pub output: String,
    pub class: SetClass,
    #[serde(flatten)]
    pub selection: Selection,
}

/// Mark lines by hand: keep, relax, or back to automatic (FE-08).
pub(crate) fn set(input: Value, ctx: &Context) -> Run {
    let i: SetInput = decode(input)?;
    let mut file = open(ctx, &i.surface, None)?;
    let marked = features::set(&mut file, &i.selection, i.class)?;
    let stops = stops_note(&file)?;
    write(
        ctx,
        &file,
        &i.output,
        json!({"marked": marked, "stop_the_mesh": stops,
               "note": "Line numbers can change after a mark, because lines that depend on it are proposed again: read them from edge.list."}),
    )
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ListInput {
    pub surface: String,
    /// Only lines of this class.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub class: Option<String>,
}

/// List the lines of a surface file with class, reason and evidence.
pub(crate) fn list(input: Value, ctx: &Context) -> Run {
    let i: ListInput = decode(input)?;
    let file = open(ctx, &i.surface, None)?;
    let mut listing = features::listing(&file)?;
    if let Some(class) = &i.class {
        if !["keep", "relax", "unmarked"].contains(&class.as_str()) {
            return Err(Diagnostic::new(
                "invalid_arguments",
                "class is keep, relax or unmarked",
            ));
        }
        if let Some(lines) = listing["lines"].as_array_mut() {
            lines.retain(|l| l["class"] == class.as_str());
        }
    }
    if let Some(o) = listing.as_object_mut() {
        o.remove("small_features");
        o.insert("format".into(), json!("koflcraft.edge-list"));
        o.insert("format_version".into(), json!(crate::FORMAT_VERSION));
    }
    Ok(listing)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SmallInput {
    pub surface: String,
    /// With `relax` or `auto`: where the changed surface file goes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub output: Option<String>,
    /// Small features (by number) the mesh may go over.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub relax: Vec<usize>,
    /// Small features (by number) handed back to the rule.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub auto: Vec<usize>,
    /// Thin gaps or walls (by number) resolved with `cell_size`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub resolve: Vec<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_size: Option<f64>,
}

/// List the small features, or set what the mesh does with some (FE-05,
/// FE-06).
pub(crate) fn small(input: Value, ctx: &Context) -> Run {
    let i: SmallInput = decode(input)?;
    let mut file = open(ctx, &i.surface, None)?;
    let changes = !i.relax.is_empty() || !i.auto.is_empty() || !i.resolve.is_empty();
    if changes != i.output.is_some() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "give `output` together with `relax`, `auto` or `resolve`; without them the tool only lists",
        ));
    }
    if i.resolve.is_empty() == i.cell_size.is_some() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "give `cell_size` together with `resolve`",
        ));
    }
    if let Some(size) = i.cell_size {
        features::set_small_size(&mut file, &i.resolve, size)?;
    }
    if !i.relax.is_empty() {
        features::set_small(&mut file, &i.relax, true)?;
    }
    if !i.auto.is_empty() {
        features::set_small(&mut file, &i.auto, false)?;
    }
    let listing = features::listing(&file)?;
    let small = listing["small_features"].clone();
    match &i.output {
        Some(output) => write(ctx, &file, output, json!({"small_features": small})),
        None => Ok(json!({
            "format": "koflcraft.small-features",
            "format_version": crate::FORMAT_VERSION,
            "summary": listing["summary"],
            "small_features": small,
        })),
    }
}
