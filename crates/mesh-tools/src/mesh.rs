//! The engine operations as tools. Each takes its typed input (decoded from
//! JSON with unknown fields refused), runs inside the [`Context`] and
//! returns the JSON object the command line has always printed.

use mesh_engine::{
    MeshArtifact, MeshConfig, SCHEMA_VERSION, Written, build_mesh, check_mesh, inspect_domain,
    mesh_report, prepare_export,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;

pub(crate) type Run = Result<Value, Diagnostic>;

pub(crate) fn decode<T: serde::de::DeserializeOwned>(input: Value) -> Result<T, Diagnostic> {
    serde_json::from_value(input).map_err(|e| Diagnostic::new("invalid_arguments", e))
}

pub(crate) fn json_file<T: serde::de::DeserializeOwned>(
    ctx: &Context,
    path: &str,
) -> Result<T, Diagnostic> {
    serde_json::from_slice(&ctx.read(path)?)
        .map_err(|e| Diagnostic::new("invalid_json", e).with_path(path))
}

fn sites(ctx: &Context, n: usize) -> Result<(), Diagnostic> {
    ctx.limit("sites", n, |l| l.max_sites)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ConfigInput {
    pub config: MeshConfig,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct GenerateInput {
    pub config: MeshConfig,
    pub artifact: String,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArtifactInput {
    pub artifact: String,
}

/// `mesh.report`: the full report, or (with a cursor, a page size or a
/// front end with a page limit) a summary and one page of rows (AG-16).
#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ReportInput {
    pub artifact: String,
    /// `next_cursor` of the previous page.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cursor: Option<String>,
    /// Rows per page, at most the front end's limit.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub page_size: Option<usize>,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ExportInput {
    pub artifact: String,
    pub format: String,
    pub output: String,
}

fn artifact(ctx: &Context, path: &str) -> Result<MeshArtifact, Diagnostic> {
    let artifact: MeshArtifact = json_file(ctx, path)?;
    sites(ctx, artifact.config().sites.len())?;
    Ok(artifact)
}

pub(crate) fn inspect(input: Value, _: &Context) -> Run {
    let i: ConfigInput = decode(input)?;
    Ok(json!(inspect_domain(&i.config)?))
}

pub(crate) fn generate(input: Value, ctx: &Context) -> Run {
    let i: GenerateInput = decode(input)?;
    sites(ctx, i.config.sites.len())?;
    let (dir, name) = ctx.target(&i.artifact)?;
    let artifact = build_mesh(i.config)?;
    artifact.write_new(&dir, &name)?;
    Ok(json!({
        "schema_version": SCHEMA_VERSION,
        "artifact": i.artifact,
        "build": artifact.build()
    }))
}

pub(crate) fn check(input: Value, ctx: &Context) -> Run {
    let i: ArtifactInput = decode(input)?;
    Ok(json!(check_mesh(&artifact(ctx, &i.artifact)?)?))
}

pub(crate) fn report(input: Value, ctx: &Context) -> Run {
    let i: ReportInput = decode(input)?;
    let report = json!(mesh_report(&artifact(ctx, &i.artifact)?)?);
    let limit = ctx.limits.as_ref().map(|l| l.max_page_rows);
    if i.cursor.is_none() && i.page_size.is_none() && limit.is_none() {
        return Ok(report);
    }
    let size = match (i.page_size, limit) {
        (Some(0), _) => {
            return Err(Diagnostic::new(
                "invalid_arguments",
                "page_size must be at least 1",
            ));
        }
        (Some(n), Some(max)) if n > max => {
            return Err(Diagnostic::new(
                "limit_exceeded",
                format!("{} pages at most {max} rows, got page_size {n}", ctx.via),
            ));
        }
        (Some(n), _) => n,
        (None, Some(max)) => max,
        (None, None) => DEFAULT_PAGE_ROWS,
    };
    crate::page::report_page(report, i.cursor.as_deref(), size)
}

/// Rows per page when neither the input nor the front end sets one.
pub(crate) const DEFAULT_PAGE_ROWS: usize = 500;

pub(crate) fn export(input: Value, ctx: &Context) -> Run {
    let i: ExportInput = decode(input)?;
    let format = i.format.parse()?;
    let (dir, name) = ctx.target(&i.output)?;
    let a = artifact(ctx, &i.artifact)?;
    // streamed to disk; the digests of what was written, so a journal
    // replay compares content
    let files: Vec<Value> = match prepare_export(&a, format)?.write_new(&dir, &name)? {
        Written::File(digest) => vec![json!({ "path": i.output, "blake3": digest })],
        Written::Bundle(files) => files
            .iter()
            .map(|(n, digest)| json!({ "path": format!("{}/{n}", i.output), "blake3": digest }))
            .collect(),
    };
    Ok(
        json!({ "schema_version": SCHEMA_VERSION, "output": i.output, "format": i.format, "files": files }),
    )
}

/// Limitations of a result (AG-17): what the output does not establish.
pub(crate) fn limitations(id: &str, output: &Value) -> Vec<String> {
    let mut l: Vec<String> = output["limitations"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|v| v.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    let report = &output["report"];
    match id {
        "mesh.build" if output["mesher"]["default"] == "block" => {
            if let Some(why) = output["mesher"]["why"].as_str() {
                l.push(why.to_string());
            }
            if report["algorithm"] == "block_tfi_v1" {
                l.push("transfinite interpolation only: no smoothing or wall orthogonality control (mesher.block kind variational or elliptic adds them)".into());
            } else if report["algorithm"] == "block_variational_v1" {
                l.push("wall nodes on curved walls (airfoil, pipe, far-field arc) stay where TFI put them; only nodes on flat boundary pieces slide".into());
                l.push("the nodes of faces at T-junctions stay where TFI put them".into());
                l.push("the energy trades some cell growth for orthogonality: check max growth in the evidence".into());
                if report["smoothing"]["converged"] == false {
                    l.push("the variational smoother stopped at max_iterations before its energy settled; the grid is valid but may improve with more iterations".into());
                }
            } else {
                l.push("elliptic smoothing holds wall orthogonality and spacing on the interior of wall faces; along block edges that meet a wall it follows the nearest controlled node".into());
                l.push("nodes on symmetry patches slide only when the patch is planar; nodes on every other boundary patch stay fixed".into());
                l.push("the TFI grid is frozen as a fixed point: only the wall controls move nodes, so interior skew from TFI away from walls stays".into());
                let s = &report["smoothing"];
                if s["moved_block_nodes"] == 0
                    && s["moved_face_nodes"] == 0
                    && s["moved_vertex_nodes"] == 0
                {
                    l.push("no node could move: this grid is the TFI grid".into());
                }
            }
            l.push("no OpenFOAM polyMesh in the bundle".into());
            if let Some(d) = report["reference"]["relative_deviation"].as_f64() {
                l.push(format!(
                    "volume differs from the template's analytic shape by {:.3} % (chords between wall nodes)",
                    100.0 * d
                ));
            }
        }
        "mesh.build" if output["mesher"]["default"] == "2d" => {
            // a 2D part: `mesher.why` says why it is one, which is no
            // limitation; the notes of the report carry what to know
            if output["report"].is_null() {
                l.push("no mesh was written: the blocks are those of a mesh that was made with these settings and thrown away; other settings give other blocks".into());
                return l;
            }
            if output["names"]
                .as_array()
                .is_some_and(|names| !names.is_empty())
                && output["patches"]
                    .as_str()
                    .is_some_and(|from| from.contains("proposed"))
            {
                l.push("the names and roles of the boundaries were proposed by the tool and not confirmed".into());
            }
        }
        "mesh.build" if report.get("validity").is_some() => {
            // auto: the sweep fill's own limitations and its volume
            if let Some(a) = report["limitations"].as_array() {
                l.extend(a.iter().filter_map(|v| v.as_str().map(str::to_string)));
            }
            if let (Some(v), Some(s)) = (
                report["validity"]["total_volume"].as_f64(),
                report["scaffold"]["stl_volume"].as_f64(),
            ) {
                l.push(format!(
                    "meshed volume differs from the STL by {:.3} % (the swept sections are polygons of cells_around sides)",
                    100.0 * (v / s - 1.0)
                ));
            }
            l.push("geometry outside the validated elbow and Manifold fixtures is untested".into());
        }
        "mesh.build" => {
            if let Some(why) = output["mesher"]["why"].as_str() {
                l.push(format!("mesher auto meshed the domain polyhedral: {why}"));
            }
            if let (Some(v), Some(s)) =
                (report["volume"].as_f64(), report["source_volume"].as_f64())
            {
                l.push(format!(
                    "fitted volume differs from the STL by {:.3} %",
                    100.0 * (v / s - 1.0)
                ));
            }
            l.push("geometry outside the validated elbow and Manifold fixtures is untested".into());
        }
        _ => {}
    }
    if id == "mesh.generate" || id == "mesh.build" {
        l.push("flow accuracy on this mesh is untested".into());
    }
    l
}
