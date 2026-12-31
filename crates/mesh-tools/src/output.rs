//! The output directory of `mesh.build`: refused before the work begins
//! when it is there already, or replaced by the finished mesh with
//! `overwrite`. Until then the old mesh stays as it is, so a build that
//! fails or is stopped costs nothing, and a build may read the settings
//! of the mesh it replaces.

use std::ffi::{OsStr, OsString};

use mesh_engine::MeshDirectory;
use serde_json::Value;

use crate::Context;
use crate::build::BuildInput;
use crate::diag::Diagnostic;
use crate::mesh::Run;

/// The files `kofl mesh` writes into its output, meshes and plans. Any
/// other file there is somebody else's, and the directory is not replaced.
const OWN_FILES: &[&str] = &[
    "blocks.json",
    "blocks.svg",
    "foehncraft.report.toml",
    "foehncraft.vtkhdf",
    "foehncraft.vtu",
    "healed.vtkhdf",
    "mesh-evidence.json",
    "mesh.msh",
    "mesh.svg",
    "mesh.vtm",
    "plan.json",
    "plan.svg",
    "plan.vtu",
    "proposal.json",
    "report.json",
    "section.json",
    "section.svg",
    "settings.json",
    "volume.vtu",
];

/// Files that only `kofl mesh` writes: one of them shows whose directory
/// it is. A folder that holds a `settings.json` alone may be a person's.
const MARKS: &[&str] = &["mesh-evidence.json", "plan.json", "blocks.svg"];

/// A directory to replace.
pub(crate) struct Replace {
    dir: MeshDirectory,
    name: OsString,
    /// Its files, all of them written by `kofl mesh`.
    files: Vec<OsString>,
}

fn exists(output: &str, message: String) -> Diagnostic {
    Diagnostic::new("output_exists", message).with_path(output)
}

/// The patch files of the ParaView set carry the names of the patches, so
/// they are known by the evidence beside them.
fn own_file(name: &OsStr, patches: &[String]) -> bool {
    name.to_str().is_some_and(|n| {
        OWN_FILES.contains(&n)
            || n.strip_suffix(".vtu")
                .is_some_and(|stem| patches.iter().any(|p| p == stem))
    })
}

/// The names of the patches in the evidence of a mesh, and the walls.
fn patches_of(dir: &MeshDirectory, name: &OsStr, ctx: &Context, output: &str) -> Vec<String> {
    let mut names: Vec<String> = ["walls", "inlet", "outlet"].map(String::from).to_vec();
    let path = format!("{}/mesh-evidence.json", output.trim_end_matches('/'));
    if dir.holds(name).unwrap_or(false)
        && let Ok(bytes) = ctx.read(&path)
        && let Ok(evidence) = serde_json::from_slice::<Value>(&bytes)
        && let Some(rows) = evidence["summary"]["patches"].as_array()
    {
        names.extend(
            rows.iter()
                .filter_map(|r| r["name"].as_str().map(String::from)),
        );
    }
    names
}

/// What to do about the output of a build: nothing when it is new
/// (`None`), replace it, or refuse the build.
pub(crate) fn plan(i: &BuildInput, ctx: &Context) -> Result<Option<Replace>, Diagnostic> {
    let asked = i.overwrite == Some(true);
    if asked && ctx.write_roots.is_some() {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "overwrite is for the command line, where a person types it: give a new output name",
        ));
    }
    let (dir, name) = ctx.target(&i.output)?;
    let out = i.output.trim_end_matches('/');
    if !dir
        .holds(&name)
        .map_err(|e| Diagnostic::io(e).with_path(out))?
    {
        return Ok(None);
    }
    if !asked {
        let d = exists(
            out,
            format!("the output folder {out} exists already, so nothing was meshed"),
        );
        return Err(if ctx.write_roots.is_some() {
            d
        } else {
            d.with_fix("Choose another name, or add --overwrite to replace the old mesh.")
        });
    }
    let (other, files) = dir.list(&name).map_err(|e| {
        if e.kind() == std::io::ErrorKind::NotADirectory {
            exists(
                out,
                format!("{out} is not a folder, so --overwrite does not replace it"),
            )
        } else {
            Diagnostic::io(e).with_path(out)
        }
    })?;
    if !files.is_empty()
        && !files
            .iter()
            .any(|f| f.to_str().is_some_and(|n| MARKS.contains(&n)))
    {
        return Err(exists(
            out,
            format!(
                "the folder {out} was not made by kofl mesh (it holds no mesh-evidence.json), so --overwrite does not replace it and nothing was meshed"
            ),
        ));
    }
    // the part is read from the folder: replacing it would take the part away
    let inside = |file: &str| {
        let folder = ctx.resolve(out).canonicalize();
        let file = ctx.resolve(file).canonicalize();
        matches!((folder, file), (Ok(d), Ok(f)) if f.starts_with(&d))
    };
    if let Some(file) = std::iter::once(&i.geometry)
        .chain(&i.patches)
        .find(|f| inside(f))
    {
        return Err(exists(
            out,
            format!(
                "{file} lies in the output folder {out}, so --overwrite would remove it; nothing was meshed"
            ),
        ));
    }
    let patches = patches_of(&dir, &name, ctx, out);
    let foreign: Vec<String> = (other.iter())
        .chain(files.iter().filter(|f| !own_file(f, &patches)))
        .map(|f| f.to_string_lossy().into_owned())
        .collect();
    if !foreign.is_empty() {
        let shown = foreign.iter().take(3).cloned().collect::<Vec<_>>();
        let more = match foreign.len() - shown.len() {
            0 => String::new(),
            n => format!(" and {n} more"),
        };
        return Err(exists(
            out,
            format!(
                "the output folder {out} holds files that kofl mesh did not write ({}{more}), so --overwrite does not replace it and nothing was meshed",
                shown.join(", ")
            ),
        )
        .with_fix("Move these files out of the folder, or choose another name."));
    }
    Ok(Some(Replace { dir, name, files }))
}

/// `value` with `from` replaced by `to` in every string.
fn renamed(value: &mut Value, from: &str, to: &str) {
    match value {
        Value::String(s) if s.contains(from) => *s = s.replace(from, to),
        Value::Array(a) => a.iter_mut().for_each(|v| renamed(v, from, to)),
        Value::Object(o) => o.values_mut().for_each(|v| renamed(v, from, to)),
        _ => {}
    }
}

impl Replace {
    /// Build beside the old directory, then put the new one in its place.
    pub(crate) fn run(
        self,
        i: BuildInput,
        ctx: &Context,
        build: fn(BuildInput, &Context) -> Run,
    ) -> Run {
        let out = i.output.trim_end_matches('/').to_string();
        // the last part of the path alone is renamed: `a/mesh`, `mesh/`
        let plain = self.name.to_string_lossy().into_owned();
        let work = format!(".{plain}.new-{}", std::process::id());
        let head = out.strip_suffix(&plain).unwrap_or_default().to_string();
        let failed_report = |name: &str| OsString::from(format!("{name}.report.toml"));
        let result = build(
            BuildInput {
                output: format!("{head}{work}"),
                overwrite: None,
                ..i
            },
            ctx,
        );
        let mut result = match result {
            Ok(r) => r,
            Err(mut d) => {
                d.message = d.message.replace(&work, &plain);
                d.path = d.path.map(|p| p.replace(&work, &plain));
                if let Some(report) = &mut d.report {
                    renamed(report, &work, &plain);
                }
                // the report of a failed run lies beside its output
                let report = failed_report(&work);
                if self.dir.holds(&report).unwrap_or(false) {
                    let _ = self.dir.rename(&report, &failed_report(&plain));
                }
                return Err(d);
            }
        };
        renamed(&mut result, &work, &plain);
        let left = self
            .dir
            .replace_directory(OsStr::new(&work), &self.name, &self.files)
            .map_err(|e| {
                let mut d = Diagnostic::io(e).with_path(&out);
                d.message = format!(
                    "the new mesh is finished but could not take the place of {out} ({}); it is in {head}{work}",
                    d.message
                );
                d
            })?;
        if let Some(left) = left {
            result["overwrite_note"] = Value::String(format!(
                "The old mesh could not be removed completely; the rest is in {head}{}.",
                left.to_string_lossy()
            ));
        }
        Ok(result)
    }
}
