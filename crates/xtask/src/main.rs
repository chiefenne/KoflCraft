//! Repository tasks (SW-19): `cargo xtask layering` and
//! `cargo xtask status [--check]` (AG-17, see `status.rs`) and
//! `cargo xtask ladder` (the regression ladder, see `ladder.rs`).
//!
//! `layering` reads the `[dependencies]` of every crate under `crates/`
//! and checks the layers of section 6 of `docs/requirements.md`: a crate
//! depends only on crates of a lower layer (with the exceptions listed in
//! `ALLOWED`), and the front ends reach the engine only through
//! `mesh-tools`, in their manifests and in their source.

mod ladder;
mod status;

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

/// The layer of each workspace crate, lowest first.
const LAYERS: &[(&str, u8)] = &[
    ("mesh-core", 0),
    // shared with MurmelCraft (FE-13): no workspace dependency but the
    // optional mesh-step (feature `step`) and mesh-query (see ALLOWED)
    ("mesh-features", 0),
    // shared with FoehnCraft and MurmelCraft: no dependencies at all
    ("mesh-query", 0),
    // shared with FoehnCraft: the rules of wall layers, no dependencies
    ("mesh-layers", 0),
    ("mesh-step", 0),
    // shared with MurmelCraft (FS-01): the flow space of a CAD part, on
    // mesh-step alone (see ALLOWED)
    ("mesh-flow", 0),
    // shared with MurmelCraft (pinned by a commit): porous structures as
    // solid fields (PS-53); serde and toml only, no workspace dependency
    ("mesh-porous", 0),
    // shared with FoehnCraft (pinned by a tag): no dependencies at all
    ("block-smoother", 0),
    // shared with FoehnCraft: the cut of a background mesh and the layers
    // under it, on block-smoother, mesh-layers and mesh-query
    ("mesh-cut", 1),
    ("mesh-geometry", 1),
    ("mesh-quality", 1),
    ("mesh-algorithms", 2),
    // shared with MurmelCraft (SW-21): the block file, check and edits on
    // mesh-core and mesh-algorithms alone (see ALLOWED)
    ("mesh-blocking", 2),
    // the cubes cut at the top of the layers (ALG-08); apart from
    // mesh-algorithms so that mesh-cut stays out of what MurmelCraft pins
    ("mesh-hexcut", 2),
    ("mesh-io", 2),
    ("mesh-engine", 3),
    ("mesh-tools", 4),
    ("mesh-cli", 5),
    ("mesh-mcp", 5),
    // repository tooling: may use any crate, nothing may use it
    ("mesh-acceptance", 9),
    ("xtask", 9),
];

/// Same-layer dependencies that are allowed, with the reason.
const ALLOWED: &[(&str, &str, &str)] = &[
    (
        "mesh-hexcut",
        "mesh-algorithms",
        "the cubes take their sizes from the size field, curvature and gap rules of the other meshers",
    ),
    (
        "mesh-features",
        "mesh-query",
        "the surface checks ask the queries all three programs share (inside, crossing, distance)",
    ),
    (
        "mesh-features",
        "mesh-step",
        "optional feature `step`: STEP problems as heal items in the one heal report (maintainer card 2026-12-11)",
    ),
    (
        "mesh-porous",
        "mesh-query",
        "a housing is asked for distance, side and sight lines with the queries all three programs share",
    ),
    (
        "mesh-flow",
        "mesh-step",
        "the flow space is found on the faces and edges the STEP reader gives (FS-01)",
    ),
    (
        "mesh-quality",
        "mesh-geometry",
        "validation checks meshes against the convex surface they fill",
    ),
    (
        "mesh-blocking",
        "mesh-algorithms",
        "the check, the templates and the edits of a block topology build its grid with the block algorithms",
    ),
    (
        "mesh-io",
        "mesh-algorithms",
        "the writers read the sweep, channel and duct meshes the algorithms build",
    ),
    (
        "mesh-cli",
        "mesh-mcp",
        "`kofl mcp` starts the MCP server, which itself goes through mesh-tools",
    ),
];

/// Crates MurmelCraft pins, each with every crate it reaches through
/// `[dependencies]`, of this workspace or not (SW-21). MurmelCraft's
/// workspace takes one version of each, so a crate that joins is added here
/// on purpose: an exact pin of the engine (`toml`, `sha2`) or the file
/// access of `mesh-io` would keep the shared crate out of it.
const SHARED: &[(&str, &[&str])] = &[(
    "mesh-blocking",
    &[
        "block-smoother",
        "mesh-algorithms",
        "mesh-core",
        "mesh-geometry",
        // through mesh-algorithms: the heights of a layer stack, no
        // dependencies of its own
        "mesh-layers",
        "mesh-query",
        "mesh-step",
        "serde",
        "serde_json",
        "step-io",
    ],
)];

/// Front ends: they may not name the engine or anything below it.
const FRONT_ENDS: &[&str] = &["mesh-cli", "mesh-mcp"];
const BELOW_TOOLS: &[&str] = &[
    "mesh-core",
    "mesh-query",
    "mesh-layers",
    "mesh-cut",
    "mesh-flow",
    "mesh-porous",
    "mesh-geometry",
    "mesh-quality",
    "mesh-algorithms",
    "mesh-blocking",
    "mesh-io",
    "mesh-engine",
];

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        ["layering"] => {
            let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
            match layering(&root) {
                Ok(report) => {
                    println!("{report}");
                    ExitCode::SUCCESS
                }
                Err(errors) => {
                    for e in errors {
                        eprintln!("layering: {e}");
                    }
                    ExitCode::FAILURE
                }
            }
        }
        ["status"] | ["status", "--check"] => {
            let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
            let check = args.len() == 2;
            let page = match status::render(&root) {
                Ok(p) => p,
                Err(errors) => {
                    for e in errors {
                        eprintln!("status: {e}");
                    }
                    return ExitCode::FAILURE;
                }
            };
            let path = root.join("docs/status.md");
            if check {
                if std::fs::read_to_string(&path).ok().as_deref() != Some(page.as_str()) {
                    eprintln!("status: docs/status.md is out of date: run `cargo xtask status`");
                    return ExitCode::FAILURE;
                }
                println!("status: docs/status.md is up to date");
            } else if let Err(e) = std::fs::write(&path, page) {
                eprintln!("status: cannot write docs/status.md: {e}");
                return ExitCode::FAILURE;
            } else {
                println!("status: wrote docs/status.md");
            }
            ExitCode::SUCCESS
        }
        ["ladder", ..] => {
            let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
            let mut opts = ladder::Options {
                set: "pr".into(),
                kofl: root.join("target/release/kofl"),
                work: root.join("target/ladder"),
                only: Vec::new(),
            };
            let mut rest = args[1..].iter();
            while let Some(a) = rest.next() {
                let mut value = || rest.next().cloned().unwrap_or_default();
                match a.as_str() {
                    "--set" => opts.set = value(),
                    "--kofl" => opts.kofl = PathBuf::from(value()),
                    "--work" => opts.work = PathBuf::from(value()),
                    name => opts.only.push(name.to_string()),
                }
            }
            match ladder::run(&root, &opts) {
                Ok(true) => ExitCode::SUCCESS,
                Ok(false) => ExitCode::FAILURE,
                Err(e) => {
                    eprintln!("{e}");
                    ExitCode::FAILURE
                }
            }
        }
        _ => {
            eprintln!(
                "Usage: cargo xtask layering | cargo xtask status [--check] | cargo xtask ladder [--set pr|full] [--kofl PATH] [--work DIR] [CASE ...]"
            );
            ExitCode::FAILURE
        }
    }
}

/// The names in the `[dependencies]` table of a manifest (not dev or build
/// dependencies, which do not ship).
fn dependencies(manifest: &str) -> Vec<String> {
    let mut deps = Vec::new();
    let mut inside = false;
    for line in manifest.lines() {
        let line = line.trim();
        if line.starts_with('[') {
            inside = line == "[dependencies]";
            continue;
        }
        if !inside || line.is_empty() || line.starts_with('#') {
            continue;
        }
        let key = line
            .split(['=', '.'])
            .next()
            .unwrap_or("")
            .trim()
            .trim_matches('"');
        if !key.is_empty() {
            deps.push(key.to_string());
        }
    }
    deps
}

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            rust_files(&path, out);
        } else if path.extension().is_some_and(|e| e == "rs") {
            out.push(path);
        }
    }
}

/// Every crate `name` reaches through `[dependencies]`, its own and those
/// of the workspace crates on the way.
fn reached(root: &Path, name: &str) -> BTreeSet<String> {
    let mut seen = BTreeSet::new();
    let mut open = vec![name.to_string()];
    while let Some(next) = open.pop() {
        // an external crate has no manifest here: it is a leaf
        let manifest = std::fs::read_to_string(root.join("crates").join(&next).join("Cargo.toml"))
            .unwrap_or_default();
        for dep in dependencies(&manifest) {
            if seen.insert(dep.clone()) {
                open.push(dep);
            }
        }
    }
    seen
}

fn layering(root: &Path) -> Result<String, Vec<String>> {
    let layer: BTreeMap<&str, u8> = LAYERS.iter().copied().collect();
    let mut errors = Vec::new();
    let mut edges = 0;
    let mut crates: Vec<PathBuf> = std::fs::read_dir(root.join("crates"))
        .map_err(|e| vec![format!("cannot read crates/: {e}")])?
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.join("Cargo.toml").is_file())
        .collect();
    crates.sort();
    for dir in &crates {
        let name = dir
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        let Some(&own) = layer.get(name.as_str()) else {
            errors.push(format!(
                "crate {name} has no layer: add it to LAYERS in crates/xtask and to section 6 of docs/requirements.md"
            ));
            continue;
        };
        let manifest = std::fs::read_to_string(dir.join("Cargo.toml")).unwrap_or_default();
        for dep in dependencies(&manifest) {
            let Some(&theirs) = layer.get(dep.as_str()) else {
                continue; // an external crate
            };
            edges += 1;
            let allowed = ALLOWED.iter().any(|(a, b, _)| *a == name && *b == dep);
            if theirs >= own && !allowed {
                errors.push(format!(
                    "{name} (L{own}) depends on {dep} (L{theirs}); a crate may depend only on lower layers"
                ));
            }
            if FRONT_ENDS.contains(&name.as_str()) && BELOW_TOOLS.contains(&dep.as_str()) {
                errors.push(format!(
                    "front end {name} depends on {dep}; front ends reach the engine only through mesh-tools"
                ));
            }
        }
        if FRONT_ENDS.contains(&name.as_str()) {
            let mut files = Vec::new();
            rust_files(&dir.join("src"), &mut files);
            files.sort();
            for file in files {
                let text = std::fs::read_to_string(&file).unwrap_or_default();
                for below in BELOW_TOOLS {
                    let path = format!("{}::", below.replace('-', "_"));
                    if text.contains(&path) {
                        errors.push(format!(
                            "{} names {path}; front ends reach the engine only through mesh-tools",
                            file.strip_prefix(root).unwrap_or(&file).display()
                        ));
                    }
                }
            }
        }
    }
    for (name, listed) in SHARED {
        let reached = reached(root, name);
        for dep in &reached {
            if !listed.contains(&dep.as_str()) {
                errors.push(format!(
                    "shared crate {name} reaches {dep}, which SHARED in crates/xtask does not list; MurmelCraft pins {name}, so add {dep} there only on purpose (SW-21)"
                ));
            }
        }
        for dep in *listed {
            if !reached.contains(*dep) {
                errors.push(format!(
                    "shared crate {name} no longer reaches {dep}; take it off SHARED in crates/xtask"
                ));
            }
        }
    }
    if errors.is_empty() {
        Ok(format!(
            "layering: {} crates, {edges} workspace dependencies, all downward; front ends use mesh-tools only; {} shared crate reaches only what is listed",
            crates.len(),
            SHARED.len()
        ))
    } else {
        Err(errors)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: only `[dependencies]` count, so a dev-dependency on the
    /// engine (tests compare against it) is not a layering error, and both
    /// `name.workspace = true` and `name = {…}` forms are read. A parser
    /// that read every table, or only one form, breaks it.
    #[test]
    fn reads_only_the_dependencies_table() {
        let manifest = "[package]\nname = \"x\"\n\n[dependencies]\nmesh-tools.workspace = true\nserde = { version = \"1\" }\n\n[dev-dependencies]\nmesh-engine.workspace = true\n";
        assert_eq!(dependencies(manifest), ["mesh-tools", "serde"]);
    }

    /// Invariant (AG-17): docs/status.md is what docs/features.toml
    /// generates, and every test a feature names exists as a `#[test]`, so
    /// a grade never cites a renamed or deleted test. Editing the features
    /// without regenerating, or renaming a cited test, breaks it.
    #[test]
    fn status_page_is_generated_and_tests_exist() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let page = match status::render(&root) {
            Ok(p) => p,
            Err(e) => panic!("{e:#?}"),
        };
        let file = std::fs::read_to_string(root.join("docs/status.md")).unwrap_or_default();
        assert!(
            file == page,
            "docs/status.md is out of date: run `cargo xtask status`"
        );
    }

    /// Invariant (SW-21): what MurmelCraft pins stays free of the engine's
    /// exact version pins and of file access, whatever SHARED lists, and
    /// the walk goes down through the workspace crates (`step-io` comes in
    /// two crates below `mesh-blocking`). Adding `toml`, `sha2` or
    /// `mesh-io` to the shared crate together with its SHARED entry, or a
    /// walk that stops at the crate's own manifest, breaks it; the layering
    /// test only compares the walk with the list.
    #[test]
    fn a_shared_crate_stays_free_of_the_engines_pins() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        for (name, _) in SHARED {
            let reached = reached(&root, name);
            assert!(reached.contains("step-io"), "{name}: {reached:?}");
            for kept_out in ["toml", "sha2", "cap-std", "mesh-io", "mesh-engine"] {
                assert!(!reached.contains(kept_out), "{name} reaches {kept_out}");
            }
        }
    }

    /// Invariant: the workspace as committed passes, so CI catches the
    /// first upward or front-end dependency.
    #[test]
    fn the_workspace_is_layered() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        if let Err(e) = layering(&root) {
            panic!("{e:#?}");
        }
    }
}
