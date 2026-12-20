//! `mesh.connect`: the meshes of a machine's parts joined into one.

use mesh_engine::connect::{ConnectSettings, InterfaceSettings, PartSettings, generate};
use mesh_engine::{EngineError, ErrorCode};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::context::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConnectInput {
    parts: Vec<PartSettings>,
    #[serde(default)]
    interfaces: Vec<InterfaceSettings>,
    output: String,
}

pub(crate) fn connect(input: Value, ctx: &Context) -> Run {
    let i: ConnectInput = decode(input)?;
    let settings = ConnectSettings {
        parts: i.parts,
        interfaces: i.interfaces,
    };
    let (dir, name) = ctx.target(&i.output)?;
    let read = |path: &str| -> Result<Vec<u8>, EngineError> {
        ctx.read(path).map_err(|d| EngineError {
            code: ErrorCode::IoError,
            message: format!("{path}: {}", d.message),
        })
    };
    let report = generate(&settings, &read, &dir, &name)
        .map_err(|e| Diagnostic::from(e).with_path(&i.output))?;
    Ok(json!({
        "format": "koflcraft.connect-result",
        "format_version": crate::FORMAT_VERSION,
        "output": i.output,
        "files": ["foehncraft.vtkhdf", "report.json", "foehncraft-tables.toml", "mesh-evidence.json"],
        "report": report,
    }))
}
