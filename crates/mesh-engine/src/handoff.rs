//! Files for FoehnCraft (requirements section 16): the single-file VTU of
//! FC-02 with the digests of FC-05 in its field data, and the side-car
//! evidence `koflcraft.mesh-evidence` that names the files of a bundle with
//! their BLAKE3 hash, the summary FoehnCraft must reproduce (FC-06) and the
//! patch roles (FC-04).

use std::io::{self, Write};

use mesh_io::StreamError;
use mesh_io::handoff::{HandoffMesh, HandoffSummary, Patch, write_foehncraft_vtu};
use mesh_io::vtkhdf::write_foehncraft_vtkhdf;
use serde::{Deserialize, Serialize};

use crate::{EngineError, ErrorCode};

pub const EVIDENCE_FORMAT: &str = "koflcraft.mesh-evidence";
/// 1.3 (2026-12-23): `summary.contacts` and the `kind` and `material` of
/// `summary.zones` (MD-07, MD-14), added keys that only a mesh of several
/// zones has.
/// 1.2 (2026-12-04): `summary.tangled_cells` (CORE-09), an added key.
/// 1.1 (2026-11-24): `files` holds BLAKE3 hashes, named by `file_hash`;
/// 1.0 had SHA-256 and no `file_hash`.
pub const EVIDENCE_FORMAT_VERSION: &str = "1.3";

/// The name of the FoehnCraft VTU in a bundle.
pub const FOEHNCRAFT_VTU: &str = "foehncraft.vtu";
/// The name of the blocked VTKHDF hand-off in a bundle.
pub const FOEHNCRAFT_VTKHDF: &str = "foehncraft.vtkhdf";

/// The file a bundle hands to FoehnCraft: the blocked VTKHDF file that
/// FoehnCraft and MurmelCraft read block by block (`docs/foehncraft.md`,
/// "Blocked VTKHDF"; the default), or the ASCII VTU of FC-02.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum HandoffFormat {
    Vtu,
    #[default]
    Vtkhdf,
}

impl HandoffFormat {
    /// The file name in a bundle.
    pub fn file_name(self) -> &'static str {
        match self {
            Self::Vtu => FOEHNCRAFT_VTU,
            Self::Vtkhdf => FOEHNCRAFT_VTKHDF,
        }
    }

    /// Write the hand-off file of a mesh, with `provenance` as its metadata
    /// (field data of the VTU, root attributes of the VTKHDF file).
    pub(crate) fn write(
        self,
        mesh: &HandoffMesh,
        provenance: &[(&str, String)],
        out: &mut dyn Write,
    ) -> io::Result<()> {
        let mut metadata = vec![("koflcraft_version", env!("CARGO_PKG_VERSION").to_string())];
        metadata.extend(provenance.iter().cloned());
        match self {
            Self::Vtu => write_foehncraft_vtu(mesh, &metadata, out),
            Self::Vtkhdf => write_foehncraft_vtkhdf(mesh, &metadata, out),
        }
    }
}
/// The name of the evidence side-car in a bundle.
pub const MESH_EVIDENCE: &str = "mesh-evidence.json";

#[derive(Serialize)]
pub struct MeshEvidence {
    pub format: &'static str,
    pub format_version: &'static str,
    pub koflcraft_version: &'static str,
    pub generator: String,
    pub summary: HandoffSummary,
    pub patches: Vec<Patch>,
    /// The hash of `files`: [`mesh_io::FILE_HASH`] (`blake3`).
    pub file_hash: &'static str,
    /// Every other file of the bundle with its BLAKE3 hash.
    pub files: Vec<(String, String)>,
    pub limitations: Vec<String>,
    /// Blocks of a block-structured mesh: the cell range and i, j, k
    /// counts of each (BS-14), so a structured writer can follow.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub block_structure: Option<serde_json::Value>,
}

pub(crate) fn export_error(error: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::ExportFailed, error)
}

/// A file that could not be streamed: the file system's errors as
/// `io_error`, the writer's as `export_failed`.
pub(crate) fn stream_error(error: StreamError) -> EngineError {
    match error {
        StreamError::Io(e) => EngineError::new(ErrorCode::IoError, e),
        StreamError::Content(e) => export_error(e),
    }
}

/// The evidence of a bundle whose files (other than the evidence itself)
/// are `files`, given with their BLAKE3 hash as the bundle wrote them.
pub(crate) fn evidence(
    mesh: &HandoffMesh,
    generator: &str,
    files: &[(String, String)],
) -> Result<Vec<u8>, EngineError> {
    evidence_with(mesh, generator, files, None)
}

/// [`evidence`] with the block structure of a block-structured mesh.
pub(crate) fn evidence_with(
    mesh: &HandoffMesh,
    generator: &str,
    files: &[(String, String)],
    block_structure: Option<serde_json::Value>,
) -> Result<Vec<u8>, EngineError> {
    let mut limitations = Vec::new();
    let empty = mesh.empty_patches();
    if !empty.is_empty() {
        limitations.push(format!(
            "patches without faces are not in the files: {}",
            empty.join(", ")
        ));
    }
    let unspecified: Vec<_> = mesh
        .patches
        .iter()
        .filter(|p| p.role.foehncraft_type().is_none())
        .map(|p| p.name.as_str())
        .collect();
    if !unspecified.is_empty() {
        limitations.push(format!(
            "no boundary-condition role could be derived for: {}",
            unspecified.join(", ")
        ));
    }
    let summary = mesh.summary();
    // A tangled cell (CORE-09) is refused whatever mesher made it: it is
    // closed and has a positive volume, so nothing downstream would name it.
    if summary.tangled_cells > 0 {
        let cells = mesh.tangled_cells();
        let place = cells
            .first()
            .and_then(|&c| mesh.cell_volumes().get(c).map(|v| v.1))
            .map_or(String::new(), |c| {
                format!(", the first near ({:.6}, {:.6}, {:.6})", c.x, c.y, c.z)
            });
        return Err(EngineError::new(
            ErrorCode::ValidationFailed,
            format!(
                "{} of {} cells are tangled (two faces of a cell pass through each other){place}; no mesh is written",
                cells.len(),
                summary.cells
            ),
        ));
    }
    let inverted = summary.inverted_faces;
    if inverted > 0 {
        limitations.push(format!(
            "{inverted} interior faces have S·d ≤ 0; FoehnCraft reports such a mesh as invalid"
        ));
    }
    limitations.push("flow accuracy on this mesh is untested".to_string());
    let evidence = MeshEvidence {
        format: EVIDENCE_FORMAT,
        format_version: EVIDENCE_FORMAT_VERSION,
        koflcraft_version: env!("CARGO_PKG_VERSION"),
        generator: generator.to_string(),
        summary,
        patches: mesh.patches.clone(),
        file_hash: mesh_io::FILE_HASH,
        files: files.to_vec(),
        limitations,
        block_structure,
    };
    serde_json::to_vec_pretty(&evidence)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_core::geometry::Vec3;
    use mesh_io::handoff::{CellFaces, patches_from_names};

    /// A bar with the arrowhead section (0,0), (1,0), (d,d), (0,1) in x
    /// and z, and the cell around its outer corner. The hand-off merges
    /// the two faces they share into one bent face, fanned from
    /// (1/3, 1/2, 1/3): beyond the notch for d = 0.3 (the fan passes
    /// through the notch faces), inside the bar for d = 0.4.
    fn arrowhead_bar(d: f64) -> HandoffMesh {
        let bar = [(0., 0.), (1., 0.), (d, d), (0., 1.)];
        let around = [(-0.5, -0.5), (1., -0.5), (-0.5, 1.)];
        let mut points: Vec<Vec3> = Vec::new();
        for y in [0., 1.] {
            points.extend(bar.iter().map(|&(x, z)| Vec3::new(x, y, z)));
        }
        for y in [0., 1.] {
            points.extend(around.iter().map(|&(x, z)| Vec3::new(x, y, z)));
        }
        let inner = vec![
            vec![0, 1, 2, 3],
            vec![7, 6, 5, 4],
            vec![1, 5, 6, 2],
            vec![2, 6, 7, 3],
            vec![0, 4, 5, 1],
            vec![3, 7, 4, 0],
        ];
        let outer = vec![
            vec![8, 9, 1, 0, 3, 10],
            vec![13, 7, 4, 5, 12, 11],
            vec![8, 11, 12, 9],
            vec![9, 12, 5, 1],
            vec![10, 3, 7, 13],
            vec![8, 10, 13, 11],
            vec![1, 5, 4, 0],
            vec![0, 4, 7, 3],
        ];
        let boundary: Vec<(Vec<usize>, usize)> = inner[..4]
            .iter()
            .chain(&outer[..6])
            .map(|ring| (ring.clone(), 0))
            .collect();
        let cells = [inner, outer]
            .into_iter()
            .map(|faces| CellFaces { faces, zone: 0 })
            .collect();
        HandoffMesh::from_cells(
            points,
            cells,
            vec!["fluid".into()],
            &boundary,
            patches_from_names(&["walls"]),
        )
        .unwrap()
    }

    /// Keep rule (SW-18). Invariant (CORE-09): a mesh with a tangled cell
    /// gets no evidence, whatever mesher made it, so its bundle is not
    /// kept; the error counts the cells and names a place. The same two
    /// cells with a notch the fan stays clear of get evidence 1.2 with
    /// `summary.tangled_cells` 0. Breaks if a tangled cell becomes a note
    /// under `limitations`: such a cell is closed and has a positive
    /// volume, so no reader would refuse the file.
    #[test]
    fn a_mesh_with_a_tangled_cell_gets_no_evidence() {
        let error = evidence(&arrowhead_bar(0.3), "test", &[]).unwrap_err();
        assert_eq!(error.code, ErrorCode::ValidationFailed);
        assert!(
            error.message.starts_with("1 of 2 cells are tangled")
                && error.message.contains("the first near ("),
            "{}",
            error.message
        );
        let sound = evidence(&arrowhead_bar(0.4), "test", &[]).unwrap();
        let sound: serde_json::Value = serde_json::from_slice(&sound).unwrap();
        assert_eq!(sound["format_version"], "1.2");
        assert_eq!(sound["summary"]["tangled_cells"], 0);
        assert_eq!(sound["summary"]["cells"], 2);
    }
}
