use std::ffi::OsStr;
use std::fmt::Write;
use std::time::Instant;

use mesh_algorithms::voronoi::validate_sites;
use mesh_core::geometry::{AxisAlignedBox, BoxSide, Vec3};
use mesh_core::mesh::{FaceAdjacency, Mesh};
use mesh_quality::{MeshMetrics, validate_mesh};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::{EngineError, ErrorCode, GeneratedMesh, GenerationError, MeshDirectory, generate_mesh};

pub const SCHEMA_VERSION: u32 = 1;
pub const ALGORITHM: &str = "cpu_box_clipped_voronoi_v2";

pub(crate) type Point = [f64; 3];

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BoxBounds {
    pub min: Point,
    pub max: Point,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeshConfig {
    pub schema_version: u32,
    pub domain: BoxBounds,
    pub sites: Vec<Point>,
    pub fixture_id: Option<String>,
    pub seed: Option<u64>,
}

impl MeshConfig {
    fn input(&self) -> Result<(AxisAlignedBox, Vec<Vec3>), EngineError> {
        require_schema(self.schema_version)?;
        let domain = AxisAlignedBox::new(vector(self.domain.min), vector(self.domain.max))
            .ok_or_else(|| {
                EngineError::new(
                    ErrorCode::InvalidDomain,
                    "box bounds must be finite and increasing",
                )
            })?;
        let sites = self.sites.iter().copied().map(vector).collect();
        Ok((domain, sites))
    }

    pub(crate) fn checked_domain(&self) -> Result<AxisAlignedBox, EngineError> {
        let (domain, sites) = self.input()?;
        validate_sites(domain, &sites)
            .map_err(|error| EngineError::new(ErrorCode::InvalidSites, error))?;
        Ok(domain)
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BuildEvidence {
    pub algorithm: String,
    pub engine_version: String,
    pub operating_system: String,
    pub architecture: String,
    pub debug_assertions: bool,
    pub elapsed_micros: u64,
    pub input_digest: String,
    pub config_digest: String,
    pub topology_digest: String,
    pub mesh_digest: String,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeshArtifact {
    schema_version: u32,
    config: MeshConfig,
    build: BuildEvidence,
    mesh: PackedMesh,
}

impl MeshArtifact {
    pub fn schema_version(&self) -> u32 {
        self.schema_version
    }

    pub fn config(&self) -> &MeshConfig {
        &self.config
    }

    pub fn build(&self) -> &BuildEvidence {
        &self.build
    }

    pub fn write_new(&self, dir: &MeshDirectory, name: &OsStr) -> Result<(), EngineError> {
        let mut data = serde_json::to_vec_pretty(self)
            .map_err(|error| EngineError::new(ErrorCode::SerializationFailed, error))?;
        data.push(b'\n');
        dir.write_new(name, &data)
            .map_err(|error| EngineError::new(ErrorCode::IoError, error))
    }

    pub(crate) fn verified_mesh(&self) -> Result<(Mesh, MeshMetrics), EngineError> {
        let (domain, mesh) = self.verified_connectivity()?;
        let metrics = validate_mesh(domain, &mesh)
            .map_err(|error| EngineError::new(ErrorCode::ValidationFailed, error))?;
        Ok((mesh, metrics))
    }

    pub(crate) fn verified_connectivity(&self) -> Result<(AxisAlignedBox, Mesh), EngineError> {
        if self.schema_version != SCHEMA_VERSION {
            return Err(EngineError::new(
                ErrorCode::UnsupportedSchema,
                "artifact version does not match its domain",
            ));
        }
        if self.build.input_digest != input_digest(&self.config)?
            || self.build.config_digest != digest(&self.config)?
            || self.build.topology_digest != digest(&self.mesh.topology)?
            || self.build.mesh_digest != digest(&self.mesh)?
        {
            return Err(EngineError::new(
                ErrorCode::DigestMismatch,
                "artifact digests do not match its config or mesh",
            ));
        }
        let domain = self.config.checked_domain()?;
        let mesh = self.mesh.to_mesh()?;
        if mesh.cell_count() != self.config.sites.len() {
            return Err(EngineError::new(
                ErrorCode::InvalidConnectivity,
                "cell count differs from the configured site count",
            ));
        }
        Ok((domain, mesh))
    }
}

/// Build a versioned artifact with a certified mesh and reproducibility evidence.
pub fn build_mesh(config: MeshConfig) -> Result<MeshArtifact, EngineError> {
    let (domain, sites) = config.input()?;
    let started = Instant::now();
    let generated = generate_mesh(domain, &sites).map_err(generation_error)?;
    pack_artifact(config, &generated, started)
}

pub(crate) fn generation_error(error: GenerationError) -> EngineError {
    let code = match error {
        GenerationError::Clip(
            mesh_algorithms::voronoi::VoronoiError::NoSites
            | mesh_algorithms::voronoi::VoronoiError::SiteOutside { .. }
            | mesh_algorithms::voronoi::VoronoiError::SitesTooClose { .. }
            | mesh_algorithms::voronoi::VoronoiError::ThinDomain,
        ) => ErrorCode::InvalidSites,
        GenerationError::Validation(_) => ErrorCode::ValidationFailed,
        _ => ErrorCode::GenerationFailed,
    };
    EngineError::new(code, error)
}

fn pack_artifact(
    config: MeshConfig,
    generated: &GeneratedMesh,
    started: Instant,
) -> Result<MeshArtifact, EngineError> {
    let elapsed_micros = u64::try_from(started.elapsed().as_micros()).unwrap_or(u64::MAX);
    let mesh = PackedMesh::from(generated.mesh());
    let build = BuildEvidence {
        algorithm: ALGORITHM.to_owned(),
        engine_version: env!("CARGO_PKG_VERSION").to_owned(),
        operating_system: std::env::consts::OS.to_owned(),
        architecture: std::env::consts::ARCH.to_owned(),
        debug_assertions: cfg!(debug_assertions),
        elapsed_micros,
        input_digest: input_digest(&config)?,
        config_digest: digest(&config)?,
        topology_digest: digest(&mesh.topology)?,
        mesh_digest: digest(&mesh)?,
    };
    Ok(MeshArtifact {
        schema_version: SCHEMA_VERSION,
        config,
        build,
        mesh,
    })
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PackedMesh {
    vertices: Vec<Point>,
    topology: PackedTopology,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PackedTopology {
    face_offsets: Vec<usize>,
    face_vertices: Vec<usize>,
    adjacency: Vec<PackedFace>,
    cell_count: usize,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum PackedFace {
    Interior { owner: usize, neighbour: usize },
    Boundary { owner: usize, patch: String },
}

impl From<&Mesh> for PackedMesh {
    fn from(mesh: &Mesh) -> Self {
        let mut topology = PackedTopology {
            face_offsets: vec![0],
            face_vertices: Vec::new(),
            adjacency: Vec::with_capacity(mesh.face_count()),
            cell_count: mesh.cell_count(),
        };
        for face in 0..mesh.face_count() {
            topology
                .face_vertices
                .extend(mesh.face_vertices(face).unwrap());
            topology.face_offsets.push(topology.face_vertices.len());
            topology
                .adjacency
                .push(match mesh.face_adjacency(face).unwrap() {
                    FaceAdjacency::Interior { owner, neighbour } => {
                        PackedFace::Interior { owner, neighbour }
                    }
                    FaceAdjacency::Boundary { owner, patch } => PackedFace::Boundary {
                        owner,
                        patch: patch.name().to_owned(),
                    },
                });
        }
        Self {
            vertices: mesh.vertices().iter().copied().map(point).collect(),
            topology,
        }
    }
}

impl PackedMesh {
    fn to_mesh(&self) -> Result<Mesh, EngineError> {
        let mut adjacency = Vec::with_capacity(self.topology.adjacency.len());
        for face in &self.topology.adjacency {
            adjacency.push(match face {
                PackedFace::Interior { owner, neighbour } => FaceAdjacency::Interior {
                    owner: *owner,
                    neighbour: *neighbour,
                },
                PackedFace::Boundary { owner, patch } => {
                    let side = BoxSide::ALL
                        .into_iter()
                        .find(|side| side.name() == patch)
                        .ok_or_else(|| {
                            EngineError::new(
                                ErrorCode::InvalidConnectivity,
                                format_args!("unknown boundary patch {patch}"),
                            )
                        })?;
                    FaceAdjacency::Boundary {
                        owner: *owner,
                        patch: side,
                    }
                }
            });
        }
        Mesh::from_faces(
            self.vertices.iter().copied().map(vector).collect(),
            self.topology.face_offsets.clone(),
            self.topology.face_vertices.clone(),
            adjacency,
            self.topology.cell_count,
        )
        .map_err(|error| EngineError::new(ErrorCode::InvalidConnectivity, error))
    }
}

pub(crate) fn require_schema(version: u32) -> Result<(), EngineError> {
    if version != SCHEMA_VERSION {
        return Err(EngineError::new(
            ErrorCode::UnsupportedSchema,
            format_args!("schema version {version} is unsupported"),
        ));
    }
    Ok(())
}

pub(crate) fn point(value: Vec3) -> Point {
    [value.x, value.y, value.z]
}

pub(crate) fn vector([x, y, z]: Point) -> Vec3 {
    Vec3::new(x, y, z)
}

fn input_digest(config: &MeshConfig) -> Result<String, EngineError> {
    digest(&(config.domain, &config.sites))
}

pub(crate) fn digest(value: &impl Serialize) -> Result<String, EngineError> {
    let json = serde_json::to_vec(value)
        .map_err(|error| EngineError::new(ErrorCode::SerializationFailed, error))?;
    Ok(sha256(&json))
}

pub(crate) fn sha256(bytes: &[u8]) -> String {
    let mut hex = String::with_capacity(64);
    for byte in Sha256::digest(bytes) {
        write!(hex, "{byte:02x}").unwrap();
    }
    hex
}
