//! The input surface of a duct and of the patch tools: an STL file, or
//! MurmelCraft's surface file (`.vtkhdf`), which carries the facets and
//! their patches in one file ([`mesh_io::surface_file`]).
//!
//! Both give the same closed shell: the surface file's facets are welded
//! and numbered as the STL reader numbers the same facets, so a mesh made
//! from the surface file equals the mesh made from its STL and a patch map
//! with the same patches.
//!
//! The digest that names the geometry (`source_sha256` of patch maps and
//! partitions) is the STL's SHA-256 for an STL. For a surface file it is
//! the `stl_sha256` the file records, the SHA-256 of the STL it came from,
//! so editing patches in MurmelCraft keeps a partition valid; a file
//! without it is named by the SHA-256 of its points and facets.

use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_geometry::resolution::Resolution;
use mesh_geometry::{
    ClosedSurface, StlOptions, SurfaceError, closed_surface_from_facets, import_closed_stl,
};
use mesh_io::surface_file::{self, SurfaceFile};

use crate::artifact::sha256;
use crate::patches::{PATCH_MAP_FORMAT, PATCH_MAP_FORMAT_VERSION, PatchDef, PatchMap};
use crate::step_input::named_by;
use crate::{EngineError, ErrorCode};

/// Whether `data` is a surface file rather than an STL.
pub fn is_surface_file(data: &[u8]) -> bool {
    surface_file::is_hdf5(data)
}

/// What to do about a surface the reader refuses at its first fault.
const LIST_ALL: &str = ". `kofl heal SURFACE` lists everything that is wrong with the surface, `kofl heal SURFACE NEW.vtkhdf` repairs it (`--all`: also fills holes, cuts crossings and removes fins)";

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

/// Read and check a surface file.
pub fn read_surface_file(data: &[u8]) -> Result<SurfaceFile, EngineError> {
    surface_file::read(data).map_err(invalid)
}

/// The digest that names the geometry of `file` (see the module docs).
pub fn file_digest(file: &SurfaceFile) -> String {
    if let Some(d) = file.stl_sha256.as_ref().filter(|d| is_sha256(d)) {
        return d.clone();
    }
    let mut bytes = Vec::with_capacity(32 + 24 * (file.points.len() + file.triangles.len()));
    bytes.extend_from_slice(b"koflcraft-surface-geometry-v1");
    for p in &file.points {
        for v in p {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
    }
    for t in &file.triangles {
        for &v in t {
            bytes.extend_from_slice(&(v as u64).to_le_bytes());
        }
    }
    sha256(&bytes)
}

fn is_sha256(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit())
}

/// The unit a surface says it is in: metres for a STEP file and the flow
/// space of CAD parts, what a surface file says, `None` for an STL.
pub fn units_in(data: &[u8]) -> Result<Option<Units>, EngineError> {
    if is_surface_file(data) {
        Ok(read_surface_file(data)?.units)
    } else {
        Ok(crate::step_input::is_step(data).then_some(Units::Metres))
    }
}

/// The digest that names the geometry of an STL or a surface file.
pub fn source_digest(data: &[u8]) -> Result<String, EngineError> {
    if is_surface_file(data) {
        Ok(file_digest(&read_surface_file(data)?))
    } else {
        Ok(sha256(named_by(data)))
    }
}

/// The closed shell of an STL, a surface file or a STEP file and its
/// digest. A surface file's facets get their patch names as STL solid
/// names would; a STEP file gives the start mesh of its faces
/// ([`crate::step_input`]), cut at the normal resolution and named by the
/// file's SHA-256 as an STL.
pub fn import_closed(
    data: &[u8],
    facet_limit: Option<usize>,
) -> Result<(ClosedSurface, String), EngineError> {
    import_closed_at(data, None, facet_limit)
}

/// [`import_closed`] with the resolution of a STEP file (refused for a file
/// of triangles).
pub fn import_closed_at(
    data: &[u8],
    resolution: Option<Resolution>,
    facet_limit: Option<usize>,
) -> Result<(ClosedSurface, String), EngineError> {
    let resolution = crate::step_input::resolution_for(data, resolution)?;
    if is_surface_file(data) {
        let file = read_surface_file(data)?;
        let surface = shell_of(&file, facet_limit)?;
        Ok((surface, file_digest(&file)))
    } else if crate::step_input::is_step(data) {
        // a STEP file: its start mesh stands in for the STL (STP-05)
        let input = crate::step_input::StepInput::read(data, resolution)?;
        Ok((input.surface(facet_limit)?, sha256(named_by(data))))
    } else {
        let surface = import_closed_stl(
            data,
            StlOptions {
                facet_patches: None,
                facet_limit,
            },
        )
        .map_err(|e| match e {
            // no surface at all, or more of it than is asked for
            SurfaceError::InvalidStl { .. } | SurfaceError::FacetLimit { .. } => invalid(e),
            e => invalid(format!("{e}{LIST_ALL}")),
        })?;
        Ok((surface, sha256(data)))
    }
}

/// The closed shell of a surface file.
pub fn shell_of(
    file: &SurfaceFile,
    facet_limit: Option<usize>,
) -> Result<ClosedSurface, EngineError> {
    let point = |i: usize| {
        let [x, y, z] = file.points[i];
        Vec3::new(x, y, z)
    };
    closed_surface_from_facets(
        file.triangles
            .iter()
            .zip(&file.facet_patch)
            .map(|(t, &p)| (t.map(point), file.patches[p].name.as_str())),
        facet_limit,
    )
    .map_err(|e| {
        invalid(format!(
            "the surface in the surface file is not a closed shell: {e}{LIST_ALL}"
        ))
    })
}

/// The patch map a surface file carries (`koflcraft.patch-map` 1.0).
pub fn patch_map_of(file: &SurfaceFile) -> PatchMap {
    PatchMap {
        format: PATCH_MAP_FORMAT.into(),
        format_version: PATCH_MAP_FORMAT_VERSION.into(),
        source_sha256: file_digest(file),
        facet_count: file.triangles.len(),
        patches: file
            .patches
            .iter()
            .map(|p| PatchDef {
                name: p.name.clone(),
                role: p.role,
                source_name: p.source_name.clone(),
                periodic: None,
            })
            .collect(),
        facet_patch: file.facet_patch.clone(),
        resolution: None,
    }
}

/// The patch map a file carries itself: a surface file's, and that of the
/// flow space of a CAD part at the resolution its file asks for; `None` for
/// an STL and a STEP file.
pub fn embedded_patch_map(data: &[u8]) -> Result<Option<PatchMap>, EngineError> {
    embedded_patch_map_at(data, None)
}

/// [`embedded_patch_map`] with another resolution for a flow space.
pub fn embedded_patch_map_at(
    data: &[u8],
    resolution: Option<Resolution>,
) -> Result<Option<PatchMap>, EngineError> {
    if is_surface_file(data) {
        Ok(Some(patch_map_of(&read_surface_file(data)?)))
    } else if crate::step_input::is_flow_space(data) {
        let surface = crate::patches::PatchSurface::import_at(data, resolution, None)?;
        Ok(Some(surface.initial_map()))
    } else {
        Ok(None)
    }
}
