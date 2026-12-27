//! The surface of a porous structure's housing (PS-28), read from an STL
//! or a STEP file for the shared crate `mesh-porous`, which reads no
//! files.

use mesh_geometry::resolution::Resolution;
use mesh_geometry::{StlOptions, import_stl_facets};

use crate::step_input::{StepInput, is_step};
use crate::{EngineError, ErrorCode};

fn at(v: mesh_core::geometry::Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// The triangles of `data`, in the numbers of the file (a STEP file's in
/// metres). An open STL is read too: the crate says how open it is.
pub fn triangles(data: &[u8]) -> Result<Vec<[[f64; 3]; 3]>, EngineError> {
    if is_step(data) {
        let wall = StepInput::read(data, Resolution::default())?.wall;
        return Ok(wall
            .triangles
            .iter()
            .map(|t| t.map(|i| at(wall.vertices[i])))
            .collect());
    }
    let (vertices, triangles, _) = import_stl_facets(data, StlOptions::default())
        .map_err(|e| EngineError::new(ErrorCode::InvalidDomain, e))?;
    Ok(triangles
        .iter()
        .map(|t| t.vertices.map(|i| at(vertices[i])))
        .collect())
}
