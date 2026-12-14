//! A STEP file as the input of `kofl mesh` and the patch tools (route 2
//! of the STEP hand-over, STP-05): the start mesh of its faces stands in
//! for the STL everywhere (patch maps name its facets, ports are detected
//! on it), every patch is snapped to whole CAD faces, and the wall remesh
//! projects onto the exact faces and the curves of the CAD edges it
//! follows instead of onto the start mesh.

use mesh_algorithms::exact_source::{StepWall, start_options, step_wall};
use mesh_geometry::ClosedSurface;
use mesh_geometry::step::{StepBrep, read_step};
use mesh_geometry::step_exact::to_core;

use crate::{EngineError, ErrorCode};

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

/// Whether `data` is a STEP file (ISO 10303-21).
pub fn is_step(data: &[u8]) -> bool {
    let start = data
        .iter()
        .position(|b| !b.is_ascii_whitespace())
        .unwrap_or(data.len());
    data[start..].starts_with(b"ISO-10303-21")
}

/// A STEP model and its start mesh.
pub struct StepInput {
    pub brep: StepBrep,
    /// The start mesh with every face in its own patch; its triangles are
    /// the facets of [`StepInput::surface`], in the same order.
    pub wall: StepWall,
}

impl StepInput {
    /// Read a STEP file and tessellate all its faces with the fixed start
    /// options (so the facet numbers are the same in every tool).
    pub fn read(data: &[u8]) -> Result<Self, EngineError> {
        let brep = read_step(data).map_err(invalid)?;
        if brep.faces.is_empty() {
            return Err(invalid("the STEP file has no faces"));
        }
        let wall = step_wall(&brep, &[], &start_options(&brep), 1.0, &|f| f, &[], &[])
            .map_err(|e| invalid(format!("the STEP file cannot be meshed: {e}")))?;
        Ok(Self { brep, wall })
    }

    /// The start mesh as a closed shell, one facet per start triangle.
    pub fn surface(&self, facet_limit: Option<usize>) -> Result<ClosedSurface, EngineError> {
        let w = &self.wall;
        mesh_geometry::closed_surface_from_facets(
            w.triangles
                .iter()
                .map(|t| (t.map(|i| w.vertices[i]), "wall")),
            facet_limit,
        )
        .map_err(|e| {
            invalid(format!(
                "the start mesh of the STEP file is not a closed shell: {e}"
            ))
        })
    }

    /// The patch of every CAD face: the patch most of its facets carry
    /// (ties to the lower patch), so a patch is a set of whole faces.
    pub fn face_patches(&self, patches: &[usize]) -> Vec<usize> {
        let n = self.brep.faces.len();
        let mut votes: Vec<std::collections::BTreeMap<usize, usize>> = vec![Default::default(); n];
        for (&f, &p) in self.wall.face_of.iter().zip(patches) {
            if let Some(v) = votes.get_mut(f) {
                *v.entry(p).or_insert(0) += 1;
            }
        }
        votes
            .iter()
            .map(|v| {
                v.iter()
                    .max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
                    .map_or(0, |(&p, _)| p)
            })
            .collect()
    }

    /// `patches` (one per facet) with every face given whole to its
    /// patch (see [`StepInput::face_patches`]).
    pub fn snap(&self, patches: &mut [usize]) {
        let by_face = self.face_patches(patches);
        for (p, &f) in patches.iter_mut().zip(&self.wall.face_of) {
            *p = by_face[f];
        }
    }

    /// The start mesh again, with CAD face `f` in patch `by_face[f]`: the
    /// edges between patches are followed (projected onto their curves)
    /// besides the kept sharp edges, by the rules for cells of `cell`.
    pub fn wall_for(&self, by_face: &[usize], cell: f64) -> Result<StepWall, EngineError> {
        step_wall(
            &self.brep,
            &[],
            &start_options(&self.brep),
            cell,
            &|f| by_face.get(f).copied().unwrap_or(0),
            &[],
            &[],
        )
        .map_err(invalid)
    }

    /// The diagonal of the model.
    pub fn diagonal(&self) -> f64 {
        mesh_algorithms::exact_source::diagonal(&self.brep)
    }
}

/// The STEP model in `data`, or `None` for an STL or a surface file.
pub fn read(data: &[u8]) -> Result<Option<StepInput>, EngineError> {
    if is_step(data) {
        StepInput::read(data).map(Some)
    } else {
        Ok(None)
    }
}

/// Sample points on the exact faces (for the deviation from the wall).
pub fn face_samples(input: &StepInput) -> Vec<mesh_core::geometry::Vec3> {
    input
        .wall
        .faces
        .0
        .sample_points()
        .into_iter()
        .map(to_core)
        .collect()
}
