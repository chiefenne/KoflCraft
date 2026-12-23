//! A STEP file as the input of `kofl mesh` and the patch tools (route 2
//! of the STEP hand-over, STP-05): the start mesh of its faces stands in
//! for the STL everywhere (patch maps name its facets, ports are detected
//! on it), every patch is snapped to whole CAD faces, and the wall remesh
//! projects onto the exact faces and the curves of the CAD edges it
//! follows instead of onto the start mesh.

use mesh_algorithms::exact_source::{StepWall, step_wall};
use mesh_geometry::ClosedSurface;
use mesh_geometry::resolution::{Resolution, model_size};
use mesh_geometry::step::{StepBrep, read_step};
use mesh_geometry::step_exact::to_core;

use crate::patches::{PatchMap, version_of};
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

/// The `resolution` a caller gives for `data`: a STEP file's; an STL and a
/// surface file are triangles already.
pub fn resolution_for(
    data: &[u8],
    resolution: Option<Resolution>,
) -> Result<Resolution, EngineError> {
    if resolution.is_some() && !is_step(data) {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "a resolution cuts the faces of a STEP file into triangles; this file holds triangles already",
        ));
    }
    Ok(resolution.unwrap_or_default())
}

/// A STEP model and its start mesh.
pub struct StepInput {
    pub brep: StepBrep,
    /// How finely the start mesh is cut.
    pub resolution: Resolution,
    /// The start mesh with every face in its own patch; its triangles are
    /// the facets of [`StepInput::surface`], in the same order.
    pub wall: StepWall,
}

impl StepInput {
    /// Read a STEP file and cut all its faces into triangles at
    /// `resolution`: the same file at the same resolution gives the same
    /// facet numbers in every tool (FS-06).
    pub fn read(data: &[u8], resolution: Resolution) -> Result<Self, EngineError> {
        let brep = read_step(data).map_err(invalid)?;
        if brep.faces.is_empty() {
            return Err(invalid("the STEP file has no faces"));
        }
        let options = resolution.options(model_size(&brep)).map_err(|e| {
            EngineError::new(ErrorCode::InvalidArguments, format!("resolution: {e}"))
        })?;
        let wall = step_wall(&brep, &[], &options, 1.0, &|f| f, &[], &[])
            .map_err(|e| invalid(format!("the STEP file cannot be meshed: {e}")))?;
        Ok(Self {
            brep,
            resolution,
            wall,
        })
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
        let options = self.resolution.options(self.size()).map_err(invalid)?;
        step_wall(
            &self.brep,
            &[],
            &options,
            cell,
            &|f| by_face.get(f).copied().unwrap_or(0),
            &[],
            &[],
        )
        .map_err(invalid)
    }

    /// The size of the model (metres).
    pub fn size(&self) -> f64 {
        model_size(&self.brep)
    }

    /// How finely the start mesh is cut, for `report.json`.
    pub fn report(&self) -> serde_json::Value {
        let t = &self.wall.tessellation;
        let options = self.resolution.options(self.size()).ok();
        let above = |d: f64| options.is_some_and(|o| d > o.chord * (1.0 + 1e-9));
        serde_json::json!({
            "resolution": self.resolution,
            "words": self.resolution.words(),
            "start_triangles": t.triangles.len(),
            "largest_distance": t.deviation.iter().copied().fold(0.0, f64::max),
            "asked_distance": options.map(|o| o.chord),
            "coarser_faces": (0..t.deviation.len()).filter(|&f| above(t.deviation[f])).collect::<Vec<_>>(),
        })
    }
}

/// The STEP model in `data` at `resolution`, or `None` for an STL or a
/// surface file.
pub fn read(data: &[u8], resolution: Option<Resolution>) -> Result<Option<StepInput>, EngineError> {
    let resolution = resolution_for(data, resolution)?;
    if is_step(data) {
        StepInput::read(data, resolution).map(Some)
    } else {
        Ok(None)
    }
}

/// The patch map `kofl mesh` works with in place of `map`: of a STEP file
/// at a resolution coarser than the normal one, the same patches on its
/// start mesh at the normal one. The remesher reads the curvature of the
/// wall off that mesh and fails or sizes the wall wrongly on a coarser one,
/// and a patch of a STEP file is a set of CAD faces, whatever triangles it
/// was named on. `None`: `map` itself will do.
pub fn map_for_meshing(data: &[u8], map: &PatchMap) -> Result<Option<PatchMap>, EngineError> {
    let Some(resolution) = map.resolution.filter(|_| is_step(data)) else {
        return Ok(None);
    };
    let model = StepInput::read(data, resolution)?;
    let least = resolution.no_coarser_than_normal(model.size());
    if least == resolution || map.facet_patch.len() != model.wall.triangles.len() {
        return Ok(None);
    }
    let by_face = model.face_patches(&map.facet_patch);
    let fine = StepInput::read(data, least)?;
    let resolution = least.unusual();
    Ok(Some(PatchMap {
        format_version: version_of(&map.patches, resolution).into(),
        resolution,
        facet_count: fine.wall.triangles.len(),
        facet_patch: fine.wall.face_of.iter().map(|&f| by_face[f]).collect(),
        ..map.clone()
    }))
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

#[cfg(test)]
mod tests {
    use mesh_geometry::resolution::Preset;

    use super::*;
    use crate::patches::PatchSurface;

    const ELBOW: &[u8] = include_bytes!("../../../test-fixtures/block-bench/elbow.step");

    // Keep rule (FS-06). Invariant: a patch map says at which resolution
    // its triangles were cut, unless that is the normal one (so the maps
    // and the programs of before go on), it is refused for the same file at
    // another resolution, and a mesher gets the patches of a coarse map on
    // the normal start mesh, face for face. Breaks when the map forgets
    // the resolution (its triangle numbers then mean other triangles), or
    // when patches are carried over by triangle number. The end-to-end test
    // meshes with one such map only.
    #[test]
    fn a_patch_map_keeps_its_resolution_and_its_faces() {
        let at = |r: Preset| PatchSurface::import_at(ELBOW, Some(r.into()), None).unwrap();
        let (normal, coarse) = (at(Preset::Normal), at(Preset::Coarse));
        let map = normal.initial_map();
        assert_eq!((map.format_version.as_str(), map.resolution), ("1.0", None));
        assert!(map_for_meshing(ELBOW, &map).unwrap().is_none());
        let mut map = coarse.initial_map();
        assert_eq!(map.format_version, "1.2");
        assert_eq!(map.resolution, Some(Preset::Coarse.into()));
        assert!(coarse.facet_count() < normal.facet_count());
        coarse.check(&map).unwrap();
        let e = normal.check(&map).unwrap_err();
        assert!(
            e.message.contains("at the resolution coarse, not normal"),
            "{e:?}"
        );
        // one CAD face to a patch of its own
        let faces = |r: Preset| StepInput::read(ELBOW, r.into()).unwrap().wall.face_of;
        map.patches.push(map.patches[0].clone());
        map.patches[1].name = "end".into();
        let end = |f: &usize| usize::from(*f == 1);
        map.facet_patch = faces(Preset::Coarse).iter().map(end).collect();
        coarse.check(&map).unwrap();
        let fine = map_for_meshing(ELBOW, &map).unwrap().unwrap();
        normal.check(&fine).unwrap();
        let expect: Vec<usize> = faces(Preset::Normal).iter().map(end).collect();
        assert_eq!(fine.facet_patch, expect);
    }

    // Keep rule (FS-05): a resolution for a file of triangles is refused,
    // not ignored: nothing would change and nothing would say so. No other
    // test gives one to an STL.
    #[test]
    fn a_resolution_for_an_stl_is_refused() {
        let stl = b"solid a\nendsolid a\n";
        let e = PatchSurface::import_at(stl, Some(Preset::Fine.into()), None)
            .err()
            .unwrap();
        assert_eq!(e.code, ErrorCode::InvalidArguments);
        assert!(e.message.contains("holds triangles already"), "{e:?}");
    }
}
