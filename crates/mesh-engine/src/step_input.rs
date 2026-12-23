//! A STEP file as the input of `kofl mesh` and the patch tools (route 2
//! of the STEP hand-over, STP-05): the start mesh of its faces stands in
//! for the STL everywhere (patch maps name its facets, ports are detected
//! on it), every patch is snapped to whole CAD faces, and the wall remesh
//! projects onto the exact faces and the curves of the CAD edges it
//! follows instead of onto the start mesh.
//!
//! The flow space of a CAD part (`housing.flow.toml`, FS-16) is such an
//! input too: its faces are the CAD faces the fluid touches, turned round,
//! and the caps and ducts of its openings. The tools read that file and the
//! STEP file beside it and hand both on as one ([`flow_input`]), so nothing
//! after them needs to know.

use std::borrow::Cow;

use mesh_algorithms::exact_source::{ExactCurves, ExactFaces, StepWall, step_wall};
use mesh_geometry::ClosedSurface;
use mesh_geometry::resolution::{Resolution, model_size};
use mesh_geometry::step::{StepBrep, read_step};
use mesh_geometry::step_exact::to_core;
use mesh_geometry::trimmed::FaceSet;

use crate::flow::{Domain, FlowFile, Refusal, Role};
use crate::patches::{PatchDef, PatchMap, PatchRole, version_of};
use crate::{EngineError, ErrorCode};

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

/// The start of a flow space file and its STEP file held as one.
const FLOW_INPUT: &[u8] = b"koflcraft flow space file and STEP file\n";

/// The flow space file `text` and the STEP file `step` it names as one
/// input, in memory only.
pub fn flow_input(text: &str, step: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(FLOW_INPUT.len() + 8 + text.len() + step.len());
    out.extend_from_slice(FLOW_INPUT);
    out.extend_from_slice(&(text.len() as u64).to_le_bytes());
    out.extend_from_slice(text.as_bytes());
    out.extend_from_slice(step);
    out
}

/// The text of the flow space file and the STEP file in `data`.
fn flow_parts(data: &[u8]) -> Option<(&str, &[u8])> {
    let rest = data.strip_prefix(FLOW_INPUT)?;
    let (n, rest) = rest.split_first_chunk::<8>()?;
    let n = usize::try_from(u64::from_le_bytes(*n)).ok()?;
    let (text, step) = rest.split_at_checked(n)?;
    Some((std::str::from_utf8(text).ok()?, step))
}

/// Whether `data` is the flow space of a CAD part ([`flow_input`]).
pub fn is_flow_space(data: &[u8]) -> bool {
    data.starts_with(FLOW_INPUT)
}

/// The bytes whose digest names the geometry in `data`: the file itself,
/// and of a flow space the text of its file, which holds the BLAKE3 of the
/// STEP file.
pub fn named_by(data: &[u8]) -> &[u8] {
    flow_parts(data).map_or(data, |(text, _)| text.as_bytes())
}

/// The resolution a flow space file asks for; `None` for another file.
pub fn own_resolution(data: &[u8]) -> Result<Option<Resolution>, EngineError> {
    let Some((text, _)) = flow_parts(data) else {
        return Ok(None);
    };
    Ok(Some(FlowFile::read(text).map_err(invalid)?.resolution))
}

/// Why a flow space cannot be meshed.
fn refused(e: &Refusal) -> EngineError {
    invalid(format!("the flow space: {e}"))
}

/// The patch role of an opening or a named wall.
pub fn patch_role(role: Role) -> PatchRole {
    match role {
        Role::Inlet => PatchRole::Inlet,
        Role::Outlet => PatchRole::Outlet,
        Role::Wall => PatchRole::Wall,
        Role::Symmetry => PatchRole::Symmetry,
    }
}

/// The STEP model in `data`, or the flow space its choices make.
fn model(data: &[u8]) -> Result<(StepBrep, Option<Domain>), EngineError> {
    let Some((text, step)) = flow_parts(data) else {
        return Ok((read_step(data).map_err(invalid)?, None));
    };
    let file = FlowFile::read(text).map_err(invalid)?;
    file.source.check(step).map_err(invalid)?;
    let brep = read_step(step).map_err(invalid)?;
    let domain = file.domain(&brep).map_err(|e| refused(&e))?;
    let spaces = &domain.space.openings;
    if spaces.len() > 1 {
        let of = |s: &Vec<usize>| {
            let names: Vec<&str> = s
                .iter()
                .map(|&i| file.openings[i].opening.name.as_str())
                .collect();
            names.join(", ")
        };
        let list: Vec<Cow<str>> = spaces
            .iter()
            .enumerate()
            .map(|(k, s)| {
                let face = domain.space.brep.bodies[k]
                    .faces
                    .iter()
                    .find_map(|&f| match domain.space.source[f] {
                        crate::flow::Source::Cad(c) => Some(c),
                        _ => None,
                    })
                    .unwrap_or_default();
                Cow::Owned(format!("inside = [{face}] for the one behind {}", of(s)))
            })
            .collect();
        return Err(invalid(format!(
            "the openings lead to {} separate flow spaces, and one mesh holds one of them; write {}",
            spaces.len(),
            list.join(", or ")
        )));
    }
    Ok((domain.space.brep.clone(), Some(domain)))
}

/// Whether `data` is a STEP file (ISO 10303-21) or the flow space of a part
/// in one ([`flow_input`]).
pub fn is_step(data: &[u8]) -> bool {
    if is_flow_space(data) {
        return true;
    }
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
    /// Of a flow space: its patches and where every face comes from.
    pub domain: Option<Domain>,
}

impl StepInput {
    /// Read a STEP file and cut all its faces into triangles at
    /// `resolution`: the same file at the same resolution gives the same
    /// facet numbers in every tool (FS-06).
    pub fn read(data: &[u8], resolution: Resolution) -> Result<Self, EngineError> {
        let (brep, domain) = model(data)?;
        if brep.faces.is_empty() {
            return Err(invalid("the STEP file has no faces"));
        }
        Self::cut(brep, domain, resolution)
    }

    /// The same model with its start mesh at another resolution.
    pub fn at(&self, resolution: Resolution) -> Result<Self, EngineError> {
        Self::cut(self.brep.clone(), self.domain.clone(), resolution)
    }

    fn cut(
        brep: StepBrep,
        domain: Option<Domain>,
        resolution: Resolution,
    ) -> Result<Self, EngineError> {
        let options = resolution.options(model_size(&brep)).map_err(|e| {
            EngineError::new(ErrorCode::InvalidArguments, format!("resolution: {e}"))
        })?;
        let wall = step_wall(&brep, &[], &options, 1.0, &|f| f, &[], &[])
            .map_err(|e| invalid(format!("the STEP file cannot be meshed: {e}")))?;
        Ok(Self {
            brep,
            resolution,
            wall,
            domain,
        })
    }

    /// The patches a flow space file names and the patch of every facet.
    pub fn named_patches(&self) -> Option<(Vec<PatchDef>, Vec<usize>)> {
        let d = self.domain.as_ref()?;
        let patches = d
            .patches
            .iter()
            .map(|p| PatchDef {
                name: p.name.clone(),
                role: patch_role(p.role),
                source_name: None,
                periodic: None,
            })
            .collect();
        let of = self.wall.face_of.iter().map(|&f| d.patch_of[f]).collect();
        Some((patches, of))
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

    /// The walls of the model without the faces of the patches `moved` and
    /// the curves of their rims: what is left of the exact geometry where
    /// those openings moved in along the flow.
    pub fn walls_without(
        &self,
        wall: &StepWall,
        by_face: &[usize],
        moved: &[usize],
    ) -> (ExactFaces, ExactCurves) {
        let gone = |f: &usize| moved.contains(&by_face[*f]);
        let curves = wall
            .followed
            .iter()
            .map(|&e| &self.brep.edges[e])
            .filter(|e| !e.faces.iter().any(gone))
            .map(|e| e.curve.clone())
            .collect();
        (self.faces_of(|f| !gone(&f)), ExactCurves::new(curves))
    }

    /// The exact faces that `chosen` picks, by CAD face.
    pub fn faces_of(&self, chosen: impl Fn(usize) -> bool) -> ExactFaces {
        let faces: Vec<usize> = (0..self.brep.faces.len()).filter(|&f| chosen(f)).collect();
        ExactFaces(FaceSet::new(&self.brep, &faces))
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

/// The angles of the two finer start meshes the exact measures are taken from
/// (degrees): the second half of the first, since the edges are halved until
/// they fit, so every edge of the one is two of the other.
const MEASURE_ANGLES: [f64; 2] = [7.5, 3.75];

/// The volume and the area of every face of a STEP model.
pub struct Measures {
    pub volume: f64,
    pub areas: Vec<f64>,
}

impl Measures {
    fn of(wall: &StepWall, faces: usize) -> Self {
        let mut volume = 0.0;
        let mut areas = vec![0.0; faces];
        for (t, &f) in wall.triangles.iter().zip(&wall.face_of) {
            let [a, b, c] = t.map(|i| wall.vertices[i]);
            let n = (b - a).cross(c - a);
            volume += a.dot(n) / 6.0;
            areas[f] += 0.5 * n.length();
        }
        Self { volume, areas }
    }
}

impl StepInput {
    /// The volume and the face areas of the exact faces. The start mesh does
    /// not hold them: a circle in steps of 15 degrees has an area 1.1 % too
    /// small, five times what a mesh on the exact faces may miss, which
    /// would refine such a mesh in vain. They come from two finer start
    /// meshes: the error of a polygon falls with the square of its angle, so
    /// the two together take it out (Richardson).
    pub fn exact_measures(&self) -> Result<Measures, EngineError> {
        let normal = Resolution::default()
            .options(self.size())
            .map_err(invalid)?;
        let faces = self.brep.faces.len();
        let at = |angle: f64| {
            let options = mesh_geometry::tessellate::TessOptions {
                angle_deg: angle,
                chord: normal.chord * (angle / normal.angle_deg).powi(2),
                ..normal
            };
            step_wall(&self.brep, &[], &options, 1.0, &|f| f, &[], &[])
                .map(|w| Measures::of(&w, faces))
                .map_err(invalid)
        };
        let [coarse, fine] = MEASURE_ANGLES;
        let share = (coarse / fine).powi(2) - 1.0;
        let (a, b) = (at(coarse)?, at(fine)?);
        let limit = |a: f64, b: f64| b + (b - a) / share;
        Ok(Measures {
            volume: limit(a.volume, b.volume),
            areas: a
                .areas
                .iter()
                .zip(&b.areas)
                .map(|(&a, &b)| limit(a, b))
                .collect(),
        })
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
