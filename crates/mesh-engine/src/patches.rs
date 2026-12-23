//! Boundary patches defined after import (BC-01, BC-02): a patch map gives
//! every facet of a closed STL shell exactly one named patch with a role
//! (BC-04), and each operation (`patch.*` tools) reads one map and returns
//! a new one, so a sequence of calls is a journal that replays (AG-13).
//!
//! The map is checked against its surface on every read (BC-06): the STL
//! digest, the facet count, one valid patch index per facet, unique names
//! that are FoehnCraft boundary names (FC-04), and no empty patch. Because
//! the names already are hand-off names, MSH 4.1, the viewing VTU, the
//! FoehnCraft VTU and OpenFOAM all carry the same names.

use std::collections::BTreeSet;

use mesh_core::geometry::Vec3;
use mesh_geometry::resolution::Resolution;
use mesh_geometry::{ClosedSurface, FacetGeometry};
pub use mesh_io::handoff::{Motion, Pairing, PatchRole};
use mesh_io::handoff::{handoff_name, patches_from_names};
use serde::{Deserialize, Serialize};

use crate::artifact::{point, vector};
use crate::step_input::StepInput;
use crate::{EngineError, ErrorCode};

pub const PATCH_MAP_FORMAT: &str = "koflcraft.patch-map";
pub const PATCH_MAP_FORMAT_VERSION: &str = "1.0";
/// The version of a map with periodic pairs (BC-04): 1.0 with the field
/// `periodic` of a patch.
pub const PATCH_MAP_FORMAT_VERSION_PAIRED: &str = "1.1";
/// The version of a map of a STEP file at another resolution than the
/// normal one (FS-06): 1.1 with the field `resolution`.
pub const PATCH_MAP_FORMAT_VERSION_RESOLUTION: &str = "1.2";
/// How closely the two sides of a periodic pair must match under their
/// motion: the centroids relative to the longest extent of the surface,
/// the areas and the area vectors relative to the side's area.
pub const PAIR_TOLERANCE: f64 = 1e-5;
pub const PATCH_SUMMARY_FORMAT: &str = "koflcraft.patch-summary";
/// Longest patch name.
pub const MAX_NAME_LEN: usize = 64;
/// Default plane tolerance, relative to the longest extent of the surface.
pub const RELATIVE_PLANE_TOLERANCE: f64 = 1e-6;

/// The `koflcraft.patch-map` file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PatchMap {
    pub format: String,
    pub format_version: String,
    /// SHA-256 of the STL file the map belongs to.
    pub source_sha256: String,
    pub facet_count: usize,
    pub patches: Vec<PatchDef>,
    /// The index into `patches` of every facet, in file order.
    pub facet_patch: Vec<usize>,
    /// How finely the faces of a STEP file were cut into the facets;
    /// absent for the normal resolution and for a file of triangles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
}

/// One patch of a map.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PatchDef {
    pub name: String,
    pub role: PatchRole,
    /// The STL solid name the patch came from, when it differs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_name: Option<String>,
    /// The partner and the motion of a periodic patch (BC-04): only a
    /// patch with the role periodic has them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub periodic: Option<Pairing>,
}

/// Whether `version` is a patch map version this build reads.
pub fn known_version(version: &str) -> bool {
    [
        PATCH_MAP_FORMAT_VERSION,
        PATCH_MAP_FORMAT_VERSION_PAIRED,
        PATCH_MAP_FORMAT_VERSION_RESOLUTION,
    ]
    .contains(&version)
}

/// The resolution a patch map or port file (as JSON) belongs to; `None`
/// for the normal one.
pub fn resolution_in(map: &serde_json::Value) -> Result<Option<Resolution>, EngineError> {
    match map.get("resolution") {
        None | Some(serde_json::Value::Null) => Ok(None),
        Some(r) => serde_json::from_value(r.clone())
            .map(Some)
            .map_err(|e| err(ErrorCode::InvalidPatchMap, format!("resolution: {e}"))),
    }
}

/// The version a map with these patches is written in: 1.2 with a
/// resolution, 1.1 with a periodic pair, else 1.0, which every earlier
/// build reads.
pub fn version_of(patches: &[PatchDef], resolution: Option<Resolution>) -> &'static str {
    if resolution.is_some() {
        PATCH_MAP_FORMAT_VERSION_RESOLUTION
    } else if patches.iter().any(|p| p.periodic.is_some()) {
        PATCH_MAP_FORMAT_VERSION_PAIRED
    } else {
        PATCH_MAP_FORMAT_VERSION
    }
}

/// A surface the patch tools work on: the closed shell (convex or not),
/// its facet geometry and its digest.
pub struct PatchSurface {
    pub(crate) surface: ClosedSurface,
    pub(crate) geometry: FacetGeometry,
    pub(crate) sha256: String,
    /// The resolution of a STEP file where it is not the normal one.
    pub(crate) resolution: Option<Resolution>,
    /// The patches a flow space file names and the patch of every facet.
    named: Option<(Vec<PatchDef>, Vec<usize>)>,
}

fn err(code: ErrorCode, message: impl std::fmt::Display) -> EngineError {
    EngineError::new(code, message)
}

impl PatchSurface {
    /// Import and check a closed STL shell (any shape) for patch work.
    /// An STL or a MurmelCraft surface file ([`crate::surface`]).
    pub fn import(data: &[u8], facet_limit: Option<usize>) -> Result<Self, EngineError> {
        Self::import_at(data, None, facet_limit)
    }

    /// [`Self::import`] with the resolution of a STEP file.
    pub fn import_at(
        data: &[u8],
        resolution: Option<Resolution>,
        facet_limit: Option<usize>,
    ) -> Result<Self, EngineError> {
        // a flow space file asks for a resolution and names its patches
        let resolution = match resolution {
            None => crate::step_input::own_resolution(data)?,
            some => some,
        };
        let (surface, sha256, named) = if crate::step_input::is_flow_space(data) {
            let input = StepInput::read(data, resolution.unwrap_or_default())?;
            let digest = crate::surface::source_digest(data)?;
            (input.surface(facet_limit)?, digest, input.named_patches())
        } else {
            let (s, d) = crate::surface::import_closed_at(data, resolution, facet_limit)?;
            (s, d, None)
        };
        let geometry = FacetGeometry::new(&surface);
        Ok(Self {
            surface,
            geometry,
            sha256,
            resolution: resolution.and_then(Resolution::unusual),
            named,
        })
    }

    pub fn facet_count(&self) -> usize {
        self.geometry.len()
    }

    /// `[min, max]` of the surface.
    pub fn surface_bounds(&self) -> [[f64; 3]; 2] {
        let b = self.surface.bounds();
        [point(b.min()), point(b.max())]
    }

    /// A map from the STL solid names: one patch per solid (binary STL and
    /// unnamed solids: `surface`), names made hand-off names, roles from
    /// the names. Of a flow space the patches its file names.
    pub fn initial_map(&self) -> PatchMap {
        if let Some((patches, facet_patch)) = &self.named {
            return PatchMap {
                format: PATCH_MAP_FORMAT.into(),
                format_version: version_of(patches, self.resolution).into(),
                resolution: self.resolution,
                source_sha256: self.sha256.clone(),
                facet_count: self.facet_count(),
                patches: patches.clone(),
                facet_patch: facet_patch.clone(),
            };
        }
        let patches: Vec<PatchDef> = patches_from_names(self.surface.patch_names())
            .into_iter()
            .map(|p| PatchDef {
                name: p.name,
                role: p.role,
                source_name: p.source_name,
                periodic: None,
            })
            .collect();
        PatchMap {
            format: PATCH_MAP_FORMAT.into(),
            format_version: version_of(&patches, self.resolution).into(),
            resolution: self.resolution,
            source_sha256: self.sha256.clone(),
            facet_count: self.facet_count(),
            patches,
            facet_patch: self
                .surface
                .facets()
                .iter()
                .map(|f| f.triangle.patch.0)
                .collect(),
        }
    }

    /// Check that `map` belongs to this surface and assigns every facet
    /// to exactly one valid patch (BC-06).
    pub fn check(&self, map: &PatchMap) -> Result<(), EngineError> {
        let bad = |m: String| Err(err(ErrorCode::InvalidPatchMap, m));
        if map.format != PATCH_MAP_FORMAT || !known_version(&map.format_version) {
            return bad(format!(
                "expected format {PATCH_MAP_FORMAT} {PATCH_MAP_FORMAT_VERSION}, {PATCH_MAP_FORMAT_VERSION_PAIRED} or {PATCH_MAP_FORMAT_VERSION_RESOLUTION}, got {} {}",
                map.format, map.format_version
            ));
        }
        if map.format_version == PATCH_MAP_FORMAT_VERSION
            && map.patches.iter().any(|p| p.periodic.is_some())
        {
            return bad(format!(
                "a map with periodic pairs has format_version {PATCH_MAP_FORMAT_VERSION_PAIRED}"
            ));
        }
        if map.resolution.is_some() && map.format_version != PATCH_MAP_FORMAT_VERSION_RESOLUTION {
            return bad(format!(
                "a map with a resolution has format_version {PATCH_MAP_FORMAT_VERSION_RESOLUTION}"
            ));
        }
        if map.source_sha256 != self.sha256 {
            return bad("the patch map belongs to another STL file (source_sha256 differs)".into());
        }
        let made = map.resolution.unwrap_or_default();
        let here = self.resolution.unwrap_or_default();
        if made != here {
            return bad(format!(
                "the patch map belongs to the STEP file at the resolution {}, not {}",
                made.words(),
                here.words()
            ));
        }
        if map.facet_count != self.facet_count() || map.facet_patch.len() != self.facet_count() {
            return bad(format!(
                "the STL has {} facets; the map declares {} and assigns {}",
                self.facet_count(),
                map.facet_count,
                map.facet_patch.len()
            ));
        }
        let mut names = BTreeSet::new();
        for p in &map.patches {
            check_name(&p.name)?;
            if !names.insert(p.name.as_str()) {
                return bad(format!("patch {} is defined twice", p.name));
            }
        }
        let mut used = vec![0usize; map.patches.len()];
        for (facet, &p) in map.facet_patch.iter().enumerate() {
            match used.get_mut(p) {
                Some(n) => *n += 1,
                None => {
                    return bad(format!(
                        "facet {facet} has patch index {p}; the map has {} patches",
                        map.patches.len()
                    ));
                }
            }
        }
        if let Some(p) = used.iter().position(|&n| n == 0) {
            return bad(format!("patch {} has no facets", map.patches[p].name));
        }
        self.check_pairs(map)
    }

    /// The area-weighted centroid, the area vector (outward) and the area
    /// of a patch.
    fn side(&self, map: &PatchMap, id: usize) -> (Vec3, Vec3, f64) {
        let g = &self.geometry;
        let (mut at, mut vector, mut area) = (Vec3::ZERO, Vec3::ZERO, 0.0);
        for (f, _) in map
            .facet_patch
            .iter()
            .enumerate()
            .filter(|&(_, &q)| q == id)
        {
            at = at + g.centroids[f] * g.areas[f];
            vector = vector + g.normals[f] * g.areas[f];
            area += g.areas[f];
        }
        (at / area, vector, area)
    }

    /// BC-04: a patch has a partner exactly when its role is periodic; the
    /// partner names it back with the motion back; and the motion carries
    /// the patch onto its partner: its centroid onto the partner's, its
    /// area vector onto the partner's turned round (one faces out where the
    /// other faces in), the two areas the same, each within
    /// [`PAIR_TOLERANCE`].
    fn check_pairs(&self, map: &PatchMap) -> Result<(), EngineError> {
        let bad = |m: String| Err(err(ErrorCode::InvalidPatchMap, m));
        let size = self.surface.bounds().extent().max_abs_component();
        // first each patch on its own, so that a pair is measured only
        // with two motions that can be used
        for p in &map.patches {
            match (p.role, &p.periodic) {
                (PatchRole::Periodic, Some(pairing)) => {
                    if !pairing.motion.is_valid() {
                        return bad(format!(
                            "patch {}: the periodic motion needs finite numbers and a rotation an axis",
                            p.name
                        ));
                    }
                }
                (PatchRole::Periodic, None) => {
                    return bad(format!(
                        "patch {} has the role periodic but no partner: pair it with patch.set_role (role periodic, partner)",
                        p.name
                    ));
                }
                (_, Some(_)) => {
                    return bad(format!(
                        "patch {} has a periodic partner but the role {}",
                        p.name,
                        format!("{:?}", p.role).to_lowercase()
                    ));
                }
                (_, None) => {}
            }
        }
        for (a, p) in map.patches.iter().enumerate() {
            let Some(pairing) = &p.periodic else {
                continue;
            };
            let Some(b) = map.patches.iter().position(|q| q.name == pairing.partner) else {
                return bad(format!(
                    "patch {} names the periodic partner {}, which the map does not have",
                    p.name, pairing.partner
                ));
            };
            if b == a {
                return bad(format!(
                    "patch {} cannot be its own periodic partner",
                    p.name
                ));
            }
            let back = match &map.patches[b].periodic {
                Some(q) if q.partner == p.name => q.motion,
                _ => {
                    return bad(format!(
                        "patch {} names {} as its periodic partner, but {} does not name it back",
                        p.name, pairing.partner, pairing.partner
                    ));
                }
            };
            if b < a {
                continue;
            }
            let ((ca, sa, aa), (cb, sb, ab)) = (self.side(map, a), self.side(map, b));
            let m = pairing.motion;
            let checks = [
                ("its centroid", (m.apply(ca) - cb).length() / size),
                (
                    "the motion back",
                    (back.apply(m.apply(ca)) - ca).length() / size,
                ),
                ("its area", (aa - ab).abs() / aa.max(ab)),
                ("its area vector", (m.turn(sa) + sb).length() / aa.max(ab)),
            ];
            if let Some((what, off)) = checks
                .iter()
                .find(|(_, off)| off.is_nan() || *off > PAIR_TOLERANCE)
            {
                return bad(format!(
                    "patch {} does not repeat on its periodic partner {}: {what} is {off:.3e} off (relative; at most {PAIR_TOLERANCE:e})",
                    p.name, pairing.partner
                ));
            }
        }
        Ok(())
    }

    /// The motion that carries the planar patch `a` onto the planar patch
    /// `b`: a translation between two parallel planes that face apart,
    /// else the turn about the line the two planes meet in that brings the
    /// outward normal of `a` onto the inward normal of `b` (by a positive
    /// angle about the axis it names). Patches that are not planes, or
    /// planes that face the same way, need the motion given.
    pub fn plane_motion(&self, map: &PatchMap, a: usize, b: usize) -> Result<Motion, EngineError> {
        let g = &self.geometry;
        let plane = |id: usize| -> Option<(Vec3, Vec3)> {
            let (at, vector, area) = self.side(map, id);
            let n = vector / area;
            let flat = map
                .facet_patch
                .iter()
                .enumerate()
                .filter(|&(_, &q)| q == id)
                .all(|(f, _)| g.normals[f].dot(n) > 1.0 - 1e-9);
            flat.then_some((n / n.length(), at))
        };
        let (Some((na, ca)), Some((nb, cb))) = (plane(a), plane(b)) else {
            return Err(err(
                ErrorCode::InvalidArguments,
                format!(
                    "patches {} and {} are not both planes: give the motion (a translation, or a rotation with its point, axis and angle_deg)",
                    map.patches[a].name, map.patches[b].name
                ),
            ));
        };
        if na.dot(nb) < -1.0 + 1e-9 {
            return Ok(Motion::Translation(point(cb - ca)));
        }
        let along = na.cross(nb);
        if along.length() < 1e-6 {
            return Err(err(
                ErrorCode::InvalidArguments,
                format!(
                    "patches {} and {} lie in planes that face the same way: give the motion",
                    map.patches[a].name, map.patches[b].name
                ),
            ));
        }
        let d = along / along.length();
        let to = nb * -1.0;
        let mut angle = na.cross(to).dot(d).atan2(na.dot(to)).to_degrees();
        let mut axis = d;
        if angle < 0.0 {
            angle = -angle;
            axis = d * -1.0;
        }
        // the point of the line the planes meet in nearest the middle of
        // the two centroids: na.x = na.ca, nb.x = nb.cb, d.x = d.mid
        let mid = (ca + cb) * 0.5;
        let rhs = [na.dot(ca), nb.dot(cb), d.dot(mid)];
        let rows = [na, nb, d];
        let det = rows[0].dot(rows[1].cross(rows[2]));
        // Cramer's rule, column by column
        let solve = |k: usize| -> f64 {
            let r: Vec<Vec3> = rows
                .iter()
                .enumerate()
                .map(|(i, r)| {
                    let mut v = point(*r);
                    v[k] = rhs[i];
                    vector(v)
                })
                .collect();
            r[0].dot(r[1].cross(r[2])) / det
        };
        let at = Vec3::new(solve(0), solve(1), solve(2));
        Ok(Motion::Rotation {
            point: point(at),
            axis: point(axis),
            angle_deg: angle,
        })
    }

    /// Make the patches `name` and `partner` a periodic pair (BC-04): both
    /// get the role periodic, `name` the motion that carries it onto
    /// `partner` (given, or [`Self::plane_motion`] for two planes) and
    /// `partner` the motion back. A patch that was paired with a third one
    /// leaves that pair, and the third patch's role becomes unspecified.
    pub fn set_periodic(
        &self,
        map: &PatchMap,
        name: &str,
        partner: &str,
        motion: Option<Motion>,
    ) -> Result<(PatchMap, Change), EngineError> {
        self.check(map)?;
        let (a, b) = (patch_index(map, name)?, patch_index(map, partner)?);
        if a == b {
            return Err(err(
                ErrorCode::InvalidArguments,
                format!("patch {name} cannot be its own periodic partner"),
            ));
        }
        let motion = match motion {
            Some(m) if m.is_valid() => m,
            Some(_) => {
                return Err(err(
                    ErrorCode::InvalidArguments,
                    "the motion needs finite numbers and a rotation an axis",
                ));
            }
            None => self.plane_motion(map, a, b)?,
        };
        let mut new = map.clone();
        let mut unpaired = Vec::new();
        for id in [a, b] {
            if let Some(old) = new.patches[id].periodic.take()
                && old.partner != name
                && old.partner != partner
                && let Ok(o) = patch_index(&new, &old.partner)
            {
                new.patches[o].periodic = None;
                new.patches[o].role = PatchRole::Unspecified;
                unpaired.push(old.partner);
            }
        }
        new.patches[a].role = PatchRole::Periodic;
        new.patches[a].periodic = Some(Pairing {
            partner: partner.to_string(),
            motion,
        });
        new.patches[b].role = PatchRole::Periodic;
        new.patches[b].periodic = Some(Pairing {
            partner: name.to_string(),
            motion: motion.inverse(),
        });
        new.format_version = version_of(&new.patches, new.resolution).into();
        self.check(&new)?;
        Ok((
            new,
            Change {
                unpaired,
                ..Change::default()
            },
        ))
    }

    /// The patch name of every facet, for meshing with this map.
    pub fn facet_names(&self, map: &PatchMap) -> Result<Vec<String>, EngineError> {
        self.check(map)?;
        Ok(map
            .facet_patch
            .iter()
            .map(|&p| map.patches[p].name.clone())
            .collect())
    }

    /// Geometric evidence of every patch and the BC-06 check.
    pub fn summary(&self, map: &PatchMap) -> Result<PatchSummary, EngineError> {
        self.check(map)?;
        let g = &self.geometry;
        let n = map.patches.len();
        let mut stats: Vec<PatchStats> = map
            .patches
            .iter()
            .map(|p| PatchStats {
                name: p.name.clone(),
                role: p.role,
                foehncraft_type: p.role.foehncraft_type(),
                source_name: p.source_name.clone(),
                periodic: p.periodic.clone(),
                facets: 0,
                area: 0.0,
                normal: None,
                max_normal_deviation_deg: 0.0,
                bounds: None,
                regions: 0,
                neighbours: Vec::new(),
            })
            .collect();
        let mut normal_sum = vec![Vec3::ZERO; n];
        let mut neighbours = vec![BTreeSet::new(); n];
        let mut bounds: Vec<Option<(Vec3, Vec3)>> = vec![None; n];
        for (f, &p) in map.facet_patch.iter().enumerate() {
            stats[p].facets += 1;
            stats[p].area += g.areas[f];
            normal_sum[p] = normal_sum[p] + g.normals[f] * g.areas[f];
            for v in g.corners(f) {
                let b = bounds[p].get_or_insert((v, v));
                b.0 = Vec3::new(b.0.x.min(v.x), b.0.y.min(v.y), b.0.z.min(v.z));
                b.1 = Vec3::new(b.1.x.max(v.x), b.1.y.max(v.y), b.1.z.max(v.z));
            }
            for &m in &g.neighbours[f] {
                let q = map.facet_patch[m];
                if q != p {
                    neighbours[p].insert(q);
                }
            }
        }
        for (p, s) in stats.iter_mut().enumerate() {
            let length = normal_sum[p].length();
            // a closed or nearly closed patch has no meaningful mean normal
            if length > 1e-9 * s.area {
                let mean = normal_sum[p] / length;
                s.normal = Some(point(mean));
                s.max_normal_deviation_deg = map
                    .facet_patch
                    .iter()
                    .enumerate()
                    .filter(|&(_, &q)| q == p)
                    .map(|(f, _)| g.normals[f].dot(mean).clamp(-1.0, 1.0).acos().to_degrees())
                    .fold(0.0, f64::max);
            }
            s.bounds = bounds[p].map(|(min, max)| [point(min), point(max)]);
            let members: Vec<bool> = map.facet_patch.iter().map(|&q| q == p).collect();
            s.regions = g.regions(&members, None).len();
            s.neighbours = neighbours[p]
                .iter()
                .map(|&q| map.patches[q].name.clone())
                .collect();
        }
        Ok(PatchSummary {
            format: PATCH_SUMMARY_FORMAT,
            format_version: PATCH_MAP_FORMAT_VERSION,
            source_sha256: self.sha256.clone(),
            facet_count: self.facet_count(),
            area: g.areas.iter().sum(),
            every_facet_in_one_patch: true,
            patches: stats,
        })
    }

    fn allowed(&self, map: &PatchMap, within: Option<&[String]>) -> Result<Vec<bool>, EngineError> {
        match within {
            None => Ok(vec![true; self.facet_count()]),
            Some(names) => {
                let ids: BTreeSet<usize> = names
                    .iter()
                    .map(|n| patch_index(map, n))
                    .collect::<Result<_, _>>()?;
                Ok(map.facet_patch.iter().map(|p| ids.contains(p)).collect())
            }
        }
    }

    /// Move the facets a selection picks (within `target.within`, if given)
    /// into the patch `target.name`, creating it when it is new.
    pub fn select(
        &self,
        map: &PatchMap,
        selection: &Selection,
        target: &Target,
    ) -> Result<(PatchMap, Change), EngineError> {
        self.check(map)?;
        let allowed = self.allowed(map, target.within.as_deref())?;
        let g = &self.geometry;
        let picked = match selection {
            Selection::Plane {
                point,
                normal,
                tolerance,
            } => {
                let normal = unit(*normal, "normal")?;
                let tol = match tolerance {
                    Some(t) if t.is_finite() && *t >= 0.0 => *t,
                    Some(_) => {
                        return Err(err(
                            ErrorCode::InvalidArguments,
                            "tolerance must be finite and not negative",
                        ));
                    }
                    None => {
                        RELATIVE_PLANE_TOLERANCE
                            * self.surface.bounds().extent().max_abs_component()
                    }
                };
                g.on_plane(finite(*point, "point")?, normal, tol)
            }
            Selection::Box { min, max, contain } => {
                let (min, max) = (finite(*min, "min")?, finite(*max, "max")?);
                if min.x > max.x || min.y > max.y || min.z > max.z {
                    return Err(err(
                        ErrorCode::InvalidArguments,
                        "box min must not exceed max",
                    ));
                }
                g.in_box(min, max, matches!(contain, Contain::AllCorners))
            }
            Selection::Normal {
                direction,
                max_angle_deg,
            } => g.facing(unit(*direction, "direction")?, angle(*max_angle_deg)?),
            Selection::Grow {
                seed_facet,
                seed_point,
                feature_angle_deg,
            } => {
                let seed = match (seed_facet, seed_point) {
                    (Some(f), None) if *f < self.facet_count() => *f,
                    (Some(f), None) => {
                        return Err(err(
                            ErrorCode::InvalidArguments,
                            format!(
                                "seed_facet {f} is not below the facet count {}",
                                self.facet_count()
                            ),
                        ));
                    }
                    (None, Some(p)) => g.nearest(finite(*p, "seed_point")?),
                    _ => {
                        return Err(err(
                            ErrorCode::InvalidArguments,
                            "give exactly one of seed_facet and seed_point",
                        ));
                    }
                };
                if !allowed[seed] {
                    return Err(err(
                        ErrorCode::EmptySelection,
                        format!("the seed facet {seed} is not in the patches of `within`"),
                    ));
                }
                g.grow(seed, angle(*feature_angle_deg)?, &allowed)
            }
        };
        let chosen: Vec<usize> = (0..self.facet_count())
            .filter(|&f| picked[f] && allowed[f])
            .collect();
        if chosen.is_empty() {
            return Err(err(
                ErrorCode::EmptySelection,
                "the selection contains no facets",
            ));
        }
        assign(map, &chosen, &target.name, target.role)
    }

    /// Split a patch into its regions: connected across edges whose
    /// feature angle is at most `feature_angle_deg` (all edges when
    /// `None`). Parts are named `names`, or `<patch>_1`, `<patch>_2`, …
    /// in the order of their lowest facet, and keep the patch's role.
    pub fn split(
        &self,
        map: &PatchMap,
        patch: &str,
        feature_angle_deg: Option<f64>,
        names: Option<&[String]>,
    ) -> Result<(PatchMap, Change), EngineError> {
        self.check(map)?;
        let id = patch_index(map, patch)?;
        let members: Vec<bool> = map.facet_patch.iter().map(|&q| q == id).collect();
        let regions = self
            .geometry
            .regions(&members, feature_angle_deg.map(angle).transpose()?);
        if regions.len() < 2 {
            return Err(err(
                ErrorCode::EmptySelection,
                format!("patch {patch} is one region; there is nothing to split"),
            ));
        }
        let names: Vec<String> = match names {
            Some(n) if n.len() == regions.len() => n.to_vec(),
            Some(n) => {
                return Err(err(
                    ErrorCode::InvalidArguments,
                    format!(
                        "patch {patch} splits into {} regions, {} names given",
                        regions.len(),
                        n.len()
                    ),
                ));
            }
            None => (1..=regions.len())
                .map(|k| format!("{patch}_{k}"))
                .collect(),
        };
        let mut unique = BTreeSet::new();
        for name in &names {
            check_name(name)?;
            if !unique.insert(name.as_str())
                || map
                    .patches
                    .iter()
                    .any(|p| &p.name == name && p.name != patch)
            {
                return Err(err(
                    ErrorCode::InvalidPatchName,
                    format!("patch name {name} is used already"),
                ));
            }
        }
        let old = &map.patches[id];
        // a split ends the periodic pair of the patch it splits (BC-04): the
        // pieces and the partner become unspecified, to be set again
        let mut unpaired = Vec::new();
        let role = if old.role == PatchRole::Periodic {
            unpaired.extend(names.iter().cloned());
            PatchRole::Unspecified
        } else {
            old.role
        };
        let mut patches: Vec<PatchDef> = Vec::new();
        let mut index = Vec::with_capacity(map.patches.len());
        for (q, p) in map.patches.iter().enumerate() {
            index.push(patches.len());
            if q == id {
                for name in &names {
                    patches.push(PatchDef {
                        name: name.clone(),
                        role,
                        source_name: old.source_name.clone(),
                        periodic: None,
                    });
                }
            } else {
                let mut p = p.clone();
                if p.periodic
                    .as_ref()
                    .is_some_and(|pairing| pairing.partner == patch)
                {
                    p.periodic = None;
                    p.role = PatchRole::Unspecified;
                    unpaired.push(p.name.clone());
                }
                patches.push(p);
            }
        }
        let mut facet_patch: Vec<usize> = map.facet_patch.iter().map(|&q| index[q]).collect();
        for (k, region) in regions.iter().enumerate() {
            for &f in region {
                facet_patch[f] = index[id] + k;
            }
        }
        let changed = regions[1..].iter().map(Vec::len).sum();
        let new = PatchMap {
            format_version: version_of(&patches, map.resolution).into(),
            patches,
            facet_patch,
            ..map.clone()
        };
        Ok((
            new,
            Change {
                facets_changed: changed,
                created: names,
                removed: vec![patch.to_string()],
                unpaired,
            },
        ))
    }
}

/// Merge patches into one named `name` (one of them or a new name), at
/// the place of the first; its role is `role`, else the first's.
pub fn merge(
    map: &PatchMap,
    patches: &[String],
    name: &str,
    role: Option<PatchRole>,
) -> Result<(PatchMap, Change), EngineError> {
    check_name(name)?;
    if patches.is_empty() {
        return Err(err(
            ErrorCode::InvalidArguments,
            "name at least one patch to merge",
        ));
    }
    let ids: BTreeSet<usize> = patches
        .iter()
        .map(|n| patch_index(map, n))
        .collect::<Result<_, _>>()?;
    if let Some(other) = map
        .patches
        .iter()
        .enumerate()
        .find(|(q, p)| p.name == name && !ids.contains(q))
    {
        return Err(err(
            ErrorCode::InvalidPatchName,
            format!(
                "patch {} exists and is not merged; add it to `patches`",
                other.1.name
            ),
        ));
    }
    if role == Some(PatchRole::Periodic) {
        return Err(err(
            ErrorCode::InvalidArguments,
            format!(
                "patch {name}: a periodic patch needs its partner (patch.set_role with role periodic and partner)"
            ),
        ));
    }
    let first = patch_index(map, &patches[0])?;
    let chosen: Vec<usize> = (0..map.facet_patch.len())
        .filter(|&f| ids.contains(&map.facet_patch[f]))
        .collect();
    // a merge ends the periodic pairs of the patches it takes in (BC-04):
    // their partners, and a merged patch that would keep the role periodic
    // without a partner, become unspecified, to be set again
    let mut unpaired = Vec::new();
    let role = match role {
        Some(r) => r,
        None if map.patches[first].role == PatchRole::Periodic => {
            unpaired.push(name.to_string());
            PatchRole::Unspecified
        }
        None => map.patches[first].role,
    };
    // rebuild: the merged patch sits where the first one was
    let mut defs = Vec::new();
    let mut index = vec![usize::MAX; map.patches.len()];
    let mut target = usize::MAX;
    for (q, p) in map.patches.iter().enumerate() {
        if ids.contains(&q) {
            if q == first {
                target = defs.len();
                defs.push(PatchDef {
                    name: name.to_string(),
                    role,
                    source_name: if ids.len() == 1 {
                        p.source_name.clone()
                    } else {
                        None
                    },
                    periodic: None,
                });
            }
        } else {
            index[q] = defs.len();
            let mut p = p.clone();
            if p.periodic
                .as_ref()
                .is_some_and(|pairing| ids.iter().any(|&m| map.patches[m].name == pairing.partner))
            {
                p.periodic = None;
                p.role = PatchRole::Unspecified;
                unpaired.push(p.name.clone());
            }
            defs.push(p);
        }
    }
    let facet_patch = map
        .facet_patch
        .iter()
        .map(|&q| if ids.contains(&q) { target } else { index[q] })
        .collect();
    let removed: Vec<String> = map
        .patches
        .iter()
        .enumerate()
        .filter(|(q, p)| ids.contains(q) && p.name != name)
        .map(|(_, p)| p.name.clone())
        .collect();
    let created = if map.patches.iter().any(|p| p.name == name) {
        Vec::new()
    } else {
        vec![name.to_string()]
    };
    let facets_changed = chosen
        .iter()
        .filter(|&&f| map.patches[map.facet_patch[f]].name != name)
        .count();
    if facets_changed == 0 && map.patches[first].role == role {
        return Err(err(ErrorCode::EmptySelection, "the merge changes nothing"));
    }
    let format_version = version_of(&defs, map.resolution).into();
    Ok((
        PatchMap {
            format_version,
            patches: defs,
            facet_patch,
            ..map.clone()
        },
        Change {
            facets_changed,
            created,
            removed,
            unpaired,
        },
    ))
}

/// Rename a patch; the new name must be free.
pub fn rename(map: &PatchMap, from: &str, to: &str) -> Result<(PatchMap, Change), EngineError> {
    check_name(to)?;
    let id = patch_index(map, from)?;
    if map.patches.iter().any(|p| p.name == to) {
        return Err(err(
            ErrorCode::InvalidPatchName,
            format!("patch {to} exists; use patch.merge to join patches"),
        ));
    }
    let mut new = map.clone();
    new.patches[id].name = to.to_string();
    // the partner of a periodic patch names it by its new name
    for p in &mut new.patches {
        if let Some(pairing) = &mut p.periodic
            && pairing.partner == from
        {
            pairing.partner = to.to_string();
        }
    }
    Ok((
        new,
        Change {
            facets_changed: 0,
            created: vec![to.to_string()],
            removed: vec![from.to_string()],
            unpaired: Vec::new(),
        },
    ))
}

/// Set the role of a patch (BC-04).
pub fn set_role(
    map: &PatchMap,
    name: &str,
    role: PatchRole,
) -> Result<(PatchMap, Change), EngineError> {
    let id = patch_index(map, name)?;
    if role == PatchRole::Periodic {
        return Err(err(
            ErrorCode::InvalidArguments,
            format!(
                "patch {name}: a periodic patch needs its partner (patch.set_role with role periodic and partner)"
            ),
        ));
    }
    if map.patches[id].role == role {
        return Err(err(
            ErrorCode::EmptySelection,
            format!("patch {name} has this role already"),
        ));
    }
    let mut new = map.clone();
    new.patches[id].role = role;
    // a patch that leaves a periodic pair leaves its partner without one:
    // the partner's role becomes unspecified, to be set again
    let mut unpaired = Vec::new();
    if let Some(old) = new.patches[id].periodic.take()
        && let Ok(o) = patch_index(&new, &old.partner)
    {
        new.patches[o].periodic = None;
        new.patches[o].role = PatchRole::Unspecified;
        unpaired.push(old.partner);
    }
    new.format_version = version_of(&new.patches, new.resolution).into();
    Ok((
        new,
        Change {
            unpaired,
            ..Change::default()
        },
    ))
}

/// What a selection picks.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Selection {
    /// Facets with all corners within `tolerance` of a plane.
    Plane {
        point: [f64; 3],
        normal: [f64; 3],
        tolerance: Option<f64>,
    },
    /// Facets in a closed axis-aligned box.
    Box {
        min: [f64; 3],
        max: [f64; 3],
        contain: Contain,
    },
    /// Facets whose outward normal is within an angle of a direction.
    Normal {
        direction: [f64; 3],
        max_angle_deg: f64,
    },
    /// Feature-angle region growing from a seed facet or the facet nearest
    /// to a point.
    Grow {
        seed_facet: Option<usize>,
        seed_point: Option<[f64; 3]>,
        feature_angle_deg: f64,
    },
}

/// Which facets a box contains.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Contain {
    /// The centroid is in the box.
    #[default]
    Centroid,
    /// All three corners are in the box.
    AllCorners,
}

/// Where selected facets go.
#[derive(Clone, Debug, PartialEq)]
pub struct Target {
    pub name: String,
    /// The role; a new patch without one gets the role its name suggests.
    pub role: Option<PatchRole>,
    /// Only facets of these patches are moved.
    pub within: Option<Vec<String>>,
}

/// What an operation changed.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Change {
    pub facets_changed: usize,
    /// Patches the operation created.
    pub created: Vec<String>,
    /// Patches that no longer exist (emptied, merged, split or renamed).
    pub removed: Vec<String>,
    /// Patches that lost their periodic partner and whose role is now
    /// unspecified.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub unpaired: Vec<String>,
}

/// The evidence of a patch map (`koflcraft.patch-summary`, BC-03 evidence
/// for agents, BC-06 check).
#[derive(Clone, Debug, Serialize)]
pub struct PatchSummary {
    pub format: &'static str,
    pub format_version: &'static str,
    pub source_sha256: String,
    pub facet_count: usize,
    pub area: f64,
    /// BC-06: every facet belongs to exactly one patch (the map was checked).
    pub every_facet_in_one_patch: bool,
    pub patches: Vec<PatchStats>,
}

/// Geometric evidence of one patch.
#[derive(Clone, Debug, Serialize)]
pub struct PatchStats {
    pub name: String,
    pub role: PatchRole,
    /// The FoehnCraft boundary-condition type the role maps to.
    pub foehncraft_type: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source_name: Option<String>,
    /// The partner and the motion of a periodic patch.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub periodic: Option<Pairing>,
    pub facets: usize,
    pub area: f64,
    /// Area-weighted mean outward normal; `null` when the normals cancel.
    pub normal: Option<[f64; 3]>,
    /// Largest angle between a facet normal and the mean (0 for a plane).
    pub max_normal_deviation_deg: f64,
    /// `[min, max]` of the patch's corners.
    pub bounds: Option<[[f64; 3]; 2]>,
    /// Edge-connected regions of the patch.
    pub regions: usize,
    /// Patches that share an edge with this one.
    pub neighbours: Vec<String>,
}

/// Check that a patch name is a FoehnCraft boundary name: 1 to 64 ASCII
/// letters, digits, `_` or `-` (FC-04).
pub fn check_name(name: &str) -> Result<(), EngineError> {
    if name.is_empty() || name.len() > MAX_NAME_LEN || handoff_name(name) != name {
        return Err(err(
            ErrorCode::InvalidPatchName,
            format!(
                "patch name {name:?} must be 1 to {MAX_NAME_LEN} ASCII letters, digits, `_` or `-`"
            ),
        ));
    }
    Ok(())
}

fn patch_index(map: &PatchMap, name: &str) -> Result<usize, EngineError> {
    map.patches
        .iter()
        .position(|p| p.name == name)
        .ok_or_else(|| {
            let known: Vec<&str> = map.patches.iter().map(|p| p.name.as_str()).collect();
            err(
                ErrorCode::UnknownPatch,
                format!("no patch {name}; the map has {}", known.join(", ")),
            )
        })
}

/// Move `chosen` facets into the patch `name`; drop patches left empty.
fn assign(
    map: &PatchMap,
    chosen: &[usize],
    name: &str,
    role: Option<PatchRole>,
) -> Result<(PatchMap, Change), EngineError> {
    check_name(name)?;
    if role == Some(PatchRole::Periodic) {
        return Err(err(
            ErrorCode::InvalidArguments,
            format!(
                "patch {name}: a periodic patch needs its partner (patch.set_role with role periodic and partner)"
            ),
        ));
    }
    let mut patches = map.patches.clone();
    let mut created = Vec::new();
    let target = match patches.iter().position(|p| p.name == name) {
        Some(t) => t,
        None => {
            patches.push(PatchDef {
                name: name.to_string(),
                role: role.unwrap_or_else(|| PatchRole::from_name(name)),
                source_name: None,
                periodic: None,
            });
            created.push(name.to_string());
            patches.len() - 1
        }
    };
    let role_changed = role.is_some_and(|r| patches[target].role != r);
    if let Some(r) = role {
        patches[target].role = r;
    }
    let mut facet_patch = map.facet_patch.clone();
    let mut changed = 0;
    let mut touched = BTreeSet::new();
    for &f in chosen {
        if facet_patch[f] != target {
            touched.insert(facet_patch[f]);
            facet_patch[f] = target;
            changed += 1;
        }
    }
    if changed > 0 || role_changed {
        touched.insert(target);
    }
    if changed == 0 && !role_changed {
        return Err(err(
            ErrorCode::EmptySelection,
            format!("every selected facet is in patch {name} already"),
        ));
    }
    // drop the patches the move emptied, keeping the order of the rest
    let mut count = vec![0usize; patches.len()];
    for &p in &facet_patch {
        count[p] += 1;
    }
    let mut index = vec![usize::MAX; patches.len()];
    let mut kept = Vec::new();
    let mut removed = Vec::new();
    for (q, p) in patches.into_iter().enumerate() {
        if count[q] == 0 {
            removed.push(p.name);
        } else {
            index[q] = kept.len();
            kept.push(p);
        }
    }
    let facet_patch = facet_patch.into_iter().map(|q| index[q]).collect();
    // a move that changes the facets or the role of a periodic patch ends
    // its pair (BC-04): both sides lose their partner, and a side whose
    // role the move did not set becomes unspecified, to be set again
    let touched: BTreeSet<&str> = touched
        .iter()
        .map(|&q| map.patches.get(q).map_or(name, |p| p.name.as_str()))
        .collect();
    let mut unpaired = Vec::new();
    for p in &mut kept {
        let ends = p.periodic.as_ref().is_some_and(|pairing| {
            touched.contains(p.name.as_str()) || touched.contains(pairing.partner.as_str())
        });
        if ends {
            p.periodic = None;
            if p.name == name && role.is_some() {
                continue;
            }
            p.role = PatchRole::Unspecified;
            unpaired.push(p.name.clone());
        }
    }
    let format_version = version_of(&kept, map.resolution).into();
    Ok((
        PatchMap {
            format_version,
            patches: kept,
            facet_patch,
            ..map.clone()
        },
        Change {
            facets_changed: changed,
            created,
            removed,
            unpaired,
        },
    ))
}

fn finite(p: [f64; 3], what: &str) -> Result<Vec3, EngineError> {
    let v = vector(p);
    if v.is_finite() {
        Ok(v)
    } else {
        Err(err(
            ErrorCode::InvalidArguments,
            format!("{what} must be finite"),
        ))
    }
}

fn unit(p: [f64; 3], what: &str) -> Result<Vec3, EngineError> {
    let v = finite(p, what)?;
    let length = v.length();
    if length > 0.0 && length.is_normal() {
        Ok(v / length)
    } else {
        Err(err(
            ErrorCode::InvalidArguments,
            format!("{what} must not be zero"),
        ))
    }
}

fn angle(degrees: f64) -> Result<f64, EngineError> {
    if degrees.is_finite() && (0.0..=180.0).contains(&degrees) {
        Ok(degrees.to_radians())
    } else {
        Err(err(
            ErrorCode::InvalidArguments,
            "angles are degrees from 0 to 180",
        ))
    }
}
