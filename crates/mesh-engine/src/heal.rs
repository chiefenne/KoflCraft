//! Broken surfaces: what is wrong with an STL or a surface file, its
//! repair, and the repair `kofl mesh` does before it meshes (BS-35,
//! HEAL-13 to HEAL-15). The checks and repairs are those of the shared
//! crate `mesh-features`; this module is the file around them.
//!
//! The mesher asks for one closed shell wound outward
//! ([`crate::surface::import_closed_at`]). A surface that is one is meshed
//! exactly as it is. One that is not gets the safe repairs
//! ([`Healing::safe`]), and when they make it one it is meshed healed, with
//! the list of what was done; otherwise nothing is meshed and the whole
//! list of what is wrong comes back.

use mesh_features::{
    HealItem, HealKind, HealLog, HealOptions, HealReport, Healing, HealingError, Repair,
};
use mesh_geometry::{StlOptions, import_stl_facets};
use mesh_io::handoff::{Patch, PatchRole, patches_from_names};
use mesh_io::surface_file::SurfaceFile;
use serde_json::{Value, json};

use crate::artifact::sha256;
use crate::patches::PatchMap;
use crate::{EngineError, ErrorCode};

pub use mesh_features::Repair as HealRepair;

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

fn refused(e: HealingError) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, e)
}

/// The numbers a check is judged with; `None` for the defaults of the
/// shared crate (the box diagonal over 50, and a millionth of it).
#[derive(Clone, Copy, Debug, Default)]
pub struct Sizes {
    pub cell_size: Option<f64>,
    pub weld_tol: Option<f64>,
}

impl Sizes {
    fn options(&self) -> HealOptions<'static> {
        HealOptions {
            cell_size: self.cell_size,
            weld_tol: self.weld_tol,
            ..HealOptions::default()
        }
    }
}

/// A surface read without asking that it is closed.
pub struct Broken {
    file: SurfaceFile,
    /// The digest of the surface it was read from.
    digest: String,
    healing: Healing,
    /// The patch of each input triangle.
    patch: Vec<u32>,
}

/// Whether the checks take `data`: an STL or a surface file.
pub fn takes(data: &[u8]) -> bool {
    crate::surface::is_surface_file(data) || !crate::step_input::is_step(data)
}

/// Read an STL or a surface file, broken or not. The patches come from
/// `patches`, else from the surface file or the STL's solid names.
pub fn open(data: &[u8], patches: Option<&PatchMap>) -> Result<Broken, EngineError> {
    if !takes(data) {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "the checks for broken surfaces read an STL or a surface file (.vtkhdf), and this is a STEP file",
        ));
    }
    let (mut file, digest) = if crate::surface::is_surface_file(data) {
        let file = crate::surface::read_surface_file(data)?;
        let digest = crate::surface::file_digest(&file);
        (file, digest)
    } else {
        let (points, triangles, names) =
            import_stl_facets(data, StlOptions::default()).map_err(invalid)?;
        if triangles.is_empty() {
            return Err(invalid("the STL holds no triangles"));
        }
        let file = SurfaceFile {
            format_version: "1.0".into(),
            writer_version: None,
            stl_sha256: None,
            stl_name: None,
            stl_format: None,
            units: None,
            points: points.iter().map(|p| [p.x, p.y, p.z]).collect(),
            facet_patch: triangles.iter().map(|t| t.patch.0).collect(),
            triangles: triangles.iter().map(|t| t.vertices).collect(),
            patches: patches_from_names(&names),
            patch_colors: None,
            features: None,
            heal_log: None,
        };
        (file, sha256(data))
    };
    if let Some(map) = patches {
        if map.facet_count != file.triangles.len()
            || map.facet_patch.len() != file.triangles.len()
            || map.source_sha256 != digest
            || map.facet_patch.iter().any(|&p| p >= map.patches.len())
        {
            return Err(EngineError::new(
                ErrorCode::InvalidPatchMap,
                "the patch map belongs to another surface (its digest or facet count differs)",
            ));
        }
        file.facet_patch = map.facet_patch.clone();
        file.patches = (map.patches.iter())
            .map(|p| Patch {
                name: p.name.clone(),
                source_name: p.source_name.clone(),
                role: p.role,
            })
            .collect();
        file.patch_colors = None;
    }
    let triangles = file
        .triangles
        .iter()
        .map(|t| {
            let mut out = [0u32; 3];
            for (o, &v) in out.iter_mut().zip(t) {
                *o = u32::try_from(v).map_err(|_| invalid("the surface has too many points"))?;
            }
            Ok(out)
        })
        .collect::<Result<Vec<_>, EngineError>>()?;
    let mut healing = Healing::new(&file.points, &triangles).map_err(refused)?;
    // repairs of an earlier run stay in the log
    healing.log = match file.heal_log.as_deref() {
        Some(text) => serde_json::from_str(text).map_err(|e| {
            invalid(format!(
                "the heal_log of the surface file cannot be read: {e}"
            ))
        })?,
        None => HealLog {
            source: Some(digest.clone()),
            entries: Vec::new(),
        },
    };
    let patch = file.facet_patch.iter().map(|&p| p as u32).collect();
    Ok(Broken {
        file,
        digest,
        healing,
        patch,
    })
}

impl Broken {
    fn openings_from(&self) -> u32 {
        self.file.patches.len() as u32
    }

    /// What is wrong with the surface as it is now.
    pub fn check(&self, sizes: &Sizes) -> Result<HealReport, EngineError> {
        let patches: Vec<i32> = self
            .healing
            .patches(&self.patch, self.openings_from())
            .into_iter()
            .map(|p| p as i32)
            .collect();
        // one patch over a whole surface is no opening
        if self.file.patches.len() > 1 {
            return self
                .healing
                .check_with(&patches, &sizes.options())
                .map_err(refused);
        }
        self.healing.check(&sizes.options()).map_err(refused)
    }

    /// The safe repairs ([`Healing::safe`]); how many were done.
    pub fn safe(&mut self, sizes: &Sizes) -> Result<usize, EngineError> {
        self.healing.safe(&sizes.options()).map_err(refused)
    }

    /// Every default repair ([`Healing::all`]); how many were done.
    pub fn all(&mut self, sizes: &Sizes) -> Result<usize, EngineError> {
        self.healing.all(&sizes.options()).map_err(refused)
    }

    /// One repair on chosen items of [`Self::check`] ([`Healing::apply`]).
    pub fn apply(
        &mut self,
        items: &[u32],
        repair: Option<Repair>,
        sizes: &Sizes,
    ) -> Result<(), EngineError> {
        let report = self.check(sizes)?;
        self.healing
            .apply_to(&report, items, repair, true, &sizes.options())
            .map_err(refused)
    }

    /// The repairs done, those of earlier runs first.
    pub fn log(&self) -> &HealLog {
        &self.healing.log
    }

    /// Points and triangles now.
    pub fn counts(&self) -> [usize; 2] {
        [self.healing.points.len(), self.healing.triangles.len()]
    }

    /// The surface as it is now, as a surface file: each triangle in the
    /// patch it came from, each opening closed flat a patch without a role
    /// (`opening`, `opening_2`, ...), the log with it. Feature lines are left
    /// out once a repair changed the triangles they were found on.
    pub fn file(&self) -> Result<SurfaceFile, EngineError> {
        let h = &self.healing;
        let unchanged = h.source.len() == self.patch.len()
            && h.points.len() == self.file.points.len()
            && h.log.entries.is_empty();
        let mut patches = self.file.patches.clone();
        let mut colors = self.file.patch_colors.clone();
        for _ in 0..h.openings() {
            let name = (1..)
                .map(|n| match n {
                    1 => "opening".to_string(),
                    n => format!("opening_{n}"),
                })
                .find(|n| patches.iter().all(|p| p.name != *n))
                .unwrap_or_default();
            patches.push(Patch {
                name,
                source_name: None,
                role: PatchRole::Unspecified,
            });
            if let Some(c) = &mut colors {
                c.push(String::new());
            }
        }
        // a patch whose triangles all went is dropped
        let of = h.patches(&self.patch, self.openings_from());
        let mut used = vec![false; patches.len()];
        for &p in &of {
            used[p as usize] = true;
        }
        let mut new = vec![0usize; patches.len()];
        let mut n = 0;
        for (k, &u) in used.iter().enumerate() {
            new[k] = n;
            n += usize::from(u);
        }
        let keep = |k: &usize| used[*k];
        let colors = colors.map(|c| {
            (0..c.len())
                .filter(keep)
                .map(|k| c[k].clone())
                .collect::<Vec<_>>()
        });
        Ok(SurfaceFile {
            format_version: self.file.format_version.clone(),
            writer_version: self.file.writer_version.clone(),
            // named by its own points and triangles: a patch map or a
            // partition of the broken surface does not fit it
            stl_sha256: unchanged.then(|| self.digest.clone()),
            stl_name: self.file.stl_name.clone(),
            stl_format: self.file.stl_format.clone(),
            units: self.file.units,
            points: h.points.clone(),
            triangles: (h.triangles.iter())
                .map(|t| t.map(|v| v as usize))
                .collect(),
            facet_patch: of.iter().map(|&p| new[p as usize]).collect(),
            patches: (0..patches.len())
                .filter(keep)
                .map(|k| patches[k].clone())
                .collect(),
            patch_colors: colors,
            features: if unchanged {
                self.file.features.clone()
            } else {
                None
            },
            heal_log: if h.log.entries.is_empty() {
                None
            } else {
                Some(
                    serde_json::to_string(&h.log)
                        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?,
                )
            },
        })
    }

    /// The surface as it is now, as an ASCII STL with a solid per patch
    /// (coordinates in full, so equal points stay equal).
    pub fn stl(&self) -> Result<Vec<u8>, EngineError> {
        use std::fmt::Write;
        let file = self.file()?;
        let mut out = String::with_capacity(260 * file.triangles.len());
        for (k, patch) in file.patches.iter().enumerate() {
            let _ = writeln!(out, "solid {}", patch.name);
            for (t, _) in (file.triangles.iter().zip(&file.facet_patch)).filter(|(_, p)| **p == k) {
                out.push_str("facet normal 0 0 0\nouter loop\n");
                for &v in t {
                    let [x, y, z] = file.points[v];
                    let _ = writeln!(out, "vertex {x:?} {y:?} {z:?}");
                }
                out.push_str("endloop\nendfacet\n");
            }
            let _ = writeln!(out, "endsolid {}", patch.name);
        }
        Ok(out.into_bytes())
    }
}

/// The items listed at most in one answer; the rest is counted.
const LISTED: usize = 200;

fn item_json(i: &HealItem) -> Value {
    json!({
        "number": i.number,
        "code": i.code(),
        "kind": i.kind,
        "what": i.words(),
        "size": i.size,
        "at": i.at,
        "bounds": i.bounds,
        "triangles": i.triangles.len(),
        "stops_mesh": i.stops_mesh,
        "repair": i.default_option,
        "choices": i.choices(),
    })
}

/// A report as JSON: a count per kind and the items, those that stop the
/// mesh first, at most `limit` of them (200 by default).
pub fn listing(report: &HealReport, limit: Option<usize>) -> Value {
    let limit = limit.unwrap_or(LISTED);
    let kinds: Vec<Value> = HealKind::ALL
        .into_iter()
        .filter(|k| !report.list(*k).is_empty())
        .map(|k| {
            let l = report.list(k);
            json!({"code": k.code(), "kind": k, "items": l.len(),
                   "stops_mesh": l.iter().any(|i| i.stops_mesh)})
        })
        .collect();
    let mut items: Vec<&HealItem> = report.items().collect();
    items.sort_by_key(|i| (!i.stops_mesh, i.number));
    let left = items.len().saturating_sub(limit);
    items.truncate(limit);
    json!({
        "points": report.points,
        "triangles": report.triangles,
        "weld_tol": report.weld_tol,
        "cell_size": report.cell_size,
        "stops_mesh": report.stops_mesh(),
        "kinds": kinds,
        "items": items.into_iter().map(item_json).collect::<Vec<_>>(),
        "items_not_listed": left,
    })
}

/// A log as JSON, each repair with its words.
pub fn log_json(log: &HealLog) -> Value {
    json!(
        log.entries
            .iter()
            .map(|e| {
                json!({"step": e.step, "repair": e.repair, "kind": e.kind, "what": e.words(),
                       "points": e.points, "triangles": e.triangles, "by_hand": e.by_hand})
            })
            .collect::<Vec<_>>()
    )
}

/// The first lines of a report in words, for a message: what stops the
/// mesh first, a line a kind.
pub fn in_words(report: &HealReport) -> String {
    let mut lines = Vec::new();
    for stops in [true, false] {
        for k in HealKind::ALL {
            let l = report.list(k);
            let Some(first) = l.iter().find(|i| i.stops_mesh == stops) else {
                continue;
            };
            if !stops && l.iter().any(|i| i.stops_mesh) {
                continue;
            }
            let words = first.words();
            let words = words
                .strip_suffix(" The mesh cannot be made until it is repaired.")
                .unwrap_or(&words);
            let [x, y, z] = first.at;
            lines.push(match l.len() {
                1 => format!("{} at ({x:.6}, {y:.6}, {z:.6}): {words}", k.code()),
                n => format!(
                    "{} in {n} places, the first at ({x:.6}, {y:.6}, {z:.6}): {words}",
                    k.code()
                ),
            });
        }
    }
    lines.join("\n")
}

/// What a surface needs before it is meshed.
pub enum ForMesh {
    /// Nothing: it is one closed shell wound outward.
    AsItIs,
    /// The safe repairs made it one: the healed surface file, and what was
    /// done.
    Healed { file: Vec<u8>, log: Value },
    /// The safe repairs are not enough: what is left, and why the mesher
    /// refuses it.
    Refused {
        report: Box<HealReport>,
        why: String,
        /// Whether every default repair together would.
        all_would_do: bool,
    },
}

/// The surface `kofl mesh` meshes for `data` (BS-35).
pub fn for_mesh(data: &[u8], patches: Option<&PatchMap>) -> Result<ForMesh, EngineError> {
    if !takes(data) {
        return Ok(ForMesh::AsItIs);
    }
    let Err(first) = crate::surface::import_closed(data, None) else {
        return Ok(ForMesh::AsItIs);
    };
    // a file that cannot be read at all is no broken surface
    let Ok(mut broken) = open(data, patches) else {
        // the reader's own words, unless it is the map that is wrong
        return match open(data, None) {
            Err(_) => Err(first),
            Ok(_) => open(data, patches).map(|_| ForMesh::AsItIs),
        };
    };
    let sizes = Sizes::default();
    let done = broken.safe(&sizes)?;
    if done > 0 {
        let file = crate::features::to_bytes(&broken.file()?)?;
        if crate::surface::import_closed(&file, None).is_ok() {
            return Ok(ForMesh::Healed {
                file,
                log: log_json(broken.log()),
            });
        }
    }
    // the list is of the surface as it came: its numbers are those of
    // heal.check, and the safe repairs are part of what is to do
    let whole = open(data, patches)?;
    broken.all(&sizes)?;
    let file = crate::features::to_bytes(&broken.file()?)?;
    Ok(ForMesh::Refused {
        report: Box::new(whole.check(&sizes)?),
        why: first.message,
        all_would_do: crate::surface::import_closed(&file, None).is_ok(),
    })
}

/// Places where a closed surface crosses itself, in words; `None` when it
/// does not (or is no surface of triangles). The mesher takes such a
/// surface, for its wall is made anew at the cell size and small
/// crossings of the triangles go; large ones do not.
pub fn crossings(data: &[u8]) -> Option<String> {
    if !takes(data) {
        return None;
    }
    let report = open(data, None).ok()?.check(&Sizes::default()).ok()?;
    let l = &report.self_intersections;
    let [x, y, z] = l.first()?.at;
    Some(format!(
        "the surface crosses itself in {} place{}, the first at ({x:.6}, {y:.6}, {z:.6})",
        l.len(),
        if l.len() == 1 { "" } else { "s" }
    ))
}
