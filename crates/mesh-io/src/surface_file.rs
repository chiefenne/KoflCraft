//! MurmelCraft's surface file: a closed surface and its boundary patches
//! in one VTKHDF PolyData file (`.vtkhdf`), the working file of
//! MurmelCraft's patch editor.
//!
//! The format is MurmelCraft's, described in its `docs/surface-file.md`
//! (<https://github.com/chiefenne/MurmelCraft/blob/main/docs/surface-file.md>),
//! format `murmelcraft_surface` 1.x, on VTK's "VTKHDF File Format"
//! (PolyData, version 2.4). KoflCraft reads it with its own HDF5 reader
//! ([`crate::hdf5_read`]) and checks it against a file MurmelCraft wrote
//! (`test-fixtures/tjunction/`), so the two programs share the format,
//! not code. Read here:
//!
//! - `/VTKHDF` attributes `Type` (`PolyData`), `murmelcraft_surface`
//!   (major version 1), and the source STL's `stl_sha256`, `stl_name`,
//!   `stl_format` when present;
//! - `NumberOfPoints`, `Points [n, 3]`;
//! - `Polygons`: `NumberOfCells`, `NumberOfConnectivityIds`, `Offsets`,
//!   `Connectivity`, one partition of triangles in the STL's facet order;
//! - `CellData/patch`, the patch of each facet;
//! - `FieldData/patch_names`, `patch_roles` (`""` for unspecified) and
//!   `patch_source_names` (`""` when the name is the source's).

use std::collections::BTreeSet;

use crate::handoff::{Patch, PatchRole, handoff_name};
use crate::hdf5_read::{H5, H5Error};

/// The major version of `murmelcraft_surface` this reader takes.
pub const MAJOR_VERSION: &str = "1";
/// Longest patch name (as in a KoflCraft patch map).
const MAX_NAME_LEN: usize = 64;

/// A surface file, read and checked.
#[derive(Clone, Debug)]
pub struct SurfaceFile {
    /// `murmelcraft_surface`, such as `1.0`.
    pub format_version: String,
    /// The MurmelCraft version that wrote the file, when recorded.
    pub writer_version: Option<String>,
    /// SHA-256 of the STL the surface came from, when recorded.
    pub stl_sha256: Option<String>,
    pub stl_name: Option<String>,
    pub stl_format: Option<String>,
    pub points: Vec<[f64; 3]>,
    /// Corner indices of each facet, wound outward, in the STL's order.
    pub triangles: Vec<[usize; 3]>,
    /// The index into `patches` of each facet.
    pub facet_patch: Vec<usize>,
    pub patches: Vec<Patch>,
}

/// Why a surface file cannot be used, with a hint for the person.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SurfaceFileError(pub String);

impl std::fmt::Display for SurfaceFileError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for SurfaceFileError {}

fn fail<T>(m: impl Into<String>) -> Result<T, SurfaceFileError> {
    Err(SurfaceFileError(m.into()))
}

const RESAVE: &str =
    "Open the STL in MurmelCraft, define the patches and save the surface file again.";

impl From<H5Error> for SurfaceFileError {
    fn from(e: H5Error) -> Self {
        SurfaceFileError(format!(
            "the surface file is damaged or not MurmelCraft's: {e}. {RESAVE}"
        ))
    }
}

/// Whether `data` starts like an HDF5 file (a surface file), as opposed
/// to an STL.
pub fn is_hdf5(data: &[u8]) -> bool {
    data.starts_with(b"\x89HDF\r\n\x1a\n")
}

/// Read and check the surface file in `data`.
pub fn read(data: &[u8]) -> Result<SurfaceFile, SurfaceFileError> {
    let h = H5::new(data)?;
    if !h.has("/VTKHDF") {
        return fail(format!(
            "the file has no /VTKHDF group, so it is not a VTKHDF surface. {RESAVE}"
        ));
    }
    let root = h.object("/VTKHDF")?;
    let text = |key: &str| -> Result<Option<String>, SurfaceFileError> {
        match root.attributes.get(key) {
            None => Ok(None),
            Some(v) => Ok(h.strings(v)?.into_iter().next()),
        }
    };
    if text("Type")?.as_deref() != Some("PolyData") {
        return fail(format!(
            "the file is a VTKHDF file but not PolyData (a surface). {RESAVE}"
        ));
    }
    let Some(format_version) = text("murmelcraft_surface")? else {
        return fail(format!(
            "the file is not a MurmelCraft surface file (no murmelcraft_surface attribute). {RESAVE}"
        ));
    };
    let major = format_version.split('.').next().unwrap_or("");
    if major != MAJOR_VERSION {
        return fail(format!(
            "the file is surface format {format_version}; this KoflCraft reads {MAJOR_VERSION}.x. Update KoflCraft (kraxn update)."
        ));
    }
    let one = |path: &str| -> Result<i64, SurfaceFileError> {
        let v = h.ints(&h.dataset(path)?)?;
        match v.as_slice() {
            [x] => Ok(*x),
            _ => fail(format!(
                "{path} has {} entries; KoflCraft reads a surface file of one partition. {RESAVE}",
                v.len()
            )),
        }
    };
    let n = one("/VTKHDF/NumberOfPoints")?;
    let pts = h.dataset("/VTKHDF/Points")?;
    if pts.shape.len() != 2 || pts.shape[1] != 3 || pts.shape[0] as i64 != n {
        return fail(format!(
            "Points has shape {:?}, but NumberOfPoints is {n}. {RESAVE}",
            pts.shape
        ));
    }
    let xyz = h.floats(&pts)?;
    let points: Vec<[f64; 3]> = xyz.as_chunks::<3>().0.to_vec();
    if let Some(i) = points.iter().position(|p| p.iter().any(|v| !v.is_finite())) {
        return fail(format!("point {i} is not a finite number. {RESAVE}"));
    }
    for other in ["Strips", "Lines", "Vertices"] {
        let path = format!("/VTKHDF/{other}/NumberOfCells");
        if h.has(&path) && one(&path)? != 0 {
            return fail(format!(
                "the surface has {other} cells; a KoflCraft surface is triangles only. {RESAVE}"
            ));
        }
    }
    let m = one("/VTKHDF/Polygons/NumberOfCells")?;
    let ids = one("/VTKHDF/Polygons/NumberOfConnectivityIds")?;
    let offsets = h.ints(&h.dataset("/VTKHDF/Polygons/Offsets")?)?;
    let conn = h.ints(&h.dataset("/VTKHDF/Polygons/Connectivity")?)?;
    if m <= 0 {
        return fail(format!("the surface has no facets. {RESAVE}"));
    }
    if offsets.len() as i64 != m + 1 || conn.len() as i64 != ids || offsets.last() != Some(&ids) {
        return fail(format!(
            "the polygon arrays disagree: {m} cells, {} offsets, {ids} connectivity ids declared, {} stored. {RESAVE}",
            offsets.len(),
            conn.len()
        ));
    }
    let mut triangles = Vec::with_capacity(m as usize);
    for (f, w) in offsets.windows(2).enumerate() {
        if w[0] < 0 || w[1] - w[0] != 3 {
            return fail(format!(
                "facet {f} has {} corners; a surface file holds triangles only. {RESAVE}",
                w[1] - w[0]
            ));
        }
        let s = w[0] as usize;
        let mut t = [0usize; 3];
        for k in 0..3 {
            let v = conn[s + k];
            if v < 0 || v >= n {
                return fail(format!(
                    "facet {f} names point {v}; the file has {n} points. {RESAVE}"
                ));
            }
            t[k] = v as usize;
        }
        triangles.push(t);
    }
    let field = |name: &str| -> Result<Option<Vec<String>>, SurfaceFileError> {
        let path = format!("/VTKHDF/FieldData/{name}");
        if h.has(&path) {
            Ok(Some(h.strings(&h.dataset(&path)?)?))
        } else {
            Ok(None)
        }
    };
    let names = field("patch_names")?.unwrap_or_else(|| vec!["surface".into()]);
    let k = names.len();
    let roles = field("patch_roles")?.unwrap_or_else(|| vec![String::new(); k]);
    let sources = field("patch_source_names")?.unwrap_or_else(|| vec![String::new(); k]);
    if roles.len() != k || sources.len() != k {
        return fail(format!(
            "the file names {k} patches but has {} roles and {} source names. {RESAVE}",
            roles.len(),
            sources.len()
        ));
    }
    let facet_patch: Vec<usize> = if h.has("/VTKHDF/CellData/patch") {
        let p = h.ints(&h.dataset("/VTKHDF/CellData/patch")?)?;
        if p.len() as i64 != m {
            return fail(format!(
                "CellData/patch has {} entries for {m} facets. {RESAVE}",
                p.len()
            ));
        }
        if let Some((f, v)) = p
            .iter()
            .enumerate()
            .find(|(_, v)| **v < 0 || **v as usize >= k)
        {
            return fail(format!(
                "facet {f} is in patch {v}, but the file names {k} patches. {RESAVE}"
            ));
        }
        p.into_iter().map(|v| v as usize).collect()
    } else if k == 1 {
        vec![0; m as usize]
    } else {
        return fail(format!(
            "the file names {k} patches but has no CellData/patch. {RESAVE}"
        ));
    };
    let mut seen = BTreeSet::new();
    let mut patches = Vec::with_capacity(k);
    for ((name, role), source) in names.iter().zip(&roles).zip(&sources) {
        if name.is_empty() || name.len() > MAX_NAME_LEN || handoff_name(name) != *name {
            return fail(format!(
                "patch name {name:?} is not a boundary name (1 to 64 ASCII letters, digits, _ and -). Rename it in MurmelCraft."
            ));
        }
        if !seen.insert(name.clone()) {
            return fail(format!(
                "two patches are named {name:?}. Rename one in MurmelCraft."
            ));
        }
        let role = match role.as_str() {
            "" | "unspecified" => PatchRole::Unspecified,
            "wall" => PatchRole::Wall,
            "inlet" => PatchRole::Inlet,
            "outlet" => PatchRole::Outlet,
            "symmetry" => PatchRole::Symmetry,
            "interface" => PatchRole::Interface,
            other => {
                return fail(format!(
                    "patch {name} has the role {other:?}, which KoflCraft does not know. Set wall, inlet, outlet, symmetry or interface in MurmelCraft."
                ));
            }
        };
        patches.push(Patch {
            name: name.clone(),
            source_name: (!source.is_empty() && source != name).then(|| source.clone()),
            role,
        });
    }
    // Patches without facets are dropped, as a patch map has none.
    let mut used = vec![false; k];
    for &p in &facet_patch {
        used[p] = true;
    }
    let mut renumber = vec![usize::MAX; k];
    let mut kept = Vec::new();
    for (i, p) in patches.into_iter().enumerate() {
        if used[i] {
            renumber[i] = kept.len();
            kept.push(p);
        }
    }
    let facet_patch = facet_patch.into_iter().map(|p| renumber[p]).collect();
    Ok(SurfaceFile {
        format_version,
        writer_version: text("murmelcraft_version")?,
        stl_sha256: text("stl_sha256")?,
        stl_name: text("stl_name")?,
        stl_format: text("stl_format")?,
        points,
        triangles,
        facet_patch,
        patches: kept,
    })
}
