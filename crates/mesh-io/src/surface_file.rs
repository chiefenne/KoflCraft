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
//!   `stl_format` when present, the unit of the points (`length_unit`: `mm`,
//!   `cm`, `m` or `in`) and `step_sha256` of a surface cut from a STEP file,
//!   which is in metres;
//! - `NumberOfPoints`, `Points [n, 3]`;
//! - `Polygons`: `NumberOfCells`, `NumberOfConnectivityIds`, `Offsets`,
//!   `Connectivity`, one partition of triangles in the STL's facet order;
//! - `CellData/patch`, the patch of each facet;
//! - `FieldData/patch_names`, `patch_roles` (`""` for unspecified) and
//!   `patch_source_names` (`""` when the name is the source's),
//!   `patch_colors` (kept for a file written again).
//!
//! Format 1.1 adds the feature lines (requirements FE-07), read and
//! written here ([`FeatureLines`], [`write`]):
//!
//! - `Lines`: one polyline per feature line through the surface's point
//!   numbers (a closed line repeats its first point);
//! - the cell arrays then cover the lines first, then the facets, as VTK
//!   orders the cells of a PolyData: `patch` is -1 on a line;
//!   `edge_class` (i8: 0 unmarked, 1 keep, 2 relax; -1 on a facet),
//!   `edge_origin` (i8: 0 automatic, 1 by hand; -1 on a facet) and
//!   `edge_reason` (i16, the reason code; -1 on a facet);
//! - `FieldData/feature_settings` and `small_features`: one JSON string
//!   each.
//!
//! A healed surface of either version holds `FieldData/heal_log`, the
//! repairs done on it as one JSON string (HEAL-08, HEAL-14).

use std::collections::BTreeSet;

use mesh_core::units::Units;

use crate::handoff::{Patch, PatchRole, handoff_name};
use crate::hdf5::{Element, H5File};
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
    /// The unit of the points: `length_unit` where the file says it, metres
    /// for a surface cut from a STEP file (`step_sha256`), else unsaid: then
    /// millimetres are taken, as for the STL it came from.
    pub units: Option<Units>,
    pub points: Vec<[f64; 3]>,
    /// Corner indices of each facet, wound outward, in the STL's order.
    pub triangles: Vec<[usize; 3]>,
    /// The index into `patches` of each facet.
    pub facet_patch: Vec<usize>,
    pub patches: Vec<Patch>,
    /// Each patch's colour (`#RRGGBB`, `""` for none), when recorded.
    pub patch_colors: Option<Vec<String>>,
    /// The feature lines of a 1.1 file.
    pub features: Option<FeatureLines>,
    /// The repairs done on the surface (JSON, HEAL-08), when recorded.
    pub heal_log: Option<String>,
}

/// The feature lines of a surface file 1.1 (FE-07), as stored.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FeatureLines {
    /// The points along each line; a closed line repeats its first.
    pub lines: Vec<Vec<usize>>,
    /// 0 unmarked, 1 keep, 2 relax.
    pub class: Vec<i8>,
    /// 0 automatic, 1 by hand.
    pub origin: Vec<i8>,
    /// The reason code of the class.
    pub reason: Vec<i16>,
    /// The settings of detection and proposal (JSON), `""` for none.
    pub settings: String,
    /// The small features with their actions (JSON), `""` for none.
    pub small_features: String,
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
    for other in ["Strips", "Vertices"] {
        let path = format!("/VTKHDF/{other}/NumberOfCells");
        if h.has(&path) && one(&path)? != 0 {
            return fail(format!(
                "the surface has {other} cells; a KoflCraft surface holds triangles and feature lines only. {RESAVE}"
            ));
        }
    }
    // feature lines (format 1.1): polylines through the points
    let mut lines: Vec<Vec<usize>> = Vec::new();
    if h.has("/VTKHDF/Lines/NumberOfCells") && one("/VTKHDF/Lines/NumberOfCells")? != 0 {
        let count = one("/VTKHDF/Lines/NumberOfCells")?;
        let offsets = h.ints(&h.dataset("/VTKHDF/Lines/Offsets")?)?;
        let conn = h.ints(&h.dataset("/VTKHDF/Lines/Connectivity")?)?;
        if count < 0
            || offsets.len() as i64 != count + 1
            || offsets.first() != Some(&0)
            || offsets.last() != Some(&(conn.len() as i64))
        {
            return fail(format!(
                "the feature line arrays disagree: {count} lines, {} offsets, {} point ids. {RESAVE}",
                offsets.len(),
                conn.len()
            ));
        }
        for (l, w) in offsets.windows(2).enumerate() {
            if w[1] - w[0] < 2 {
                return fail(format!(
                    "feature line {l} has fewer than two points. {RESAVE}"
                ));
            }
            let ids = &conn[w[0] as usize..w[1] as usize];
            if let Some(v) = ids.iter().find(|v| **v < 0 || **v >= n) {
                return fail(format!(
                    "feature line {l} names point {v}; the file has {n} points. {RESAVE}"
                ));
            }
            lines.push(ids.iter().map(|&v| v as usize).collect());
        }
    }
    let line_count = lines.len();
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
        let mut p = h.ints(&h.dataset("/VTKHDF/CellData/patch")?)?;
        if p.len() as i64 != m + line_count as i64 {
            return fail(format!(
                "CellData/patch has {} entries for {line_count} feature lines and {m} facets. {RESAVE}",
                p.len()
            ));
        }
        // the cells of the lines come first
        p.drain(..line_count);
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
            "periodic" => PatchRole::Periodic,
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
    let patch_colors = match field("patch_colors")? {
        Some(c) if c.len() == k => Some(
            c.into_iter()
                .zip(&used)
                .filter_map(|(c, &u)| u.then_some(c))
                .collect(),
        ),
        _ => None,
    };
    let text_field = |name: &str| -> Result<String, SurfaceFileError> {
        Ok(field(name)?
            .and_then(|v| v.into_iter().next())
            .unwrap_or_default())
    };
    let line_array = |name: &str, default: i64| -> Result<Vec<i64>, SurfaceFileError> {
        let path = format!("/VTKHDF/CellData/{name}");
        if !h.has(&path) {
            return Ok(vec![default; line_count]);
        }
        let mut v = h.ints(&h.dataset(&path)?)?;
        if v.len() as i64 != m + line_count as i64 {
            return fail(format!(
                "CellData/{name} has {} entries for {line_count} feature lines and {m} facets. {RESAVE}",
                v.len()
            ));
        }
        v.truncate(line_count);
        Ok(v)
    };
    let settings = text_field("feature_settings")?;
    let small_features = text_field("small_features")?;
    let features = if line_count > 0 || !settings.is_empty() || !small_features.is_empty() {
        let class = line_array("edge_class", 0)?;
        let origin = line_array("edge_origin", 0)?;
        let reason = line_array("edge_reason", 0)?;
        if let Some(l) = class.iter().position(|c| !(0..=2).contains(c)) {
            return fail(format!(
                "feature line {l} has the class {}; KoflCraft knows 0 (unmarked), 1 (keep) and 2 (relax). {RESAVE}",
                class[l]
            ));
        }
        if let Some(l) = origin.iter().position(|c| !(0..=1).contains(c)) {
            return fail(format!(
                "feature line {l} has the origin {}; KoflCraft knows 0 (automatic) and 1 (by hand). {RESAVE}",
                origin[l]
            ));
        }
        Some(FeatureLines {
            lines,
            class: class.into_iter().map(|c| c as i8).collect(),
            origin: origin.into_iter().map(|c| c as i8).collect(),
            reason: reason
                .into_iter()
                .map(|c| i16::try_from(c).unwrap_or(0))
                .collect(),
            settings,
            small_features,
        })
    } else {
        None
    };
    let units = match text("length_unit")? {
        Some(name) => match Units::of(&name) {
            Some(u) => Some(u),
            None => {
                return fail(format!(
                    "the length unit of the file is {name:?}; KoflCraft knows mm, cm, m and in"
                ));
            }
        },
        None => text("step_sha256")?.map(|_| Units::Metres),
    };
    Ok(SurfaceFile {
        format_version,
        writer_version: text("murmelcraft_version")?,
        stl_sha256: text("stl_sha256")?,
        stl_name: text("stl_name")?,
        stl_format: text("stl_format")?,
        units,
        points,
        triangles,
        facet_patch,
        patches: kept,
        patch_colors,
        features,
        heal_log: Some(text_field("heal_log")?).filter(|t| !t.is_empty()),
    })
}

/// Write `file` as a surface file: format 1.1 when it has feature lines,
/// 1.0 otherwise, in the layout MurmelCraft writes (ParaView and VTK open
/// it). `writer` is this program's version (`koflcraft_version`).
pub fn write(
    file: &SurfaceFile,
    writer: &str,
    out: &mut dyn std::io::Write,
) -> std::io::Result<()> {
    let empty = FeatureLines::default();
    let features = file.features.as_ref().unwrap_or(&empty);
    let (n, m, l) = (
        file.points.len(),
        file.triangles.len(),
        features.lines.len(),
    );
    let bad = |what: &str| std::io::Error::other(format!("surface file: {what}"));
    if file.facet_patch.len() != m
        || features.class.len() != l
        || features.origin.len() != l
        || features.reason.len() != l
    {
        return Err(bad(
            "the arrays per facet or per line have the wrong length",
        ));
    }
    let line_ids: usize = features.lines.iter().map(Vec::len).sum();
    let mut h = H5File::new();
    let root = h.root();
    let vtk = h.group(root, "VTKHDF");
    h.attr_str(vtk, "Type", "PolyData");
    h.attr_i64s(vtk, "Version", &[2, 4]);
    h.attr_str(
        vtk,
        "murmelcraft_surface",
        if file.features.is_some() {
            "1.1"
        } else {
            "1.0"
        },
    );
    if let Some(v) = &file.writer_version {
        h.attr_str(vtk, "murmelcraft_version", v);
    }
    h.attr_str(vtk, "koflcraft_version", writer);
    for (key, value) in [
        ("stl_sha256", &file.stl_sha256),
        ("stl_name", &file.stl_name),
        ("stl_format", &file.stl_format),
    ] {
        if let Some(v) = value.as_ref().filter(|v| !v.is_empty()) {
            h.attr_str(vtk, key, v);
        }
    }
    if let Some(u) = file.units {
        h.attr_str(vtk, "length_unit", u.name());
    }
    let number_of_points = h.dataset(vtk, "NumberOfPoints", Element::I64, &[1]);
    let points = h.dataset(vtk, "Points", Element::F64, &[n as u64, 3]);
    // [cells, connectivity ids] of Vertices, Lines, Strips, Polygons
    let counts = [
        ("Vertices", 0, 0),
        ("Lines", l, line_ids),
        ("Strips", 0, 0),
        ("Polygons", m, 3 * m),
    ];
    let mut topology = Vec::new();
    for (name, cells, ids) in counts {
        let g = h.group(vtk, name);
        topology.push([
            h.dataset(g, "NumberOfCells", Element::I64, &[1]),
            h.dataset(g, "NumberOfConnectivityIds", Element::I64, &[1]),
            h.dataset(g, "Offsets", Element::I64, &[cells as u64 + 1]),
            h.dataset(g, "Connectivity", Element::I64, &[ids as u64]),
        ]);
    }
    let cell_data = h.group(vtk, "CellData");
    let cells = (l + m) as u64;
    let patch = h.dataset(cell_data, "patch", Element::I32, &[cells]);
    let marks = file.features.as_ref().map(|_| {
        [
            h.dataset(cell_data, "edge_class", Element::I8, &[cells]),
            h.dataset(cell_data, "edge_origin", Element::I8, &[cells]),
            h.dataset(cell_data, "edge_reason", Element::I16, &[cells]),
        ]
    });
    h.group(vtk, "PointData");
    let field_data = h.group(vtk, "FieldData");
    let names: Vec<String> = file.patches.iter().map(|p| p.name.clone()).collect();
    let roles: Vec<String> = file
        .patches
        .iter()
        .map(|p| match p.role {
            PatchRole::Unspecified => String::new(),
            PatchRole::Wall => "wall".into(),
            PatchRole::Inlet => "inlet".into(),
            PatchRole::Outlet => "outlet".into(),
            PatchRole::Symmetry => "symmetry".into(),
            PatchRole::Interface => "interface".into(),
            PatchRole::Periodic => "periodic".into(),
        })
        .collect();
    let sources: Vec<String> = file
        .patches
        .iter()
        .map(|p| p.source_name.clone().unwrap_or_default())
        .collect();
    let mut strings = vec![
        h.var_strings(field_data, "patch_names", &names),
        h.var_strings(field_data, "patch_roles", &roles),
        h.var_strings(field_data, "patch_source_names", &sources),
    ];
    if let Some(colors) = file
        .patch_colors
        .as_ref()
        .filter(|c| c.len() == names.len())
    {
        strings.push(h.var_strings(field_data, "patch_colors", colors));
    }
    if file.features.is_some() {
        for (name, text) in [
            ("feature_settings", &features.settings),
            ("small_features", &features.small_features),
        ] {
            strings.push(h.var_strings(field_data, name, std::slice::from_ref(text)));
        }
    }
    if let Some(log) = file.heal_log.as_ref().filter(|t| !t.is_empty()) {
        strings.push(h.var_strings(field_data, "heal_log", std::slice::from_ref(log)));
    }
    let mut w = h.write(out)?;
    w.begin(number_of_points)?;
    w.id(n)?;
    w.begin(points)?;
    for p in &file.points {
        for &x in p {
            w.f64(x)?;
        }
    }
    for ((name, cells, ids), sets) in counts.iter().zip(&topology) {
        w.begin(sets[0])?;
        w.id(*cells)?;
        w.begin(sets[1])?;
        w.id(*ids)?;
        w.begin(sets[2])?;
        w.id(0)?;
        let lines = *name == "Lines";
        if lines {
            let mut at = 0;
            for line in &features.lines {
                at += line.len();
                w.id(at)?;
            }
        } else {
            for c in 0..*cells {
                w.id(3 * (c + 1))?;
            }
        }
        w.begin(sets[3])?;
        if lines {
            for &v in features.lines.iter().flatten() {
                if v >= n {
                    return Err(bad(
                        "a feature line names a point the surface does not have",
                    ));
                }
                w.id(v)?;
            }
        } else if *cells > 0 {
            for &v in file.triangles.iter().flatten() {
                w.id(v)?;
            }
        }
    }
    w.begin(patch)?;
    for _ in 0..l {
        w.i32(-1)?;
    }
    for &p in &file.facet_patch {
        w.i32(i32::try_from(p).map_err(|_| bad("too many patches"))?)?;
    }
    if let Some([class, origin, reason]) = marks {
        w.begin(class)?;
        for &c in &features.class {
            w.i8(c)?;
        }
        for _ in 0..m {
            w.i8(-1)?;
        }
        w.begin(origin)?;
        for &c in &features.origin {
            w.i8(c)?;
        }
        for _ in 0..m {
            w.i8(-1)?;
        }
        w.begin(reason)?;
        for &c in &features.reason {
            w.i16(c)?;
        }
        for _ in 0..m {
            w.i16(-1)?;
        }
    }
    for s in strings {
        w.begin(s)?;
    }
    w.finish()
}
