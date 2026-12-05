//! The files of a motion bundle besides its index (`docs/motion-bundle.md`):
//! the transfer file of an event, written and read here, and the reader of
//! an epoch mesh (the blocked VTKHDF file of [`crate::vtkhdf`] with its
//! extra point arrays), which `motion.check` uses to replay a bundle from
//! its files alone.
//!
//! Both readers hold the file in memory and go through
//! [`crate::hdf5_read`], which checks every address and length against the
//! file, so a broken file gives an error, never a panic.

use std::collections::BTreeMap;
use std::io::{self, Write};

use mesh_core::geometry::Vec3;

use crate::handoff::{CellFaces, HandoffMesh, Patch, PatchRole};
use crate::hdf5::{Element, H5File};
use crate::hdf5_read::{H5, H5Error};

pub const TRANSFER_FORMAT: &str = "koflcraft.motion-transfer";
/// 0.3: a pair volume can be negative (a tangled moved cell); 0.2 files,
/// whose volumes are all positive, are still read.
pub const TRANSFER_FORMAT_VERSION: &str = "0.3";

/// Why a file of a bundle cannot be read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MotionFileError(pub String);

impl std::fmt::Display for MotionFileError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for MotionFileError {}

impl From<H5Error> for MotionFileError {
    fn from(e: H5Error) -> Self {
        Self(e.to_string())
    }
}

fn fail<T>(message: impl Into<String>) -> Result<T, MotionFileError> {
    Err(MotionFileError(message.into()))
}

/// The overlap operator of one event: which cells of the old mesh every
/// cell of the new mesh is made of. Cell numbers are KoflCraft's
/// (`OriginalCellIds` of the mesh files).
#[derive(Clone, Debug, PartialEq)]
pub struct Transfer {
    pub from_epoch: usize,
    pub to_epoch: usize,
    pub theta: f64,
    /// Cells of the old mesh.
    pub from_cells: usize,
    /// For every cell of the new mesh: the old cell that is the same cell,
    /// or `None` when the cell has a row.
    pub identity: Vec<Option<usize>>,
    /// The new cells with a row, rising.
    pub rows: Vec<usize>,
    /// Row r owns the pairs `offsets[r]..offsets[r + 1]`.
    pub offsets: Vec<usize>,
    /// The old cell of every pair.
    pub columns: Vec<usize>,
    /// The overlap volume of every pair.
    pub volumes: Vec<f64>,
    /// The centroid of every overlap.
    pub centroids: Vec<Vec3>,
}

impl Transfer {
    /// Cells of the new mesh.
    pub fn to_cells(&self) -> usize {
        self.identity.len()
    }

    /// The pairs of row r: (old cell, overlap volume, overlap centroid).
    pub fn row(&self, r: usize) -> impl Iterator<Item = (usize, f64, Vec3)> + '_ {
        (self.offsets[r]..self.offsets[r + 1])
            .map(|k| (self.columns[k], self.volumes[k], self.centroids[k]))
    }

    /// Why the arrays do not describe an operator, if they do not: lengths,
    /// order, ranges, every new cell either an identity or a row, every
    /// number finite.
    pub fn problem(&self) -> Option<String> {
        let pairs = self.columns.len();
        if self.volumes.len() != pairs || self.centroids.len() != pairs {
            return Some("columns, volumes and centroids differ in length".into());
        }
        if self.offsets.len() != self.rows.len() + 1
            || self.offsets.first() != Some(&0)
            || self.offsets.last() != Some(&pairs)
            || self.offsets.windows(2).any(|w| w[0] >= w[1])
        {
            return Some("offsets do not cut the pairs into one non-empty run per row".to_string());
        }
        if self.rows.windows(2).any(|w| w[0] >= w[1]) {
            return Some("rows are not strictly rising".into());
        }
        let mut has_row = vec![false; self.identity.len()];
        for &j in &self.rows {
            match has_row.get_mut(j) {
                Some(slot) => *slot = true,
                None => return Some(format!("row of the unknown new cell {j}")),
            }
        }
        for (j, (id, row)) in self.identity.iter().zip(&has_row).enumerate() {
            match (id, row) {
                (Some(_), true) => {
                    return Some(format!("new cell {j} is an identity and has a row"));
                }
                (None, false) => {
                    return Some(format!("new cell {j} is no identity and has no row"));
                }
                (Some(i), false) if *i >= self.from_cells => {
                    return Some(format!("new cell {j} equals the unknown old cell {i}"));
                }
                _ => {}
            }
        }
        if let Some(i) = self.columns.iter().find(|&&i| i >= self.from_cells) {
            return Some(format!("a pair names the unknown old cell {i}"));
        }
        if !self.theta.is_finite()
            || self.volumes.iter().any(|v| !(v.is_finite() && *v != 0.0))
            || self.centroids.iter().any(|c| !c.is_finite())
        {
            return Some(
                "theta, a centroid or an overlap volume is not finite, or a volume is zero"
                    .to_string(),
            );
        }
        None
    }
}

fn len(n: usize) -> u64 {
    n as u64
}

fn as_i64(n: usize) -> io::Result<i64> {
    i64::try_from(n).map_err(|_| io::Error::other("a count exceeds 2^63"))
}

/// Write the transfer file of an event (`transfer_<k>.h5`, section 6 of
/// `docs/motion-bundle.md`). An operator with a [`Transfer::problem`] is
/// refused.
pub fn write_transfer(t: &Transfer, out: &mut dyn Write) -> io::Result<()> {
    write_transfer_as(t, TRANSFER_FORMAT_VERSION, out)
}

/// [`write_transfer`] with another version in the file, for the tests of
/// the reader.
fn write_transfer_as(t: &Transfer, version: &str, out: &mut dyn Write) -> io::Result<()> {
    if let Some(problem) = t.problem() {
        return Err(io::Error::other(format!("transfer operator: {problem}")));
    }
    let mut file = H5File::new();
    let root = file.root();
    file.attr_str(root, "format", TRANSFER_FORMAT);
    file.attr_str(root, "format_version", version);
    file.attr_i64(root, "from_epoch", as_i64(t.from_epoch)?);
    file.attr_i64(root, "to_epoch", as_i64(t.to_epoch)?);
    file.attr_i64(root, "from_cells", as_i64(t.from_cells)?);
    file.attr_i64(root, "to_cells", as_i64(t.to_cells())?);
    let theta = file.dataset(root, "theta", Element::F64, &[1]);
    let cells = file.group(root, "cells");
    let pairs = len(t.columns.len());
    let identity = file.dataset(cells, "identity", Element::I64, &[len(t.identity.len())]);
    let rows = file.dataset(cells, "rows", Element::I64, &[len(t.rows.len())]);
    let offsets = file.dataset(cells, "offsets", Element::I64, &[len(t.offsets.len())]);
    let columns = file.dataset(cells, "columns", Element::I64, &[pairs]);
    let volumes = file.dataset(cells, "volumes", Element::F64, &[pairs]);
    let centroids = file.dataset(cells, "centroids", Element::F64, &[pairs, 3]);

    let mut w = file.write(out)?;
    w.begin(theta)?;
    w.f64(t.theta)?;
    w.begin(identity)?;
    for id in &t.identity {
        match id {
            Some(i) => w.id(*i)?,
            None => w.i64(-1)?,
        }
    }
    w.begin(rows)?;
    for &j in &t.rows {
        w.id(j)?;
    }
    w.begin(offsets)?;
    for &o in &t.offsets {
        w.id(o)?;
    }
    w.begin(columns)?;
    for &i in &t.columns {
        w.id(i)?;
    }
    w.begin(volumes)?;
    for &v in &t.volumes {
        w.f64(v)?;
    }
    w.begin(centroids)?;
    for c in &t.centroids {
        w.f64(c.x)?;
        w.f64(c.y)?;
        w.f64(c.z)?;
    }
    w.finish()
}

fn text_attribute(
    h: &H5<'_>,
    object: &crate::hdf5_read::Object,
    key: &str,
) -> Result<Option<String>, MotionFileError> {
    match object.attributes.get(key) {
        None => Ok(None),
        Some(v) => Ok(h.strings(v)?.into_iter().next()),
    }
}

fn count_attribute(
    h: &H5<'_>,
    object: &crate::hdf5_read::Object,
    key: &str,
) -> Result<usize, MotionFileError> {
    let Some(v) = object.attributes.get(key) else {
        return fail(format!("the attribute {key} is missing"));
    };
    match h.ints(v)?.as_slice() {
        [n] => usize::try_from(*n)
            .map_err(|_| MotionFileError(format!("the attribute {key} is negative"))),
        _ => fail(format!("the attribute {key} is not one integer")),
    }
}

fn ids(h: &H5<'_>, path: &str) -> Result<Vec<usize>, MotionFileError> {
    h.ints(&h.dataset(path)?)?
        .into_iter()
        .map(|v| {
            usize::try_from(v).map_err(|_| MotionFileError(format!("{path} holds the id {v}")))
        })
        .collect()
}

fn triples(h: &H5<'_>, path: &str) -> Result<Vec<Vec3>, MotionFileError> {
    let v = h.dataset(path)?;
    if v.shape.len() != 2 || v.shape[1] != 3 {
        return fail(format!("{path} has the shape {:?}, not [n, 3]", v.shape));
    }
    Ok(h.floats(&v)?
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| Vec3::new(c[0], c[1], c[2]))
        .collect())
}

/// Read and check a transfer file.
pub fn read_transfer(data: &[u8]) -> Result<Transfer, MotionFileError> {
    let h = H5::new(data)?;
    let root = h.object("/")?;
    let format = text_attribute(&h, &root, "format")?;
    if format.as_deref() != Some(TRANSFER_FORMAT) {
        return fail(format!(
            "the file is not a {TRANSFER_FORMAT} (its format is {format:?})"
        ));
    }
    let version = text_attribute(&h, &root, "format_version")?;
    let older = version.as_deref() == Some("0.2");
    if !older && version.as_deref() != Some(TRANSFER_FORMAT_VERSION) {
        return fail(format!(
            "{TRANSFER_FORMAT} version {version:?} is not supported (expected 0.2 or {TRANSFER_FORMAT_VERSION})"
        ));
    }
    let to_cells = count_attribute(&h, &root, "to_cells")?;
    let theta = match h.floats(&h.dataset("/theta")?)?.as_slice() {
        [t] => *t,
        _ => return fail("/theta is not one number"),
    };
    let identity: Vec<Option<usize>> = h
        .ints(&h.dataset("/cells/identity")?)?
        .into_iter()
        .map(|v| match v {
            -1 => Ok(None),
            v => usize::try_from(v)
                .map(Some)
                .map_err(|_| MotionFileError(format!("/cells/identity holds {v}"))),
        })
        .collect::<Result<_, _>>()?;
    if identity.len() != to_cells {
        return fail(format!(
            "/cells/identity has {} entries for {to_cells} cells",
            identity.len()
        ));
    }
    let transfer = Transfer {
        from_epoch: count_attribute(&h, &root, "from_epoch")?,
        to_epoch: count_attribute(&h, &root, "to_epoch")?,
        theta,
        from_cells: count_attribute(&h, &root, "from_cells")?,
        identity,
        rows: ids(&h, "/cells/rows")?,
        offsets: ids(&h, "/cells/offsets")?,
        columns: ids(&h, "/cells/columns")?,
        volumes: h.floats(&h.dataset("/cells/volumes")?)?,
        centroids: triples(&h, "/cells/centroids")?,
    };
    if older && transfer.volumes.iter().any(|v| *v < 0.0) {
        return fail("a pair volume is negative, which version 0.2 does not allow");
    }
    match transfer.problem() {
        Some(problem) => fail(problem),
        None => Ok(transfer),
    }
}

/// An epoch mesh read back from its file.
#[derive(Clone, Debug)]
pub struct EpochMesh {
    /// The mesh with KoflCraft's cell and point numbers (`OriginalCellIds`,
    /// `GlobalPointIds`); patches in the order of the file.
    pub mesh: HandoffMesh,
    /// Every float64 point array of the cells' block besides the layout's
    /// own, by name, one value per point of `mesh`.
    pub point_fields: BTreeMap<String, Vec<f64>>,
    /// The text attributes of `/VTKHDF`.
    pub attributes: BTreeMap<String, String>,
}

fn role_of(name: Option<&str>) -> Result<PatchRole, MotionFileError> {
    Ok(match name {
        None => PatchRole::Unspecified,
        Some("wall") => PatchRole::Wall,
        Some("inlet") => PatchRole::Inlet,
        Some("outlet") => PatchRole::Outlet,
        Some("symmetry") => PatchRole::Symmetry,
        Some("interface") => PatchRole::Interface,
        Some(other) => return fail(format!("a patch has the unknown role {other}")),
    })
}

/// A slice of `v` that the file's counts ask for, or an error naming it.
fn part<'a, T>(v: &'a [T], start: usize, n: usize, what: &str) -> Result<&'a [T], MotionFileError> {
    start
        .checked_add(n)
        .and_then(|end| v.get(start..end))
        .ok_or_else(|| MotionFileError(format!("{what} is shorter than the partition counts say")))
}

/// Read an epoch mesh: a blocked VTKHDF file of layout 1 as
/// [`crate::vtkhdf`] writes it (polyhedra in partitions with ghost cells,
/// one `PolyData` block per patch). Ghost cells are dropped, the points of
/// the partitions are joined by `GlobalPointIds`, and a point that
/// partitions repeat must have bitwise the same coordinates and values in
/// each.
pub fn read_epoch(data: &[u8]) -> Result<EpochMesh, MotionFileError> {
    read_blocked(data, true)
}

/// Read any blocked VTKHDF mesh file KoflCraft writes (`foehncraft.vtkhdf`
/// of a mesh directory, an epoch file), for `motion.transfer`. Unlike
/// [`read_epoch`] it takes a file whose `GlobalPointIds` leave numbers out
/// (a mesh that does not use every point of its builder): the points are
/// then numbered in the rising order of their ids. Cell numbers are
/// `OriginalCellIds` in both.
pub fn read_mesh(data: &[u8]) -> Result<EpochMesh, MotionFileError> {
    read_blocked(data, false)
}

fn read_blocked(data: &[u8], every_point: bool) -> Result<EpochMesh, MotionFileError> {
    let h = H5::new(data)?;
    let root = h.object("/VTKHDF")?;
    if text_attribute(&h, &root, "Type")?.as_deref() != Some("PartitionedDataSetCollection") {
        return fail(
            "the file is not a blocked VTKHDF mesh (/VTKHDF is no PartitionedDataSetCollection)",
        );
    }
    let mut attributes = BTreeMap::new();
    for key in root.attributes.keys() {
        if let Ok(Some(text)) = text_attribute(&h, &root, key) {
            attributes.insert(key.clone(), text);
        }
    }
    let g = "/VTKHDF/internal";
    let counts = |name: &str| ids(&h, &format!("{g}/{name}"));
    let n_points = counts("NumberOfPoints")?;
    let n_cells = counts("NumberOfCells")?;
    let n_faces = counts("NumberOfFaces")?;
    let n_conn = counts("NumberOfFaceConnectivityIds")?;
    let blocks = n_points.len();
    if n_cells.len() != blocks || n_faces.len() != blocks || n_conn.len() != blocks {
        return fail("the partition counts of the cells' block differ in length");
    }
    let xyz = triples(&h, &format!("{g}/Points"))?;
    let mut global = ids(&h, &format!("{g}/PointData/GlobalPointIds"))?;
    if global.len() != xyz.len() {
        return fail("GlobalPointIds and Points differ in length");
    }
    // the ids in use, rising: the numbers of the points when ids are left out
    let mut used: Vec<usize> = Vec::new();
    if !every_point {
        used.clone_from(&global);
        used.sort_unstable();
        used.dedup();
        for id in &mut global {
            *id = used.binary_search(id).unwrap_or(usize::MAX);
        }
    }
    let face_offsets = ids(&h, &format!("{g}/FaceOffsets"))?;
    let face_connectivity = ids(&h, &format!("{g}/FaceConnectivity"))?;
    let polyhedron_offsets = ids(&h, &format!("{g}/PolyhedronOffsets"))?;
    let polyhedron_to_faces = ids(&h, &format!("{g}/PolyhedronToFaces"))?;
    let zone = ids(&h, &format!("{g}/CellData/zone"))?;
    let original = ids(&h, &format!("{g}/CellData/OriginalCellIds"))?;
    let ghost = ids(&h, &format!("{g}/CellData/vtkGhostType"))?;

    // the extra point arrays
    let point_data = h.object(&format!("{g}/PointData"))?;
    let mut raw_fields: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for name in point_data.links.keys() {
        if name == "GlobalPointIds" || name == "vtkGhostType" {
            continue;
        }
        let v = h.dataset(&format!("{g}/PointData/{name}"))?;
        if !matches!(v.element, crate::hdf5_read::ElementType::Float { .. }) || v.shape.len() != 1 {
            continue;
        }
        let values = h.floats(&v)?;
        if values.len() != xyz.len() {
            return fail(format!(
                "the point array {name} and Points differ in length"
            ));
        }
        raw_fields.insert(name.clone(), values);
    }

    // points and their values, joined across the partitions
    let point_count = global.iter().copied().max().map_or(0, |m| m + 1);
    if point_count > xyz.len() {
        return fail("GlobalPointIds name more points than the file holds");
    }
    let mut seen = vec![false; point_count];
    let mut points = vec![Vec3::ZERO; point_count];
    let mut point_fields: BTreeMap<String, Vec<f64>> = raw_fields
        .keys()
        .map(|k| (k.clone(), vec![0.0; point_count]))
        .collect();
    for (p, (&gid, &x)) in global.iter().zip(&xyz).enumerate() {
        if seen[gid] {
            let same = |a: f64, b: f64| a.to_bits() == b.to_bits();
            let q = points[gid];
            if !(same(q.x, x.x) && same(q.y, x.y) && same(q.z, x.z)) {
                return fail(format!(
                    "point {gid} has different coordinates in two partitions"
                ));
            }
            for (name, raw) in &raw_fields {
                if !same(point_fields[name][gid], raw[p]) {
                    return fail(format!(
                        "point {gid} has different values of {name} in two partitions"
                    ));
                }
            }
        } else {
            seen[gid] = true;
            points[gid] = x;
            for (name, raw) in &raw_fields {
                if let Some(values) = point_fields.get_mut(name) {
                    values[gid] = raw[p];
                }
            }
        }
    }
    if seen.contains(&false) {
        return fail("GlobalPointIds leave out a point number");
    }
    if let Some(i) = points.iter().position(|p| !p.is_finite()) {
        return fail(format!("point {i} is not finite"));
    }

    // owned cells of every partition, by their KoflCraft number
    let owned = ghost.iter().filter(|&&g| g == 0).count();
    let mut cells: Vec<Option<CellFaces>> = (0..owned).map(|_| None).collect();
    let (mut p0, mut c0, mut f0, mut k0) = (0usize, 0usize, 0usize, 0usize);
    for b in 0..blocks {
        let (np, nc, nf, nk) = (n_points[b], n_cells[b], n_faces[b], n_conn[b]);
        let local = part(&global, p0, np, "GlobalPointIds")?;
        // offsets carry one extra entry per partition before this one
        let cell_start = part(&polyhedron_offsets, c0 + b, nc + 1, "PolyhedronOffsets")?;
        let face_start = part(&face_offsets, f0 + b, nf + 1, "FaceOffsets")?;
        let cell_faces = part(&polyhedron_to_faces, f0, nf, "PolyhedronToFaces")?;
        let conn = part(&face_connectivity, k0, nk, "FaceConnectivity")?;
        let zones = part(&zone, c0, nc, "zone")?;
        let originals = part(&original, c0, nc, "OriginalCellIds")?;
        let ghosts = part(&ghost, c0, nc, "vtkGhostType")?;
        for c in 0..nc {
            if ghosts[c] != 0 {
                continue;
            }
            let Some(list) = cell_faces.get(cell_start[c]..cell_start[c + 1]) else {
                return fail("PolyhedronOffsets leave PolyhedronToFaces");
            };
            let mut faces = Vec::with_capacity(list.len());
            for &f in list {
                let ring = face_start
                    .get(f..f + 2)
                    .and_then(|w| conn.get(w[0]..w[1]))
                    .ok_or_else(|| MotionFileError("FaceOffsets leave FaceConnectivity".into()))?;
                let ring: Vec<usize> = ring
                    .iter()
                    .map(|&v| {
                        local.get(v).copied().ok_or_else(|| {
                            MotionFileError("a face names a point outside its partition".into())
                        })
                    })
                    .collect::<Result<_, _>>()?;
                faces.push(ring);
            }
            let slot = cells.get_mut(originals[c]).ok_or_else(|| {
                MotionFileError(format!(
                    "OriginalCellIds name the unknown cell {}",
                    originals[c]
                ))
            })?;
            if slot.is_some() {
                return fail(format!("cell {} is owned by two partitions", originals[c]));
            }
            *slot = Some(CellFaces {
                faces,
                zone: zones[c],
            });
        }
        p0 += np;
        c0 += nc;
        f0 += nf;
        k0 += nk;
    }
    let cells: Vec<CellFaces> = cells
        .into_iter()
        .enumerate()
        .map(|(c, cell)| cell.ok_or_else(|| MotionFileError(format!("cell {c} is missing"))))
        .collect::<Result<_, _>>()?;

    // zones: `id=name`
    let entries = h.strings(&h.dataset(&format!("{g}/FieldData/zone_names"))?)?;
    let mut zones = vec![String::new(); entries.len()];
    for entry in &entries {
        let named = entry
            .split_once('=')
            .and_then(|(i, name)| Some((i.parse::<usize>().ok()?, name)));
        match named {
            Some((i, name)) if i < zones.len() => zones[i] = name.to_string(),
            _ => return fail(format!("zone_names holds the entry {entry:?}")),
        }
    }

    // patches: every other block, in the order of its Index
    let mut blocks_by_index: Vec<(usize, String)> = Vec::new();
    for name in root.links.keys() {
        if name == "internal" || name == "Assembly" {
            continue;
        }
        let object = h.object(&format!("/VTKHDF/{name}"))?;
        blocks_by_index.push((count_attribute(&h, &object, "Index")?, name.clone()));
    }
    blocks_by_index.sort();
    let mut patches = Vec::with_capacity(blocks_by_index.len());
    let mut boundary: Vec<(Vec<usize>, usize)> = Vec::new();
    for (p, (_, name)) in blocks_by_index.iter().enumerate() {
        let base = format!("/VTKHDF/{name}");
        let object = h.object(&base)?;
        let role = role_of(text_attribute(&h, &object, "role")?.as_deref())?;
        patches.push(Patch {
            name: name.clone(),
            source_name: None,
            role,
        });
        let mut local = ids(&h, &format!("{base}/PointData/GlobalPointIds"))?;
        if !every_point {
            for id in &mut local {
                *id = used
                    .binary_search(id)
                    .map_err(|_| MotionFileError(format!("patch {name}: a point no cell uses")))?;
            }
        }
        let offsets = ids(&h, &format!("{base}/Polygons/Offsets"))?;
        let conn = ids(&h, &format!("{base}/Polygons/Connectivity"))?;
        for w in offsets.windows(2) {
            let ring = conn.get(w[0]..w[1]).ok_or_else(|| {
                MotionFileError(format!("patch {name}: Offsets leave Connectivity"))
            })?;
            let ring: Vec<usize> = ring
                .iter()
                .map(|&v| {
                    local.get(v).copied().ok_or_else(|| {
                        MotionFileError(format!("patch {name}: a face names an unknown point"))
                    })
                })
                .collect::<Result<_, _>>()?;
            boundary.push((ring, p));
        }
    }
    let mesh = HandoffMesh::from_cells(points, cells, zones, &boundary, patches)
        .map_err(|e| MotionFileError(format!("the cells do not form a mesh: {e}")))?;
    Ok(EpochMesh {
        mesh,
        point_fields,
        attributes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::handoff::patches_from_names;
    use crate::vtkhdf::{PointField, write_blocked_vtkhdf_with};

    /// A column of n unit cubes along x: patches `inlet` (x = 0), `outlet`
    /// (x = n) and `walls`.
    fn column(n: usize) -> HandoffMesh {
        let id = |i: usize, c: usize| 4 * i + c;
        let mut points = Vec::new();
        for i in 0..=n {
            for (y, z) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                points.push(Vec3::new(i as f64, y, z));
            }
        }
        let mut cells = Vec::new();
        let mut boundary = Vec::new();
        for i in 0..n {
            let low = vec![id(i, 0), id(i, 3), id(i, 2), id(i, 1)];
            let high = vec![id(i + 1, 0), id(i + 1, 1), id(i + 1, 2), id(i + 1, 3)];
            let mut faces = vec![low.clone(), high.clone()];
            for c in 0..4 {
                let d = (c + 1) % 4;
                let side = vec![id(i, c), id(i, d), id(i + 1, d), id(i + 1, c)];
                boundary.push((side.clone(), 2));
                faces.push(side);
            }
            if i == 0 {
                boundary.push((low, 0));
            }
            if i == n - 1 {
                boundary.push((high, 1));
            }
            cells.push(CellFaces { faces, zone: 0 });
        }
        HandoffMesh::from_cells(
            points,
            cells,
            vec!["fluid".into()],
            &boundary,
            patches_from_names(&["inlet", "outlet", "walls"]),
        )
        .unwrap()
    }

    /// Keep rule (SW-18). Invariant (MOT-17): `read_mesh` reads a mesh
    /// file whose builder kept points no cell uses (the polyhedral mesher
    /// does), with the cells, patches and volumes of the mesh, while
    /// `read_epoch` refuses it: a motion epoch needs every point for its
    /// weights. A point taken by its id instead of its rank puts cells on
    /// wrong coordinates; no other test writes such a file.
    #[test]
    fn a_mesh_with_unused_points_is_read_for_a_transfer() {
        let full = column(3);
        // the same cells with two points no cell uses, one before the
        // others and one between them
        let mut points = vec![Vec3::new(9.0, 9.0, 9.0)];
        points.extend_from_slice(&full.points[..6]);
        points.push(Vec3::new(8.0, 8.0, 8.0));
        points.extend_from_slice(&full.points[6..]);
        let moved = |v: usize| if v < 6 { v + 1 } else { v + 2 };
        let mut cells = Vec::new();
        let mut boundary = Vec::new();
        for (c, faces) in full.cell_faces().iter().enumerate() {
            let rings: Vec<Vec<usize>> = faces
                .iter()
                .map(|&(f, out)| {
                    let mut ring: Vec<usize> = full.face(f).iter().map(|&v| moved(v)).collect();
                    if !out {
                        ring.reverse();
                    }
                    ring
                })
                .collect();
            cells.push(CellFaces {
                faces: rings,
                zone: full.cell_zone[c],
            });
        }
        for p in 0..full.patches.len() {
            for f in full.patch_faces(p) {
                boundary.push((full.face(f).iter().map(|&v| moved(v)).collect(), p));
            }
        }
        let sparse = HandoffMesh::from_cells(
            points,
            cells,
            full.zones.clone(),
            &boundary,
            full.patches.clone(),
        )
        .unwrap();
        let mut file = Vec::new();
        crate::vtkhdf::write_blocked_vtkhdf(&sparse, &[], 2, &mut file).unwrap();
        assert!(read_epoch(&file).is_err());
        let read = read_mesh(&file).unwrap().mesh;
        assert_eq!(read.cell_count(), 3);
        assert_eq!(read.points.len(), full.points.len());
        assert_eq!(read.cell_volumes(), full.cell_volumes());
        let names = |m: &HandoffMesh| -> Vec<(String, usize)> {
            (0..m.patches.len())
                .map(|p| (m.patches[p].name.clone(), m.patch_faces(p).len()))
                .collect()
        };
        assert_eq!(names(&read), names(&full));
        // a file with every point reads the same both ways
        let mut file = Vec::new();
        crate::vtkhdf::write_blocked_vtkhdf(&full, &[], 2, &mut file).unwrap();
        let (a, b) = (
            read_epoch(&file).unwrap().mesh,
            read_mesh(&file).unwrap().mesh,
        );
        assert_eq!(a.points, b.points);
        assert_eq!(a.cell_volumes(), b.cell_volumes());
    }

    fn transfer() -> Transfer {
        // two old cells [0,1], [1,2] become three new ones of 2/3 each;
        // a third cell on each side stays
        Transfer {
            from_epoch: 0,
            to_epoch: 1,
            theta: 12.5,
            from_cells: 3,
            identity: vec![None, None, None, Some(2)],
            rows: vec![0, 1, 2],
            offsets: vec![0, 1, 3, 4],
            columns: vec![0, 0, 1, 1],
            volumes: vec![2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0],
            centroids: vec![
                Vec3::new(1.0 / 3.0, 0.5, 0.5),
                Vec3::new(5.0 / 6.0, 0.5, 0.5),
                Vec3::new(7.0 / 6.0, 0.5, 0.5),
                Vec3::new(5.0 / 3.0, 0.5, 0.5),
            ],
        }
    }

    /// Invariant (MOT-06): a transfer file read back is the operator that
    /// was written, bit for bit. A writer that drops a data set, changes an
    /// element type or the −1 of a row cell breaks it; no other test reads
    /// a transfer file without the builder that wrote it.
    #[test]
    fn a_transfer_file_reads_back_as_written() {
        let t = transfer();
        let mut bytes = Vec::new();
        write_transfer(&t, &mut bytes).unwrap();
        assert_eq!(read_transfer(&bytes).unwrap(), t);
    }

    /// Invariant (MOT-15, format 0.3): a pair volume can be negative (a
    /// tangled moved cell) and is read back as written; a file of version
    /// 0.2 is still read, but not with a negative volume, which 0.2 did not
    /// allow. Breaks if the reader refuses 0.2 files or the sign is lost.
    #[test]
    fn a_negative_pair_volume_is_read_from_version_0_3_only() {
        // the old cell 0 counts a sliver of new cell 1 negatively, old
        // cell 1 counts it twice: the rows still fill the new cells
        let mut t = transfer();
        t.volumes = vec![2.0 / 3.0, -0.125, 2.0 / 3.0 + 0.125, 2.0 / 3.0];
        let mut bytes = Vec::new();
        write_transfer(&t, &mut bytes).unwrap();
        assert_eq!(read_transfer(&bytes).unwrap(), t);
        // the same file as version 0.2, and one of 0.2 as 0.2 wrote them
        let mut bytes = Vec::new();
        write_transfer_as(&t, "0.2", &mut bytes).unwrap();
        let refused = read_transfer(&bytes).unwrap_err();
        assert!(refused.0.contains("version 0.2"), "{refused:?}");
        let good = transfer();
        let mut bytes = Vec::new();
        write_transfer_as(&good, "0.2", &mut bytes).unwrap();
        assert_eq!(read_transfer(&bytes).unwrap(), good);
        let mut bytes = Vec::new();
        write_transfer_as(&good, "0.1", &mut bytes).unwrap();
        assert!(read_transfer(&bytes).is_err());
    }

    /// Invariant (MOT-06, AG-08): an operator that is not one is refused
    /// by the writer and by the reader. Dropping a branch of
    /// `Transfer::problem` breaks it.
    #[test]
    fn broken_operators_are_refused() {
        let good = transfer();
        type Change = fn(&mut Transfer);
        let cases: [(&str, Change); 9] = [
            ("identity and row", |t| t.identity[0] = Some(0)),
            ("no identity, no row", |t| t.identity[3] = None),
            ("unknown old cell", |t| t.columns[3] = 3),
            ("unknown identity", |t| t.identity[3] = Some(7)),
            ("rows not rising", |t| t.rows.swap(0, 1)),
            ("empty row", |t| t.offsets[1] = 0),
            ("zero volume", |t| t.volumes[2] = 0.0),
            ("lengths", |t| t.volumes.truncate(3)),
            ("nan centroid", |t| t.centroids[0].x = f64::NAN),
        ];
        for (what, change) in cases {
            let mut t = good.clone();
            change(&mut t);
            assert!(t.problem().is_some(), "{what}");
            assert!(write_transfer(&t, &mut Vec::new()).is_err(), "{what}");
        }
        // a file that is cut short, and one that is no HDF5 file
        let mut bytes = Vec::new();
        write_transfer(&good, &mut bytes).unwrap();
        assert!(read_transfer(&bytes[..bytes.len() - 9]).is_err());
        assert!(read_transfer(b"not a transfer file").is_err());
    }

    /// Invariant (MOT-04): an epoch file read back gives the mesh that was
    /// written (cells, faces, patches, roles, zones, in KoflCraft's
    /// numbering) and its point arrays, also when the cells are cut into
    /// several partitions with ghost cells and repeated points. A reader
    /// that keeps ghosts, joins points by position in the file or loses a
    /// point array breaks it.
    #[test]
    fn an_epoch_file_reads_back_as_written() {
        let mesh = column(7);
        let weight: Vec<f64> = mesh.points.iter().map(|p| p.x / 7.0).collect();
        let other: Vec<f64> = mesh.points.iter().map(|p| p.y - p.z).collect();
        let fields = [
            PointField {
                name: "weight_piston",
                values: &weight,
            },
            PointField {
                name: "weight_valve",
                values: &other,
            },
        ];
        for block_cells in [3, 65_536] {
            let mut bytes = Vec::new();
            write_blocked_vtkhdf_with(
                &mesh,
                &[("koflcraft_motion_epoch", "4".to_string())],
                &fields,
                block_cells,
                &mut bytes,
            )
            .unwrap();
            let read = read_epoch(&bytes).unwrap();
            assert_eq!(read.mesh, mesh, "block_cells {block_cells}");
            assert_eq!(read.point_fields["weight_piston"], weight);
            assert_eq!(read.point_fields["weight_valve"], other);
            assert_eq!(read.point_fields.len(), 2);
            assert_eq!(read.attributes["koflcraft_motion_epoch"], "4");
        }
    }

    /// Invariant: without extra point arrays the writer makes the file it
    /// made before they existed, byte for byte (FoehnCraft and MurmelCraft
    /// hash it). Writing an empty PointData entry or reordering the data
    /// sets breaks it.
    #[test]
    fn no_point_arrays_means_the_old_file() {
        let mesh = column(5);
        let (mut a, mut b) = (Vec::new(), Vec::new());
        crate::vtkhdf::write_blocked_vtkhdf(&mesh, &[], 2, &mut a).unwrap();
        write_blocked_vtkhdf_with(&mesh, &[], &[], 2, &mut b).unwrap();
        assert_eq!(a, b);
        let wrong = [PointField {
            name: "GlobalPointIds",
            values: &vec![0.0; mesh.points.len()],
        }];
        assert!(write_blocked_vtkhdf_with(&mesh, &[], &wrong, 2, &mut Vec::new()).is_err());
        let short = [PointField {
            name: "w",
            values: &[0.0],
        }];
        assert!(write_blocked_vtkhdf_with(&mesh, &[], &short, 2, &mut Vec::new()).is_err());
    }
}
