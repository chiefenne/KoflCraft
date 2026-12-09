//! The overlap operator between two polyhedral meshes of one domain
//! (MOT-14 to MOT-17, `research/motion-polyhedral-overlap.md`): the events
//! of kind `polyhedral` of `motion.build` and the tool `motion.transfer`.
//!
//! Cells that are the same cell in both meshes (the same points up to
//! round-off and the same faces) become identity cells first. Every other
//! new cell gets its overlaps with the old cells from
//! [`mesh_algorithms::overlap`]. Nothing is assumed about the result: the
//! four closure measures of the format and the difference of the two
//! domain volumes are measured on it, and the caller refuses an operator
//! that does not close.

use std::collections::HashMap;
use std::ffi::OsStr;

use mesh_algorithms::overlap::{Options, Stats, TetSoup, overlap};
use mesh_core::geometry::Vec3;
use mesh_io::MeshDirectory;
use mesh_io::handoff::HandoffMesh;
use mesh_io::motion::{Transfer, read_mesh, write_transfer};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::Closure;
use super::measure::closure;
use crate::{EngineError, ErrorCode};

/// The report `motion.transfer` writes beside its operator.
pub const TRANSFER_REPORT_FORMAT: &str = "koflcraft.motion-transfer-report";
pub const TRANSFER_REPORT_VERSION: &str = "0.1";
/// The files of `motion.transfer`.
pub const TRANSFER_FILE: &str = "transfer.h5";
pub const TRANSFER_BACK_FILE: &str = "transfer_back.h5";
pub const TRANSFER_REPORT_FILE: &str = "transfer.json";

/// Two points are one point when they lie closer than this times the size
/// of the cell (its volume to the power 1/3).
const SAME_POINT: f64 = 1e-12;
/// Two cells with the same points and faces are identity cells when their
/// volumes differ by less than this; the limit of the format is 1e-10.
const SAME_VOLUME: f64 = 1e-11;

fn failed(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::GenerationFailed, message)
}

/// Two meshes that do not fill the same domain (`MOT004`).
pub(crate) fn open_error(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::MotionTransferOpen, message)
}

/// The operator between two meshes and what was measured on it.
pub(crate) struct Operator {
    pub transfer: Transfer,
    pub closure: Closure,
    /// |V_new − V_old| / V_old of the two domains.
    pub domain: f64,
    pub stats: Stats,
    /// The tetrahedra the cells of the old and of the new mesh were taken
    /// as, and how many of them are taken off their cell.
    pub tetrahedra: [usize; 2],
    pub reversed: [usize; 2],
}

impl Operator {
    /// The larger of the closure and the domain difference.
    pub fn worst(&self) -> f64 {
        let c = self.closure.worst();
        if self.domain > c || self.domain.is_nan() {
            self.domain
        } else {
            c
        }
    }

    /// Why the operator does not close below `limit`, as one sentence.
    pub fn open(&self, limit: f64) -> Option<String> {
        if self.worst() <= limit {
            return None;
        }
        let c = &self.closure;
        Some(format!(
            "rows {:e}, columns {:e}, moments {:e}, identity {:e}, domain volume {:e} (limit {limit:e})",
            c.rows, c.columns, c.moments, c.identity, self.domain
        ))
    }

    /// The method numbers of the report.
    pub fn method(&self) -> Value {
        json!({
            "cells_as_tetrahedra": {"old": self.tetrahedra[0], "new": self.tetrahedra[1]},
            "tetrahedra_taken_off": {"old": self.reversed[0], "new": self.reversed[1]},
            "cell_pairs_tested": self.stats.cell_pairs,
            "tetrahedron_pairs_clipped": self.stats.tet_pairs,
            "pieces": self.stats.pieces,
            "exact_determinants": self.stats.exact_evaluations,
            "pairs_left_out_as_rounding": self.stats.dropped_pairs,
            "largest_left_out": self.stats.largest_dropped,
        })
    }
}

fn soup(
    mesh: &HandoffMesh,
    faces: &[Vec<(usize, bool)>],
    which: &str,
) -> Result<TetSoup, EngineError> {
    let rings: Vec<&[usize]> = (0..mesh.face_count()).map(|f| mesh.face(f)).collect();
    TetSoup::new(&mesh.points, &rings, faces).map_err(|e| failed(format!("the {which} mesh: {e}")))
}

/// The points of a cell, rising.
fn cell_points(mesh: &HandoffMesh, faces: &[(usize, bool)]) -> Vec<usize> {
    let mut ids: Vec<usize> = faces
        .iter()
        .flat_map(|(f, _)| mesh.face(*f).iter().copied())
        .collect();
    ids.sort_unstable();
    ids.dedup();
    ids
}

/// A ring wound outward from its cell, starting at its smallest point.
fn canonical(ring: impl Iterator<Item = usize>, outward: bool) -> Vec<usize> {
    let mut ring: Vec<usize> = ring.collect();
    if !outward {
        ring.reverse();
    }
    if let Some(k) = (0..ring.len()).min_by_key(|&k| ring[k]) {
        ring.rotate_left(k);
    }
    ring
}

/// Whether a cell of the old mesh and one of the new mesh have the same
/// points within `eps` and, with the points matched, the same faces.
fn same_cell(
    old: &HandoffMesh,
    old_faces: &[(usize, bool)],
    new: &HandoffMesh,
    new_faces: &[(usize, bool)],
    eps: f64,
) -> bool {
    if old_faces.len() != new_faces.len() {
        return false;
    }
    let (a, b) = (cell_points(old, old_faces), cell_points(new, new_faces));
    if a.len() != b.len() {
        return false;
    }
    let mut used = vec![false; a.len()];
    // (new point, old point), rising in the new point
    let mut map: Vec<(usize, usize)> = Vec::with_capacity(b.len());
    for &q in &b {
        let x = new.points[q];
        let Some(k) = (0..a.len()).find(|&k| !used[k] && (old.points[a[k]] - x).length() <= eps)
        else {
            return false;
        };
        used[k] = true;
        map.push((q, a[k]));
    }
    let to_old = |q: usize| match map.binary_search_by_key(&q, |m| m.0) {
        Ok(k) => map[k].1,
        Err(_) => usize::MAX,
    };
    let mut fa: Vec<Vec<usize>> = old_faces
        .iter()
        .map(|&(f, out)| canonical(old.face(f).iter().copied(), out))
        .collect();
    let mut fb: Vec<Vec<usize>> = new_faces
        .iter()
        .map(|&(f, out)| canonical(new.face(f).iter().map(|&q| to_old(q)), out))
        .collect();
    fa.sort_unstable();
    fb.sort_unstable();
    fa == fb
}

/// For every new cell the old cell that is the same cell, if there is one.
fn identities(
    old: &HandoffMesh,
    old_faces: &[Vec<(usize, bool)>],
    old_soup: &TetSoup,
    new: &HandoffMesh,
    new_faces: &[Vec<(usize, bool)>],
    new_soup: &TetSoup,
) -> Vec<Option<usize>> {
    let n = old_soup.cell_count();
    let mut result = vec![None; new_soup.cell_count()];
    if n == 0 {
        return result;
    }
    // the old centroids in bins of about one cell each
    let (mut lo, mut hi) = (old_soup.centroid(0), old_soup.centroid(0));
    for i in 1..n {
        let c = old_soup.centroid(i);
        lo = Vec3::new(lo.x.min(c.x), lo.y.min(c.y), lo.z.min(c.z));
        hi = Vec3::new(hi.x.max(c.x), hi.y.max(c.y), hi.z.max(c.z));
    }
    let extent = (hi.x - lo.x).max(hi.y - lo.y).max(hi.z - lo.z);
    let h = extent / (n as f64).cbrt();
    let h = if h.is_finite() && h > 0.0 { h } else { 1.0 };
    let key = |x: f64, low: f64| ((x - low) / h).floor() as i64;
    let mut bins: HashMap<[i64; 3], Vec<u32>> = HashMap::with_capacity(n);
    for i in 0..n {
        let c = old_soup.centroid(i);
        bins.entry([key(c.x, lo.x), key(c.y, lo.y), key(c.z, lo.z)])
            .or_default()
            .push(i as u32);
    }
    let mut taken = vec![false; n];
    for (j, slot) in result.iter_mut().enumerate() {
        let c = new_soup.centroid(j);
        let volume = new_soup.volume(j);
        let reach = c.x.abs().max(c.y.abs()).max(c.z.abs());
        let eps = SAME_POINT * volume.cbrt() + 8.0 * f64::EPSILON * reach;
        let near = 4.0 * eps;
        let range = |x: f64, low: f64| key(x - near, low)..=key(x + near, low);
        'search: for kx in range(c.x, lo.x) {
            for ky in range(c.y, lo.y) {
                for kz in range(c.z, lo.z) {
                    let Some(list) = bins.get(&[kx, ky, kz]) else {
                        continue;
                    };
                    for &i in list {
                        let i = i as usize;
                        if taken[i]
                            || (old_soup.centroid(i) - c).length() > near
                            || (old_soup.volume(i) - volume).abs() > SAME_VOLUME * volume
                            || !same_cell(old, &old_faces[i], new, &new_faces[j], eps)
                        {
                            continue;
                        }
                        taken[i] = true;
                        *slot = Some(i);
                        break 'search;
                    }
                }
            }
        }
    }
    result
}

/// The overlap operator from `old` to `new`, both at the angle `theta`.
pub(crate) fn operator(
    old: &HandoffMesh,
    new: &HandoffMesh,
    theta: f64,
    from_epoch: usize,
    to_epoch: usize,
    options: Options,
) -> Result<Operator, EngineError> {
    let old_faces = old.cell_faces();
    let new_faces = new.cell_faces();
    let old_soup = soup(old, &old_faces, "old")?;
    let new_soup = soup(new, &new_faces, "new")?;
    let identity = identities(old, &old_faces, &old_soup, new, &new_faces, &new_soup);
    let mut active = vec![true; old.cell_count()];
    for &i in identity.iter().flatten() {
        active[i] = false;
    }
    let rows: Vec<usize> = (0..new.cell_count())
        .filter(|&j| identity[j].is_none())
        .collect();
    let (pairs, stats) = overlap(&new_soup, &old_soup, &rows, &active, options);
    if stats.threads_lost > 0 {
        return Err(failed(format!(
            "{} threads of the overlap stopped before their rows were done; this is a fault of the program",
            stats.threads_lost
        )));
    }
    if options.exact && stats.inconsistent > 0 {
        return Err(failed(format!(
            "{} clipped bodies did not close with exact side decisions; this is a fault of the program",
            stats.inconsistent
        )));
    }
    let outside: Vec<usize> = rows
        .iter()
        .zip(&pairs)
        .filter(|(_, p)| p.is_empty())
        .map(|(&j, _)| j)
        .collect();
    if let Some(&j) = outside.first() {
        let c = new_soup.centroid(j);
        return Err(open_error(format!(
            "{} of the {} cells of the new mesh meet no cell of the old mesh (the first is cell {j} at x = {:e}, y = {:e}, z = {:e}): the two meshes do not fill the same domain",
            outside.len(),
            new.cell_count(),
            c.x,
            c.y,
            c.z
        )));
    }
    let count: usize = pairs.iter().map(Vec::len).sum();
    let mut t = Transfer {
        from_epoch,
        to_epoch,
        theta,
        from_cells: old.cell_count(),
        identity,
        rows,
        offsets: Vec::with_capacity(pairs.len() + 1),
        columns: Vec::with_capacity(count),
        volumes: Vec::with_capacity(count),
        centroids: Vec::with_capacity(count),
    };
    t.offsets.push(0);
    for row in &pairs {
        for pair in row {
            t.columns.push(pair.cell);
            t.volumes.push(pair.volume);
            t.centroids.push(pair.centroid);
        }
        t.offsets.push(t.columns.len());
    }
    if let Some(problem) = t.problem() {
        return Err(failed(format!(
            "the transfer at theta = {theta}: {problem}"
        )));
    }
    let (old_cells, new_cells) = (old.cell_volumes(), new.cell_volumes());
    let c = closure(&t, &old_cells, &new_cells);
    let (v_old, v_new): (f64, f64) = (
        old_cells.iter().map(|c| c.0).sum(),
        new_cells.iter().map(|c| c.0).sum(),
    );
    Ok(Operator {
        transfer: t,
        closure: c,
        domain: (v_new - v_old).abs() / v_old,
        stats,
        tetrahedra: [old_soup.tet_count(), new_soup.tet_count()],
        reversed: [old_soup.reversed, new_soup.reversed],
    })
}

/// The operator the other way: from the new mesh back to the old one. It
/// holds the same overlaps, sorted by old cell.
pub(crate) fn reversed(t: &Transfer) -> Transfer {
    let mut identity = vec![None; t.from_cells];
    for (j, same) in t.identity.iter().enumerate() {
        if let Some(i) = *same {
            identity[i] = Some(j);
        }
    }
    let mut count = vec![0usize; t.from_cells];
    for &i in &t.columns {
        count[i] += 1;
    }
    let rows: Vec<usize> = (0..t.from_cells).filter(|&i| count[i] > 0).collect();
    let mut slot = vec![usize::MAX; t.from_cells];
    let mut offsets = Vec::with_capacity(rows.len() + 1);
    let mut next = 0;
    for &i in &rows {
        slot[i] = next;
        offsets.push(next);
        next += count[i];
    }
    offsets.push(next);
    let mut columns = vec![0usize; next];
    let mut volumes = vec![0.0f64; next];
    let mut centroids = vec![Vec3::ZERO; next];
    // rows rise in the new cell, so every reversed row rises too
    for (r, &j) in t.rows.iter().enumerate() {
        for (i, volume, centroid) in t.row(r) {
            let k = slot[i];
            slot[i] += 1;
            columns[k] = j;
            volumes[k] = volume;
            centroids[k] = centroid;
        }
    }
    Transfer {
        from_epoch: t.to_epoch,
        to_epoch: t.from_epoch,
        theta: t.theta,
        from_cells: t.to_cells(),
        identity,
        rows,
        offsets,
        columns,
        volumes,
        centroids,
    }
}

fn default_closure() -> f64 {
    super::Limits::default().closure
}

/// What `motion.transfer` takes besides the two meshes.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct TransferOptions {
    /// The largest closure measure and domain volume difference the
    /// operator may have; above it nothing is written.
    #[serde(default = "default_closure")]
    pub closure: f64,
    /// Also write the operator from the new mesh back to the old one.
    #[serde(default)]
    pub back: bool,
    /// The layer thickness of a 2D SU2 mesh: FoehnCraft extrudes one by
    /// its `mesh.thickness` from z = 0, and so does the reader here.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
}

impl Default for TransferOptions {
    fn default() -> Self {
        Self {
            closure: default_closure(),
            back: false,
            thickness: None,
        }
    }
}

fn mesh_of(data: &[u8], which: &str, thickness: Option<f64>) -> Result<HandoffMesh, EngineError> {
    // an SU2 mesh as FoehnCraft reads it, cells in the order of the file
    if mesh_io::su2::sniff(data) {
        return mesh_io::su2::read(data, thickness).map_err(|e| {
            EngineError::new(
                ErrorCode::InvalidArguments,
                format!("the {which} mesh: {e}"),
            )
        });
    }
    read_mesh(data).map(|e| e.mesh).map_err(|e| {
        EngineError::new(
            ErrorCode::InvalidArguments,
            format!("the {which} mesh: {e}"),
        )
    })
}

/// The cells of a mesh file `motion.transfer` would give a row or an
/// identity, for the estimate (AG-15).
pub fn transfer_cells(new: &[u8], thickness: Option<f64>) -> Result<usize, EngineError> {
    Ok(mesh_of(new, "new", thickness)?.cell_count())
}

fn closure_json(c: &Closure, domain: f64) -> Value {
    json!({
        "rows": c.rows, "columns": c.columns, "moments": c.moments, "identity": c.identity,
        "domain_volume": domain,
    })
}

/// `motion.transfer`: the operator between the two mesh files `old` and
/// `new` (blocked VTKHDF files as KoflCraft writes them), written into the
/// new directory `name` with a report. Returns the report.
pub fn transfer(
    old: &[u8],
    new: &[u8],
    options: &TransferOptions,
    dir: &MeshDirectory,
    name: &OsStr,
) -> Result<Value, EngineError> {
    if !(options.closure.is_finite() && options.closure > 0.0) {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "closure must be a positive number",
        ));
    }
    let digests = [mesh_io::file_digest(old), mesh_io::file_digest(new)];
    let (old, new) = (
        mesh_of(old, "old", options.thickness)?,
        mesh_of(new, "new", options.thickness)?,
    );
    let op = operator(&old, &new, 0.0, 0, 1, Options::default())?;
    if let Some(open) = op.open(options.closure) {
        return Err(open_error(format!(
            "the operator between the two meshes does not close: {open}. The two meshes do not fill the same domain to that accuracy; `closure` sets the limit"
        )));
    }
    let t = &op.transfer;
    let back = options.back.then(|| reversed(t));
    let back_closure = match &back {
        Some(b) => {
            if let Some(problem) = b.problem() {
                return Err(failed(format!("the operator back: {problem}")));
            }
            let c = closure(b, &new.cell_volumes(), &old.cell_volumes());
            let worst = c.worst();
            if worst.is_nan() || worst > options.closure {
                return Err(open_error(format!(
                    "the operator from the new mesh back to the old one does not close: rows {:e}, columns {:e}, moments {:e}, identity {:e} (limit {:e})",
                    c.rows, c.columns, c.moments, c.identity, options.closure
                )));
            }
            Some(c)
        }
        None => None,
    };

    let fail = crate::handoff::stream_error;
    let serial = |e: serde_json::Error| EngineError::new(ErrorCode::SerializationFailed, e);
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    bundle
        .stream(TRANSFER_FILE, |w| write_transfer(t, w))
        .map_err(fail)?;
    if let Some(b) = &back {
        bundle
            .stream(TRANSFER_BACK_FILE, |w| write_transfer(b, w))
            .map_err(fail)?;
    }
    let mut report = json!({
        "format": TRANSFER_REPORT_FORMAT,
        "format_version": TRANSFER_REPORT_VERSION,
        "generator": {
            "program": "koflcraft", "version": env!("CARGO_PKG_VERSION"), "tool": "motion.transfer",
        },
        "transfer_format": mesh_io::motion::TRANSFER_FORMAT,
        "transfer_format_version": mesh_io::motion::TRANSFER_FORMAT_VERSION,
        "kind": super::EVENT_POLYHEDRAL,
        "old": {"cells": old.cell_count(), "points": old.points.len(), "blake3": digests[0]},
        "new": {"cells": new.cell_count(), "points": new.points.len(), "blake3": digests[1]},
        "transfer": TRANSFER_FILE,
        "cells": {
            "identity": t.identity.iter().flatten().count(),
            "rows": t.rows.len(),
            "pairs": t.columns.len(),
        },
        "limit": options.closure,
        "closure": closure_json(&op.closure, op.domain),
        "method": op.method(),
        "limitations": [
            "boundary faces have no transfer (/faces is reserved): after the hand-over the solver takes boundary values from its boundary conditions",
            "the two meshes must bound the same polyhedral domain: two different triangulations of a curved wall do not, and the operator is refused above `closure`",
        ],
    });
    if let (Some(b), Some(c)) = (&back, &back_closure) {
        report["back"] = json!({
            "transfer": TRANSFER_BACK_FILE,
            "cells": {
                "identity": b.identity.iter().flatten().count(),
                "rows": b.rows.len(),
                "pairs": b.columns.len(),
            },
            "closure": closure_json(c, op.domain),
        });
    }
    // the report lists the operator files; the result adds the report itself
    report["files"] = bundle
        .files()
        .iter()
        .map(|(path, blake3)| json!({"path": path, "blake3": blake3}))
        .collect();
    let mut text = serde_json::to_vec_pretty(&report).map_err(serial)?;
    text.push(b'\n');
    bundle
        .stream(TRANSFER_REPORT_FILE, |w| w.write_all(&text))
        .map_err(fail)?;
    let written = bundle.finish();
    report["files"] = written
        .iter()
        .map(|(path, blake3)| json!({"path": path, "blake3": blake3}))
        .collect();
    Ok(report)
}
