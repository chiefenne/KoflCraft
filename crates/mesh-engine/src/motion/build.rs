//! `motion.build`: plan the epochs of a cycle, build the mesh of each with
//! the block mesher, give every node its weight, certify every epoch over
//! its valid range, compute the transfer of every event and write the
//! bundle (`docs/motion-bundle.md`).
//!
//! The two cases of stage KE0 are stacks of rings whose every cell is a
//! right prism along the x axis, the axis of the motion. The grid is the
//! transfinite one of the block mesher, put onto its exact extrusion (the
//! axial levels of a zone are set to their uniform values and the nodes
//! of an axial line share one cross-section position), so a layer of
//! cells stays a layer for every position of the body and the overlap of
//! two layerings of a zone is exact: a cross-section area times a length.

use std::ffi::OsStr;

use mesh_algorithms::block::revolved::ring_stack;
use mesh_algorithms::overlap::Options;
use mesh_core::geometry::Vec3;
use mesh_io::MeshDirectory;
use mesh_io::motion::{Transfer, write_transfer};
use mesh_io::vtkhdf::{BLOCK_CELLS, PointField, write_blocked_vtkhdf_with};
use serde_json::{Value, json};

use super::cases::{Case, Layers, MotionConfig, TransferKind};
use super::law::Law;
use super::measure::{Replay, Row, classify, closure, row_problem, weight_problems};
use super::seal;
use super::transfer::operator;
use super::{
    ATTRIBUTE_EPOCH, ATTRIBUTE_FORMAT, ATTRIBUTE_VERSION, BUNDLE_FORMAT, BUNDLE_FORMAT_VERSION,
    Body, BundleIndex, Certificate, CertificateEpoch, Closure, DEFINITIONS, EVENT_LAYERS,
    EVENT_POLYHEDRAL, Epoch, Event, EventCells, Expected, ExpectedVolume, FileDigest, Generator,
    INDEX_FILE, LawCheck, Parameter, Region, Seal, config_error, epoch_file, transfer_file,
    weight_array,
};
use crate::block::{self, TopologyFile, VolumeAlgorithm};
use crate::{EngineError, ErrorCode};

/// More epochs than this in one cycle is a configuration error.
const MAX_EPOCHS: usize = 400;
/// The angles of `expected.domain_volume` per epoch.
const EXPECTED_PER_EPOCH: usize = 5;
/// How far the exact extrusion may lie from the transfinite grid, relative
/// to the largest radius: round-off only.
const EXTRUSION_TOLERANCE: f64 = 1e-9;
/// Layer planes of two meshes closer than this (relative to the height of
/// the zone) are one plane.
const PLANE_TOLERANCE: f64 = 1e-12;

fn failed(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::GenerationFailed, message)
}

/// The part of the cycle one mesh serves.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Plan {
    start: f64,
    end: f64,
    layers: usize,
    /// The valve is closed: the mesh is cut along the seat.
    closed: bool,
}

fn wanted(l: &Layers, height: f64) -> usize {
    ((height / l.spacing).round().max(1.0) as usize).max(l.min)
}

/// The epochs of the cycle (section 8 of the format page): one without
/// `layers`; with them a new epoch whenever a layer of the layered zone
/// leaves `spacing / growth` to `spacing * growth`. A valve that closes
/// adds an event where it closes and one where it opens; those keep the
/// layers, so that they hand every cell over as it is.
fn plan(case: &Case, law: &Law) -> Result<Vec<Plan>, EngineError> {
    let height = |theta: f64| -> Result<f64, EngineError> {
        let h = case.layered_height(law.s(theta));
        let stations = case.stations(law.s(theta));
        if h > 0.0 && stations.windows(2).all(|w| w[1] > w[0]) {
            Ok(h)
        } else {
            Err(config_error(format!(
                "at theta = {theta} the body {} reaches a wall: the stations along the axis are {stations:?}",
                case.body
            )))
        }
    };
    let mut layers = match &case.layers {
        Some(l) => wanted(l, height(0.0)?),
        None => case.axial_cells[case.layered_zone],
    };
    let mut plans = vec![Plan {
        start: 0.0,
        end: case.period,
        layers,
        closed: case.seal.is_some_and(|s| s.closed.holds(0.0)),
    }];
    let steps = (case.period / case.event_step).ceil() as usize;
    let mut angles: Vec<(f64, bool)> = (1..steps)
        .map(|i| (i as f64 * case.event_step, false))
        .collect();
    if let Some(seal) = &case.seal {
        let changes = [seal.closed.from, seal.closed.to];
        angles.retain(|(theta, _)| !changes.contains(theta));
        angles.extend(changes.iter().filter(|c| **c > 0.0).map(|c| (*c, true)));
        angles.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    for (theta, seat) in angles {
        if theta >= case.period {
            break;
        }
        let h = height(theta)?;
        let closed = case.seal.is_some_and(|s| s.closed.holds(theta));
        if seat {
            if let Some(last) = plans.last_mut() {
                last.end = theta;
            }
            plans.push(Plan {
                start: theta,
                end: case.period,
                layers,
                closed,
            });
            continue;
        }
        let Some(l) = &case.layers else {
            continue;
        };
        let thickness = h / layers as f64;
        let thick = thickness > l.spacing * l.growth;
        let thin = thickness < l.spacing / l.growth && layers > l.min;
        let new = wanted(l, h);
        if (thick || thin) && new != layers {
            if let Some(last) = plans.last_mut() {
                last.end = theta;
            }
            plans.push(Plan {
                start: theta,
                end: case.period,
                layers: new,
                closed,
            });
            layers = new;
            if plans.len() > MAX_EPOCHS {
                return Err(config_error(format!(
                    "the cycle needs more than {MAX_EPOCHS} meshes; use a larger layers.spacing or layers.growth"
                )));
            }
        }
    }
    Ok(plans)
}

/// The cells of every epoch of a configuration, for the estimate (AG-15).
pub fn cell_count(config: &MotionConfig) -> Result<usize, EngineError> {
    let case = config.case()?;
    let law = case.law()?;
    Ok(plan(&case, &law)?
        .iter()
        .enumerate()
        .map(|(k, p)| case.stack(0.0, p.layers, k).cell_count())
        .sum())
}

/// A block of an epoch mesh: where its cells are and the node of every
/// axial level of its first column.
struct BlockInfo {
    cells: [usize; 3],
    first_cell: usize,
    zone: usize,
    band: usize,
    levels: Vec<usize>,
}

/// An epoch: its mesh (in the replay), where it rests and its blocks.
struct EpochData {
    replay: Replay,
    rest_s: f64,
    blocks: Vec<BlockInfo>,
    summary: Value,
    patches: Value,
}

/// The mesh of epoch `k`, planned as `plan`, at the law value `s` with its
/// weights.
fn epoch(
    case: &Case,
    bodies: &[Body],
    seals: &[Seal],
    s: f64,
    plan: &Plan,
    k: usize,
) -> Result<EpochData, EngineError> {
    let layers = plan.layers;
    let spec = case.stack(s, layers, k);
    let stack =
        ring_stack(&spec, &|face| (case.patch_of)(face).to_string()).map_err(config_error)?;
    let mut file = TopologyFile::from_topology(&stack.topology, None);
    for patch in &mut file.patches {
        patch.role = Some(case.role(&patch.name));
    }
    let (mut grid, _) = block::grid(&file, &VolumeAlgorithm::Tfi)?;

    // The exact extrusion: levels and weights from the stations, one
    // cross-section position per axial line.
    let n = grid.points.len();
    let mut x = vec![f64::NAN; n];
    let mut weight = vec![f64::NAN; n];
    let mut line: Vec<usize> = (0..n).collect();
    fn root(line: &mut [usize], mut i: usize) -> usize {
        while line[i] != i {
            line[i] = line[line[i]];
            i = line[i];
        }
        i
    }
    let mut blocks = Vec::with_capacity(grid.blocks.len());
    let mut next_cell = 0;
    for range in &grid.blocks {
        let [ni, nj, nk] = range.cells;
        let zone = *stack
            .block_zone
            .get(range.block)
            .ok_or_else(|| failed("the grid names a block the stack does not have"))?;
        let band = stack.block_band.get(range.block).copied().unwrap_or(0);
        if range.first_cell != next_cell {
            return Err(failed(
                "the blocks of the grid are not in the order of their cells",
            ));
        }
        next_cell += ni * nj * nk;
        let (x0, x1) = (spec.stations[zone], spec.stations[zone + 1]);
        let (w0, w1) = (case.station_weights[zone], case.station_weights[zone + 1]);
        let at = |level: usize| {
            if level == 0 {
                (x0, w0)
            } else if level == nk {
                (x1, w1)
            } else {
                let t = level as f64 / nk as f64;
                (x0 + (x1 - x0) * t, w0 + (w1 - w0) * t)
            }
        };
        let mut levels = Vec::with_capacity(nk + 1);
        for k in 0..nk {
            for c in 0..ni * nj {
                let hex = grid.hexes[range.first_cell + c + ni * nj * k];
                for slot in 0..4 {
                    for (node, level) in [(hex[slot], k), (hex[slot + 4], k + 1)] {
                        let (xn, wn) = at(level);
                        if !x[node].is_nan() && (x[node] != xn || weight[node] != wn) {
                            return Err(failed(
                                "two blocks disagree on the level of a node they share",
                            ));
                        }
                        x[node] = xn;
                        weight[node] = wn;
                    }
                    let (a, b) = (root(&mut line, hex[slot]), root(&mut line, hex[slot + 4]));
                    // the smaller number stays the root
                    line[a.max(b)] = a.min(b);
                }
                if c == 0 {
                    levels.push(hex[0]);
                    if k + 1 == nk {
                        levels.push(hex[4]);
                    }
                }
            }
        }
        blocks.push(BlockInfo {
            cells: range.cells,
            first_cell: range.first_cell,
            zone,
            band,
            levels,
        });
    }
    let scale = spec.radii.last().copied().unwrap_or(1.0);
    let mut shift = 0.0f64;
    for (i, &level) in x.iter().enumerate() {
        let r = root(&mut line, i);
        let new = Vec3::new(level, grid.points[r].y, grid.points[r].z);
        if !new.is_finite() {
            return Err(failed("a node of the grid belongs to no cell"));
        }
        shift = shift.max((new - grid.points[i]).length());
        grid.points[i] = new;
    }
    if shift.is_nan() || shift > EXTRUSION_TOLERANCE * scale {
        return Err(failed(format!(
            "the transfinite grid is not an extrusion along the axis: a node lies {shift:e} m from its place"
        )));
    }

    let (_, mut mesh, _) = block::validate(&file, &grid)?;
    let closed: Vec<String> = match &case.seal {
        Some(seat) if plan.closed => {
            // the faces of the gap between the bands on the two sides
            let mut side = vec![None; mesh.cell_count()];
            for b in blocks.iter().filter(|b| b.zone == case.layered_zone) {
                let [ni, nj, nk] = b.cells;
                side[b.first_cell..b.first_cell + ni * nj * nk]
                    .fill(Some(usize::from(b.band > seat.band)));
            }
            let (cut, origin) = seal::cut(
                &mesh,
                &|owner, neighbour| match (side[owner], side[neighbour]) {
                    (Some(a), Some(b)) if a != b => Some(a),
                    _ => None,
                },
                seat.patches,
            )
            .map_err(failed)?;
            mesh = cut;
            weight = seal::carry(&weight, &origin);
            vec![seat.name.to_string()]
        }
        _ => Vec::new(),
    };
    let weights = vec![weight];
    let sliding: Vec<String> = case.sliding.iter().map(|s| s.to_string()).collect();
    let fixed: Vec<String> = case.fixed.iter().map(|s| s.to_string()).collect();
    let kinds = classify(&mesh, bodies, &sliding, &fixed, seals, &closed).map_err(failed)?;
    if let Some(problem) = weight_problems(&mesh, bodies, &weights, &kinds, 1).first() {
        return Err(failed(problem));
    }
    let summary = serde_json::to_value(mesh.summary())
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    let patches = serde_json::to_value(&mesh.patches)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    Ok(EpochData {
        replay: Replay::new(mesh, weights, &kinds),
        rest_s: s,
        blocks,
        summary,
        patches,
    })
}

/// The angles an epoch is certified at: the ends of its valid range, its
/// start, and every multiple of `step` between the ends.
pub(crate) fn certificate_angles(
    valid_from: f64,
    start: f64,
    valid_to: f64,
    step: f64,
) -> Vec<f64> {
    let mut angles = vec![valid_from, start, valid_to];
    let first = (valid_from / step).ceil() as i64;
    let last = (valid_to / step).floor() as i64;
    angles.extend((first..=last).map(|k| k as f64 * step));
    angles.sort_by(f64::total_cmp);
    angles.dedup_by(|b, a| (*b - *a).abs() <= 1e-9 * step);
    angles
}

/// The layer planes of a block: x of every axial level.
fn planes(block: &BlockInfo, points: &[Vec3]) -> Vec<f64> {
    block.levels.iter().map(|&n| points[n].x).collect()
}

/// The transfer of an event between two layerings of the same stack: the
/// blocks with the same axial count are identity cells, the others get
/// the exact overlaps of their layers, column by column.
#[allow(clippy::too_many_arguments)]
fn layer_transfer(
    old: &EpochData,
    old_points: &[Vec3],
    old_cells: &[(f64, Vec3)],
    new: &EpochData,
    new_points: &[Vec3],
    theta: f64,
    from_epoch: usize,
    to_epoch: usize,
) -> Result<Transfer, EngineError> {
    if old.blocks.len() != new.blocks.len() {
        return Err(failed("two epochs differ in their blocks"));
    }
    let mut t = Transfer {
        from_epoch,
        to_epoch,
        theta,
        from_cells: old_cells.len(),
        identity: vec![None; new.replay.mesh.cell_count()],
        rows: Vec::new(),
        offsets: vec![0],
        columns: Vec::new(),
        volumes: Vec::new(),
        centroids: Vec::new(),
    };
    for (a, b) in old.blocks.iter().zip(&new.blocks) {
        let ([ni, nj, nka], [nib, njb, nkb]) = (a.cells, b.cells);
        if ni != nib || nj != njb || a.zone != b.zone {
            return Err(failed("two epochs differ in the cross-section of a block"));
        }
        if nka == nkb {
            for c in 0..ni * nj * nka {
                t.identity[b.first_cell + c] = Some(a.first_cell + c);
            }
            continue;
        }
        let old_planes = planes(a, old_points);
        let mut new_planes = planes(b, new_points);
        let (Some(&low), Some(&high)) = (old_planes.first(), old_planes.last()) else {
            return Err(failed("a block has no layers"));
        };
        let tolerance = PLANE_TOLERANCE * (high - low);
        for plane in &mut new_planes {
            if let Some(&same) = old_planes
                .iter()
                .find(|&&o| (o - *plane).abs() <= tolerance)
            {
                *plane = same;
            }
        }
        if new_planes.first() != Some(&low) || new_planes.last() != Some(&high) {
            return Err(failed(format!(
                "the two meshes of the event at theta = {theta} do not fill the same zone: {low:e} to {high:e} against {:?} to {:?}",
                new_planes.first(),
                new_planes.last()
            )));
        }
        for m in 0..nkb {
            let (b0, b1) = (new_planes[m], new_planes[m + 1]);
            for c in 0..ni * nj {
                t.rows.push(b.first_cell + c + ni * nj * m);
                for k in 0..nka {
                    let (a0, a1) = (old_planes[k], old_planes[k + 1]);
                    let (lo, hi) = (a0.max(b0), a1.min(b1));
                    if hi > lo {
                        let i = a.first_cell + c + ni * nj * k;
                        let (volume, centroid) = old_cells[i];
                        t.columns.push(i);
                        t.volumes.push(volume / (a1 - a0) * (hi - lo));
                        t.centroids
                            .push(Vec3::new(0.5 * (lo + hi), centroid.y, centroid.z));
                    }
                }
                t.offsets.push(t.columns.len());
            }
        }
    }
    match t.problem() {
        Some(problem) => Err(failed(format!(
            "the transfer at theta = {theta}: {problem}"
        ))),
        None => Ok(t),
    }
}

/// Build the bundle of `config` into the new directory `name`. Returns the
/// report of the build: epochs, events, the worst certificate numbers and
/// the files with their BLAKE3 digest.
pub fn build(
    config: &MotionConfig,
    dir: &MeshDirectory,
    name: &OsStr,
) -> Result<Value, EngineError> {
    let case = config.case()?;
    let law = case.law()?;
    let plans = plan(&case, &law)?;
    let serial = |e: serde_json::Error| EngineError::new(ErrorCode::SerializationFailed, e);

    let (check_theta, check_s) = law.check_values();
    let bodies = vec![Body {
        name: case.body.to_string(),
        patches: case.body_patches.iter().map(|p| p.to_string()).collect(),
        sliding_patches: case.body_sliding.iter().map(|p| p.to_string()).collect(),
        axis: [case.axis.x, case.axis.y, case.axis.z],
        motion: case.law.clone(),
        check: LawCheck {
            theta: check_theta,
            s: check_s,
        },
    }];
    let seals: Vec<Seal> = case
        .seal
        .iter()
        .map(|s| Seal {
            name: s.name.to_string(),
            body: Some(case.body.to_string()),
            patches: s.patches.map(String::from).to_vec(),
        })
        .collect();
    let regions: Vec<Region> = case
        .seal
        .iter()
        .flat_map(|s| s.regions)
        .map(|(name, patch)| Region {
            name: name.to_string(),
            patch: patch.to_string(),
        })
        .collect();
    let hint = if case.layers.is_some() {
        "use a smaller layers.growth, or relax `limits`"
    } else {
        "give `layers` so the mesh is renewed during the cycle, or relax `limits`"
    };

    // every epoch: mesh, weights, certificate, expected volumes
    let mut epochs = Vec::with_capacity(plans.len());
    let mut index_epochs = Vec::with_capacity(plans.len());
    let mut certificate = Vec::with_capacity(plans.len());
    let mut expected = ExpectedVolume::default();
    let mut worst: Option<Row> = None;
    for (k, p) in plans.iter().enumerate() {
        let rest_s = law.s(p.start);
        let mut data = epoch(&case, &bodies, &seals, rest_s, p, k)?;
        let (valid_from, valid_to) = (p.start - case.overlap, p.end);
        let mut rows = CertificateEpoch {
            index: k,
            ..CertificateEpoch::default()
        };
        for theta in certificate_angles(valid_from, p.start, valid_to, case.certificate_step) {
            data.replay.move_to(&[case.axis * (law.s(theta) - rest_s)]);
            let row = data.replay.row(&data.replay.cells());
            if let Some(problem) = row_problem(&row, &case.limits) {
                return Err(config_error(format!(
                    "epoch {k} ({} to {} degrees, {} layers) at theta = {theta}: {problem}; {hint}",
                    p.start, p.end, p.layers
                )));
            }
            rows.theta.push(theta);
            rows.domain_volume.push(row.domain_volume);
            rows.min_volume_ratio.push(row.min_volume_ratio);
            rows.max_non_orthogonality_deg
                .push(row.max_non_orthogonality_deg);
            rows.max_aspect_ratio.push(row.max_aspect_ratio);
            rows.min_clearance.push(row.min_clearance);
            rows.max_boundary_deviation.push(row.max_boundary_deviation);
            worst = Some(match worst {
                None => row,
                Some(w) => Row {
                    domain_volume: w.domain_volume.min(row.domain_volume),
                    min_volume_ratio: w.min_volume_ratio.min(row.min_volume_ratio),
                    max_non_orthogonality_deg: w
                        .max_non_orthogonality_deg
                        .max(row.max_non_orthogonality_deg),
                    max_aspect_ratio: w.max_aspect_ratio.max(row.max_aspect_ratio),
                    min_clearance: match (w.min_clearance, row.min_clearance) {
                        (Some(a), Some(b)) => Some(a.min(b)),
                        (a, b) => a.or(b),
                    },
                    max_boundary_deviation: w
                        .max_boundary_deviation
                        .max(row.max_boundary_deviation),
                },
            });
        }
        for i in 0..EXPECTED_PER_EPOCH {
            let theta = p.start + (p.end - p.start) * i as f64 / (EXPECTED_PER_EPOCH - 1) as f64;
            data.replay.move_to(&[case.axis * (law.s(theta) - rest_s)]);
            expected.theta.push(theta);
            expected.epoch.push(k);
            expected
                .value
                .push(data.replay.cells().iter().map(|c| c.0).sum());
        }
        data.replay.reset();
        index_epochs.push(Epoch {
            index: k,
            mesh: epoch_file(k),
            rest: p.start,
            start: p.start,
            end: p.end,
            valid_from,
            valid_to,
            cells: data.replay.mesh.cell_count(),
            points: data.replay.mesh.points.len(),
            weights: [(case.body.to_string(), weight_array(case.body))].into(),
            closed_seals: seals
                .iter()
                .filter(|_| p.closed)
                .map(|s| s.name.clone())
                .collect(),
        });
        certificate.push(rows);
        epochs.push(data);
    }

    // every event: the transfer and how it closes
    let mut transfers: Vec<Transfer> = Vec::new();
    let mut events = Vec::new();
    // per event what the polyhedral overlap did, for the result
    let mut methods: Vec<Option<Value>> = Vec::new();
    if epochs.len() > 1 {
        for from in 0..epochs.len() {
            let to = (from + 1) % epochs.len();
            let theta = plans[from].end;
            let arrive = if to == 0 { theta - case.period } else { theta };
            let step = |e: &EpochData, angle: f64| [case.axis * (law.s(angle) - e.rest_s)];
            let s = step(&epochs[from], theta);
            epochs[from].replay.move_to(&s);
            let s = step(&epochs[to], arrive);
            epochs[to].replay.move_to(&s);
            let (old, new) = (&epochs[from], &epochs[to]);
            let (t, c, domain, method) = match case.transfer {
                TransferKind::Layers => {
                    let (old_cells, new_cells) = (old.replay.cells(), new.replay.cells());
                    let t = layer_transfer(
                        old,
                        &old.replay.mesh.points,
                        &old_cells,
                        new,
                        &new.replay.mesh.points,
                        theta,
                        from,
                        to,
                    )?;
                    let c: Closure = closure(&t, &old_cells, &new_cells);
                    let (v_old, v_new): (f64, f64) = (
                        old_cells.iter().map(|c| c.0).sum(),
                        new_cells.iter().map(|c| c.0).sum(),
                    );
                    (t, c, (v_new - v_old).abs() / v_old, None)
                }
                TransferKind::Polyhedral => {
                    let op = operator(
                        &old.replay.mesh,
                        &new.replay.mesh,
                        theta,
                        from,
                        to,
                        Options::default(),
                    )?;
                    let method = op.method();
                    (op.transfer, op.closure, op.domain, Some(method))
                }
            };
            epochs[from].replay.reset();
            epochs[to].replay.reset();
            if !(c.worst() <= case.limits.closure && domain <= case.limits.closure) {
                return Err(failed(format!(
                    "the transfer of the event at theta = {theta} does not close: rows {:e}, columns {:e}, moments {:e}, identity {:e}, domain volume {domain:e} (limit {:e})",
                    c.rows, c.columns, c.moments, c.identity, case.limits.closure
                )));
            }
            methods.push(method);
            let (seals_closed, seals_opened) =
                seal::changes(&index_epochs[from], &index_epochs[to]);
            // one seal: it parts and joins the two regions it lies between
            let pair = |changed: &[String]| -> Vec<[String; 2]> {
                match &regions[..] {
                    [a, b] if !changed.is_empty() => vec![[a.name.clone(), b.name.clone()]],
                    _ => Vec::new(),
                }
            };
            events.push(Event {
                index: from,
                theta,
                from,
                to,
                kind: match case.transfer {
                    TransferKind::Layers => EVENT_LAYERS,
                    TransferKind::Polyhedral => EVENT_POLYHEDRAL,
                }
                .to_string(),
                transfer: transfer_file(from),
                cells: EventCells {
                    identity: t.identity.iter().flatten().count(),
                    rows: t.rows.len(),
                    pairs: t.columns.len(),
                },
                closure: c,
                regions_joined: pair(&seals_opened),
                regions_split: pair(&seals_closed),
                seals_opened,
                seals_closed,
            });
            transfers.push(t);
        }
    }

    // the files
    let fail = crate::handoff::stream_error;
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    let array = weight_array(case.body);
    for (k, data) in epochs.iter().enumerate() {
        let metadata = [
            ("koflcraft_version", env!("CARGO_PKG_VERSION").to_string()),
            ("koflcraft_algorithm", block::ALGORITHM.to_string()),
            (ATTRIBUTE_FORMAT, BUNDLE_FORMAT.to_string()),
            (ATTRIBUTE_VERSION, BUNDLE_FORMAT_VERSION.to_string()),
            (ATTRIBUTE_EPOCH, k.to_string()),
        ];
        let fields: Vec<PointField<'_>> = data
            .replay
            .weights()
            .iter()
            .map(|values| PointField {
                name: &array,
                values,
            })
            .collect();
        bundle
            .stream(&epoch_file(k), |w| {
                write_blocked_vtkhdf_with(&data.replay.mesh, &metadata, &fields, BLOCK_CELLS, w)
            })
            .map_err(fail)?;
    }
    for (k, t) in transfers.iter().enumerate() {
        bundle
            .stream(&transfer_file(k), |w| write_transfer(t, w))
            .map_err(fail)?;
    }
    let around = 4 * case.core_cells;
    let index = BundleIndex {
        format: BUNDLE_FORMAT.to_string(),
        format_version: BUNDLE_FORMAT_VERSION.to_string(),
        generator: Generator {
            program: "koflcraft".to_string(),
            version: env!("CARGO_PKG_VERSION").to_string(),
            tool: "motion.build".to_string(),
            case: case.name.to_string(),
            config: serde_json::to_value(config.resolved()).map_err(serial)?,
        },
        parameter: Parameter {
            name: "crank_angle".to_string(),
            unit: "deg".to_string(),
            period: case.period,
        },
        bodies,
        sliding_patches: case.sliding.iter().map(|p| p.to_string()).collect(),
        fixed_patches: case.fixed.iter().map(|p| p.to_string()).collect(),
        seals,
        regions,
        epochs: index_epochs,
        events,
        certificate: Certificate {
            limits: case.limits,
            definitions: DEFINITIONS.to_string(),
            epochs: certificate,
        },
        expected: Expected {
            domain_volume: expected,
        },
        files: bundle
            .files()
            .iter()
            .map(|(path, blake3)| FileDigest {
                path: path.clone(),
                blake3: blake3.clone(),
            })
            .collect(),
        limitations: vec![
            format!(
                "a generated test geometry: every circle is a polygon of {around} sides, so volumes and areas are those of the polygons"
            ),
            "boundary faces have no transfer (/faces is reserved): after an event the solver takes boundary values from its boundary conditions".to_string(),
            match case.transfer {
                TransferKind::Layers => "events are changes of the cell layers of one zone, handed over by exact layer overlaps (kind `layers`)",
                TransferKind::Polyhedral => "events hand over by overlaps of general polyhedra (kind `polyhedral`): closed to the limit of the certificate, not exact to the last bit as layer overlaps are",
            }
            .to_string(),
            if case.seal.is_some() {
                "a closed valve rests at its smallest lift: the gap stays in the mesh, cut along the edge of the port, so the volume of the gap is never zero"
            } else {
                "no valve of this bundle closes: it has no seals and no regions"
            }
            .to_string(),
            "flow accuracy on these meshes is untested".to_string(),
        ],
    };
    let mut text = serde_json::to_vec_pretty(&index).map_err(serial)?;
    text.push(b'\n');
    bundle
        .stream(INDEX_FILE, |w| w.write_all(&text))
        .map_err(fail)?;

    // the evidence: the first epoch's mesh as for any bundle, and every epoch
    let evidence =
        crate::handoff::evidence(&epochs[0].replay.mesh, "motion.build", bundle.files())?;
    let mut evidence: Value = serde_json::from_slice(&evidence).map_err(serial)?;
    evidence["motion"] = json!({
        "index": INDEX_FILE, "format": BUNDLE_FORMAT, "format_version": BUNDLE_FORMAT_VERSION,
    });
    evidence["meshes"] = epochs
        .iter()
        .enumerate()
        .map(|(k, e)| json!({"file": epoch_file(k), "summary": e.summary, "patches": e.patches}))
        .collect();
    let mut evidence = serde_json::to_vec_pretty(&evidence).map_err(serial)?;
    evidence.push(b'\n');
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    let files = bundle.finish();

    let worst = worst.map(|w| {
        json!({
            "min_volume_ratio": w.min_volume_ratio,
            "max_non_orthogonality_deg": w.max_non_orthogonality_deg,
            "max_aspect_ratio": w.max_aspect_ratio,
            "min_clearance": w.min_clearance,
            "max_boundary_deviation": w.max_boundary_deviation,
        })
    });
    Ok(json!({
        "bundle_format": BUNDLE_FORMAT,
        "bundle_format_version": BUNDLE_FORMAT_VERSION,
        "case": case.name,
        "period": case.period,
        "cells": index.epochs.iter().map(|e| e.cells).sum::<usize>(),
        "epochs": index.epochs.iter().map(|e| json!({
            "index": e.index, "mesh": e.mesh, "start": e.start, "end": e.end,
            "cells": e.cells, "points": e.points, "closed_seals": e.closed_seals,
        })).collect::<Vec<_>>(),
        "events": index.events.iter().zip(&methods).map(|(e, method)| {
            let mut event = json!({
                "index": e.index, "theta": e.theta, "from": e.from, "to": e.to, "kind": e.kind,
                "transfer": e.transfer, "cells": e.cells, "closure": e.closure,
                "seals_closed": e.seals_closed, "seals_opened": e.seals_opened,
            });
            if let Some(method) = method {
                event["method"] = method.clone();
            }
            event
        }).collect::<Vec<_>>(),
        "certificate": {"limits": index.certificate.limits, "worst": worst},
        "limitations": index.limitations,
        "files": files.iter().map(|(path, blake3)| json!({"path": path, "blake3": blake3})).collect::<Vec<_>>(),
    }))
}
