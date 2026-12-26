//! `motion.check`: replay a motion bundle from its files alone
//! (`docs/motion-bundle.md`, section 8). Nothing of the build is trusted:
//! the digests are computed again, every law is evaluated against its
//! check values, every mesh is read back and its weights are held against
//! the four patch lists, every certificate row and expected volume is
//! computed again from the moved nodes, and every transfer is measured.
//!
//! A bundle that cannot be read at all (a missing file, a wrong digest, an
//! unknown version, a reserved field in use) is an error (`MOT002`). A
//! bundle that reads but fails a check gives a report with `passed:
//! false` and every failure as a sentence; the tool turns that into
//! `MOT003`.

use std::collections::BTreeMap;

use mesh_core::geometry::Vec3;
use mesh_io::motion::{read_epoch, read_transfer};
use serde_json::{Value, json};

use super::law::Law;
use super::measure::{Replay, Row, classify, closure, row_problem, weight_problems};
use super::seal;
use super::{
    ATTRIBUTE_EPOCH, ATTRIBUTE_FORMAT, ATTRIBUTE_VERSION, BUNDLE_FORMAT, BundleIndex, EVENT_LAYERS,
    EVENT_POLYHEDRAL, INDEX_FILE, READ_FORMAT_VERSIONS, bundle_error,
};
use crate::EngineError;

/// Relative tolerance of a law against its check values, of the largest |s|.
const LAW_TOLERANCE: f64 = 1e-12;
/// Relative tolerance of a volume computed again.
const VOLUME_TOLERANCE: f64 = 1e-12;
/// Tolerance of angles (degrees) that must be the same angle.
const ANGLE_TOLERANCE: f64 = 1e-9;
/// How many sentences one kind of failure may add per epoch.
const FAILURES_PER_KIND: usize = 5;

fn close(a: f64, b: f64, relative: f64, absolute: f64) -> bool {
    (a - b).abs() <= absolute + relative * a.abs().max(b.abs())
}

fn plain_name(name: &str) -> bool {
    !name.is_empty()
        && name != "."
        && name != ".."
        && !name.contains(['/', '\\'])
        && name != INDEX_FILE
}

fn body_name(name: &str) -> bool {
    !name.is_empty()
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
}

/// The largest difference of each certificate number against the file.
#[derive(Default)]
struct Differences {
    domain_volume: f64,
    min_volume_ratio: f64,
    max_non_orthogonality_deg: f64,
    max_aspect_ratio: f64,
    min_clearance: f64,
    max_boundary_deviation: f64,
}

/// Read the bundle through `read` (a file of the bundle by its name) and
/// replay it. See the module text for what is an error and what a report.
pub fn check(read: &mut dyn FnMut(&str) -> Result<Vec<u8>, String>) -> Result<Value, EngineError> {
    let bytes = read(INDEX_FILE).map_err(|e| bundle_error(format!("{INDEX_FILE}: {e}")))?;
    let raw: Value = serde_json::from_slice(&bytes)
        .map_err(|e| bundle_error(format!("{INDEX_FILE} is not JSON: {e}")))?;
    if raw["format"] != BUNDLE_FORMAT {
        return Err(bundle_error(format!(
            "{INDEX_FILE} is not a motion bundle: its format is {}, not {BUNDLE_FORMAT}",
            raw["format"]
        )));
    }
    let Some(version) = raw["format_version"]
        .as_str()
        .filter(|v| READ_FORMAT_VERSIONS.contains(v))
    else {
        return Err(bundle_error(format!(
            "this build reads format_version {} of {BUNDLE_FORMAT}, the bundle has {}; build the bundle again with this version of KoflCraft",
            READ_FORMAT_VERSIONS.join(" and "),
            raw["format_version"]
        )));
    };
    let version = version.to_string();
    let has_knots = raw.get("knots").is_some()
        || raw["epochs"]
            .as_array()
            .is_some_and(|e| e.iter().any(|e| e.get("knots").is_some()));
    if has_knots {
        return Err(bundle_error(
            "the bundle uses `knots`, which the format reserves and no reader may ignore",
        ));
    }
    let index: BundleIndex = serde_json::from_value(raw).map_err(|e| {
        bundle_error(format!(
            "{INDEX_FILE} does not follow format {version}: {e}"
        ))
    })?;
    if index.parameter.unit != "deg" {
        return Err(bundle_error(format!(
            "the unit of the cycle parameter is {}; format {version} knows deg",
            index.parameter.unit
        )));
    }
    let period = index.parameter.period;
    if !(period.is_finite() && period > 0.0) {
        return Err(bundle_error("the period is not a positive number"));
    }
    if index.epochs.is_empty() || index.bodies.is_empty() {
        return Err(bundle_error("the bundle has no epoch or no body"));
    }
    for event in &index.events {
        if event.kind != EVENT_LAYERS && event.kind != EVENT_POLYHEDRAL {
            return Err(bundle_error(format!(
                "event {} has the kind {:?}; the format has {EVENT_LAYERS:?} and {EVENT_POLYHEDRAL:?}",
                event.index, event.kind
            )));
        }
    }

    if let Some(problem) = seal::index_problem(&index, !["0.2", "0.3"].contains(&&*version)) {
        return Err(bundle_error(problem));
    }

    // the files and their digests
    let mut files: BTreeMap<&str, Vec<u8>> = BTreeMap::new();
    for file in &index.files {
        if !plain_name(&file.path) {
            return Err(bundle_error(format!(
                "the file name {:?} is not a plain name inside the bundle",
                file.path
            )));
        }
        let bytes = read(&file.path).map_err(|e| bundle_error(format!("{}: {e}", file.path)))?;
        let digest = crate::file_digest(&bytes);
        if digest != file.blake3 {
            return Err(bundle_error(format!(
                "the file {} has the BLAKE3 digest {digest}, but {INDEX_FILE} says {}: the file changed after the build",
                file.path, file.blake3
            )));
        }
        if files.insert(&file.path, bytes).is_some() {
            return Err(bundle_error(format!(
                "the file {} is listed twice",
                file.path
            )));
        }
    }
    let file = |name: &str| {
        files.get(name).ok_or_else(|| {
            bundle_error(format!(
                "{name} is used by the bundle but has no digest in `files`"
            ))
        })
    };

    let mut failures: Vec<String> = Vec::new();

    // the laws against their check values
    let mut laws = Vec::with_capacity(index.bodies.len());
    let mut law_reports = Vec::new();
    for (b, body) in index.bodies.iter().enumerate() {
        if !body_name(&body.name) || index.bodies[..b].iter().any(|o| o.name == body.name) {
            return Err(bundle_error(format!(
                "the body name {:?} is taken or holds other characters than letters, digits, _ and -",
                body.name
            )));
        }
        let law = Law::new(&body.motion, period)
            .map_err(|e| bundle_error(format!("the motion law of {}: {e}", body.name)))?;
        let axis = Vec3::new(body.axis[0], body.axis[1], body.axis[2]);
        let off = (axis.length() - 1.0).abs();
        if off.is_nan() || off > 1e-12 {
            failures.push(format!(
                "the axis of {} has the length {}, not 1",
                body.name,
                axis.length()
            ));
        }
        let n = body.check.theta.len();
        if n == 0 || body.check.s.len() != n {
            failures.push(format!("{} has no check values for its law", body.name));
        }
        let scale = body
            .check
            .s
            .iter()
            .map(|s| s.abs())
            .fold(law.largest(), f64::max);
        let tolerance = LAW_TOLERANCE * scale;
        let mut largest = 0.0f64;
        for (theta, s) in body.check.theta.iter().zip(&body.check.s) {
            let d = (law.s(*theta) - s).abs();
            largest = if d.is_nan() {
                f64::INFINITY
            } else {
                largest.max(d)
            };
        }
        let passed = largest <= tolerance;
        if !passed {
            failures.push(format!(
                "the law of {} differs from its check values by {largest:e} m (tolerance {tolerance:e})",
                body.name
            ));
        }
        law_reports.push(json!({
            "body": body.name, "angles": n, "largest_difference": largest,
            "tolerance": tolerance, "passed": passed,
        }));
        laws.push((law, axis));
    }
    let steps = |rest: f64, theta: f64| -> Vec<Vec3> {
        laws.iter()
            .map(|(law, axis)| *axis * (law.s(theta) - law.s(rest)))
            .collect()
    };

    // the epochs: chain, files, weights
    let n_epochs = index.epochs.len();
    let mut replays: Vec<Option<Replay>> = Vec::with_capacity(n_epochs);
    let mut epoch_reports = Vec::with_capacity(n_epochs);
    // per epoch the connected part of the mesh every named region lies in
    let mut parts: Vec<BTreeMap<String, usize>> = Vec::with_capacity(n_epochs);
    for (k, e) in index.epochs.iter().enumerate() {
        let before = failures.len();
        if e.index != k {
            failures.push(format!("epoch {k} has the index {}", e.index));
        }
        let ordered = e.end > e.start
            && e.valid_from <= e.start
            && e.valid_to >= e.end
            && e.rest >= e.valid_from
            && e.rest <= e.valid_to;
        if !ordered {
            failures.push(format!(
                "epoch {k}: start, end, rest and the valid range are not in order"
            ));
        }
        if e.start - e.valid_from > period || e.valid_to - e.end > period {
            failures.push(format!(
                "epoch {k}: the valid range {} to {} reaches more than one period beyond start or end",
                e.valid_from, e.valid_to
            ));
        }
        if let Some(next) = index.epochs.get(k + 1)
            && !close(next.start, e.end, 0.0, ANGLE_TOLERANCE)
        {
            failures.push(format!(
                "epoch {} starts at {}, but epoch {k} ends at {}",
                k + 1,
                next.start,
                e.end
            ));
        }
        let epoch =
            read_epoch(file(&e.mesh)?).map_err(|err| bundle_error(format!("{}: {err}", e.mesh)))?;
        for (name, want) in [
            (ATTRIBUTE_FORMAT, BUNDLE_FORMAT.to_string()),
            (ATTRIBUTE_VERSION, version.clone()),
            (ATTRIBUTE_EPOCH, k.to_string()),
        ] {
            if epoch.attributes.get(name) != Some(&want) {
                failures.push(format!(
                    "{}: the attribute {name} is {:?}, not {want}",
                    e.mesh,
                    epoch.attributes.get(name)
                ));
            }
        }
        let (cells, points) = (epoch.mesh.cell_count(), epoch.mesh.points.len());
        if cells != e.cells || points != e.points {
            failures.push(format!(
                "{} holds {cells} cells and {points} points, {INDEX_FILE} says {} and {}",
                e.mesh, e.cells, e.points
            ));
        }
        let mut weights = Vec::with_capacity(index.bodies.len());
        for body in &index.bodies {
            let array = e.weights.get(&body.name).ok_or_else(|| {
                bundle_error(format!("epoch {k} names no weight array for {}", body.name))
            })?;
            let values = epoch
                .point_fields
                .get(array)
                .ok_or_else(|| bundle_error(format!("{} has no point array {array}", e.mesh)))?;
            weights.push(values.clone());
        }
        parts.push(
            seal::named_regions(&epoch.mesh, &index).unwrap_or_else(|problem| {
                failures.push(format!("epoch {k}: {problem}"));
                BTreeMap::new()
            }),
        );
        let replay = match classify(
            &epoch.mesh,
            &index.bodies,
            &index.sliding_patches,
            &index.fixed_patches,
            &index.seals,
            &e.closed_seals,
        ) {
            Ok(kinds) => {
                failures.extend(
                    weight_problems(
                        &epoch.mesh,
                        &index.bodies,
                        &weights,
                        &kinds,
                        FAILURES_PER_KIND,
                    )
                    .into_iter()
                    .map(|p| format!("epoch {k}: {p}")),
                );
                Some(Replay::new(epoch.mesh, weights, &kinds))
            }
            Err(problem) => {
                failures.push(format!("epoch {k}: {problem}"));
                None
            }
        };
        epoch_reports.push(json!({
            "index": k, "mesh": e.mesh, "cells": cells, "points": points,
            "structure_passed": failures.len() == before,
        }));
        replays.push(replay);
    }
    let (first, last) = (&index.epochs[0], &index.epochs[n_epochs - 1]);
    if !close(last.end - first.start, period, 0.0, ANGLE_TOLERANCE) {
        failures.push(format!(
            "the epochs cover {} to {} degrees, which is not one period of {period}",
            first.start, last.end
        ));
    }

    // the certificate, computed again
    if index.certificate.epochs.len() != n_epochs {
        failures.push(format!(
            "the certificate holds {} epochs for {n_epochs}",
            index.certificate.epochs.len()
        ));
    }
    let limits = index.certificate.limits;
    for (k, (rows, e)) in index
        .certificate
        .epochs
        .iter()
        .zip(&index.epochs)
        .enumerate()
    {
        let n = rows.theta.len();
        let complete = rows.index == k
            && n >= 2
            && [
                rows.domain_volume.len(),
                rows.min_volume_ratio.len(),
                rows.max_non_orthogonality_deg.len(),
                rows.max_aspect_ratio.len(),
                rows.min_clearance.len(),
                rows.max_boundary_deviation.len(),
            ]
            .iter()
            .all(|l| *l == n)
            && rows.theta.windows(2).all(|w| w[1] > w[0]);
        if !complete {
            failures.push(format!(
                "the certificate of epoch {k} is incomplete (index, at least two angles, rising, one value of every number per angle)"
            ));
            continue;
        }
        if !(close(rows.theta[0], e.valid_from, 0.0, ANGLE_TOLERANCE)
            && close(rows.theta[n - 1], e.valid_to, 0.0, ANGLE_TOLERANCE))
        {
            failures.push(format!(
                "the certificate of epoch {k} covers {} to {} degrees, not the valid range {} to {}",
                rows.theta[0],
                rows.theta[n - 1],
                e.valid_from,
                e.valid_to
            ));
        }
        let Some(replay) = replays[k].as_mut() else {
            continue;
        };
        let mut d = Differences::default();
        let mut worst: Option<Row> = None;
        let mut said = 0;
        for (i, &theta) in rows.theta.iter().enumerate() {
            replay.move_to(&steps(e.rest, theta));
            let row = replay.row(&replay.cells());
            let mut notes: Vec<String> = Vec::new();
            notes.extend(row_problem(&row, &limits));
            let clearance = match (row.min_clearance, rows.min_clearance[i]) {
                (Some(mine), Some(theirs)) => Some((mine, theirs)),
                (None, None) => None,
                (mine, theirs) => {
                    notes.push(format!(
                        "min_clearance is {mine:?} from the files, the certificate says {theirs:?}"
                    ));
                    None
                }
            };
            let mut differs =
                |name: &str, mine: f64, theirs: f64, rel: f64, abs: f64, d: &mut f64| {
                    let gap = (mine - theirs).abs();
                    *d = if gap.is_nan() {
                        f64::INFINITY
                    } else {
                        d.max(gap)
                    };
                    if !close(mine, theirs, rel, abs) {
                        notes.push(format!(
                            "{name} is {mine:e} from the files, the certificate says {theirs:e}"
                        ));
                    }
                };
            differs(
                "domain_volume",
                row.domain_volume,
                rows.domain_volume[i],
                VOLUME_TOLERANCE,
                0.0,
                &mut d.domain_volume,
            );
            differs(
                "min_volume_ratio",
                row.min_volume_ratio,
                rows.min_volume_ratio[i],
                0.0,
                1e-10,
                &mut d.min_volume_ratio,
            );
            differs(
                "max_non_orthogonality_deg",
                row.max_non_orthogonality_deg,
                rows.max_non_orthogonality_deg[i],
                1e-6,
                1e-4,
                &mut d.max_non_orthogonality_deg,
            );
            differs(
                "max_aspect_ratio",
                row.max_aspect_ratio,
                rows.max_aspect_ratio[i],
                1e-9,
                0.0,
                &mut d.max_aspect_ratio,
            );
            if let Some((mine, theirs)) = clearance {
                differs(
                    "min_clearance",
                    mine,
                    theirs,
                    1e-9,
                    1e-15,
                    &mut d.min_clearance,
                );
            }
            differs(
                "max_boundary_deviation",
                row.max_boundary_deviation,
                rows.max_boundary_deviation[i],
                0.0,
                limits.max_boundary_deviation.max(1e-15),
                &mut d.max_boundary_deviation,
            );
            for note in notes {
                if said < FAILURES_PER_KIND {
                    failures.push(format!("epoch {k} at theta = {theta}: {note}"));
                }
                said += 1;
            }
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
        replay.reset();
        epoch_reports[k]["certificate"] = json!({
            "angles": n,
            "passed": said == 0,
            "worst": worst.map(|w| json!({
                "min_volume_ratio": w.min_volume_ratio,
                "max_non_orthogonality_deg": w.max_non_orthogonality_deg,
                "max_aspect_ratio": w.max_aspect_ratio,
                "min_clearance": w.min_clearance,
                "max_boundary_deviation": w.max_boundary_deviation,
            })),
            "largest_difference": {
                "domain_volume": d.domain_volume,
                "min_volume_ratio": d.min_volume_ratio,
                "max_non_orthogonality_deg": d.max_non_orthogonality_deg,
                "max_aspect_ratio": d.max_aspect_ratio,
                "min_clearance": d.min_clearance,
                "max_boundary_deviation": d.max_boundary_deviation,
            },
        });
    }

    // the expected volumes
    let expected = &index.expected.domain_volume;
    let mut expected_worst = 0.0f64;
    let mut expected_failed = 0;
    if expected.theta.is_empty()
        || expected.epoch.len() != expected.theta.len()
        || expected.value.len() != expected.theta.len()
    {
        failures.push("expected.domain_volume is empty or its lists differ in length".into());
        expected_failed += 1;
    }
    for ((&theta, &k), &value) in expected
        .theta
        .iter()
        .zip(&expected.epoch)
        .zip(&expected.value)
    {
        let Some(e) = index.epochs.get(k) else {
            failures.push(format!("an expected volume names the unknown epoch {k}"));
            expected_failed += 1;
            continue;
        };
        let Some(replay) = replays[k].as_mut() else {
            continue;
        };
        replay.move_to(&steps(e.rest, theta));
        let volume: f64 = replay.cells().iter().map(|c| c.0).sum();
        replay.reset();
        let gap = (volume / value - 1.0).abs();
        expected_worst = if gap.is_nan() {
            f64::INFINITY
        } else {
            expected_worst.max(gap)
        };
        let inside =
            theta >= e.valid_from - ANGLE_TOLERANCE && theta <= e.valid_to + ANGLE_TOLERANCE;
        if !(gap <= VOLUME_TOLERANCE && inside) {
            if expected_failed < FAILURES_PER_KIND {
                failures.push(format!(
                    "the domain volume of epoch {k} at theta = {theta} is {volume:e} from the files, expected {value:e}{}",
                    if inside { "" } else { " (outside the valid range of the epoch)" }
                ));
            }
            expected_failed += 1;
        }
    }

    // the events and their transfers
    let want_events = if n_epochs > 1 { n_epochs } else { 0 };
    if index.events.len() != want_events {
        failures.push(format!(
            "{} events for {n_epochs} epochs: a cycle of several epochs needs one event per epoch, the last one back to epoch 0; one epoch needs none",
            index.events.len()
        ));
    }
    let mut event_reports = Vec::with_capacity(index.events.len());
    for (k, event) in index.events.iter().enumerate() {
        let before = failures.len();
        let to = (k + 1) % n_epochs;
        if event.index != k || event.from != k || event.to != to || k >= n_epochs {
            failures.push(format!(
                "event {k} leads from epoch {} to {}, not from {k} to {to}",
                event.from, event.to
            ));
            continue;
        }
        let (from_epoch, to_epoch) = (&index.epochs[k], &index.epochs[to]);
        if !close(event.theta, from_epoch.end, 0.0, ANGLE_TOLERANCE) {
            failures.push(format!(
                "event {k} is at {} degrees, but epoch {k} ends at {}",
                event.theta, from_epoch.end
            ));
        }
        let t = read_transfer(file(&event.transfer)?)
            .map_err(|e| bundle_error(format!("{}: {e}", event.transfer)))?;
        let counted = (
            t.identity.iter().flatten().count(),
            t.rows.len(),
            t.columns.len(),
        );
        if t.from_epoch != k
            || t.to_epoch != to
            || !close(t.theta, event.theta, 0.0, ANGLE_TOLERANCE)
            || counted != (event.cells.identity, event.cells.rows, event.cells.pairs)
        {
            failures.push(format!(
                "{} is not the transfer of event {k}: its epochs, angle or counts differ from {INDEX_FILE}",
                event.transfer
            ));
        }
        failures.extend(seal::event_problems(event, &parts[k], &parts[to]));
        let mut report = json!({
            "index": k, "theta": event.theta, "from": k, "to": to, "kind": event.kind,
            "transfer": event.transfer,
            "seals_closed": event.seals_closed, "seals_opened": event.seals_opened,
        });
        if t.from_cells != from_epoch.cells || t.to_cells() != to_epoch.cells {
            failures.push(format!(
                "{} is for {} and {} cells, the epochs have {} and {}",
                event.transfer,
                t.from_cells,
                t.to_cells(),
                from_epoch.cells,
                to_epoch.cells
            ));
        } else if replays[k].is_some() && replays[to].is_some() {
            let arrive = if event.theta > to_epoch.valid_to + ANGLE_TOLERANCE {
                event.theta - period
            } else {
                event.theta
            };
            let mut cells_at = |epoch: usize, rest: f64, theta: f64| {
                replays[epoch].as_mut().map_or_else(Vec::new, |replay| {
                    replay.move_to(&steps(rest, theta));
                    let cells = replay.cells();
                    replay.reset();
                    cells
                })
            };
            let old = cells_at(k, from_epoch.rest, event.theta);
            let new = cells_at(to, to_epoch.rest, arrive);
            if old.len() == t.from_cells && new.len() == t.to_cells() {
                let c = closure(&t, &old, &new);
                let (v_old, v_new): (f64, f64) =
                    (old.iter().map(|c| c.0).sum(), new.iter().map(|c| c.0).sum());
                let domain = (v_new - v_old).abs() / v_old;
                if !(c.worst() <= limits.closure && domain <= limits.closure) {
                    failures.push(format!(
                        "the transfer of event {k} does not close: rows {:e}, columns {:e}, moments {:e}, identity {:e}, domain volume {domain:e} (limit {:e})",
                        c.rows, c.columns, c.moments, c.identity, limits.closure
                    ));
                }
                let recorded = event.closure.worst();
                if recorded.is_nan() || recorded > limits.closure {
                    failures.push(format!(
                        "{INDEX_FILE} records a closure of event {k} above the limit"
                    ));
                }
                report["closure"] = json!(c);
                report["domain_volume_change"] = json!(domain);
                report["cells"] = json!(event.cells);
            }
        }
        report["passed"] = json!(failures.len() == before);
        event_reports.push(report);
    }

    let passed = failures.is_empty();
    Ok(json!({
        "bundle_format": BUNDLE_FORMAT,
        "bundle_format_version": version,
        "case": index.generator.case,
        "passed": passed,
        "failures": failures,
        "checked": [
            "the BLAKE3 digest of every file",
            "every motion law against its check values",
            "the chain of epochs over one period",
            "the weights of every patch against the four patch lists",
            "every certificate row, computed again from the moved nodes, and its limits",
            "every expected domain volume",
            "the four closure measures and the domain volume of every transfer",
            "the seals: their patches on the meshes where they are closed, and the regions they part",
        ],
        "digests": {"files": index.files.len(), "passed": true},
        "laws": law_reports,
        "epochs": epoch_reports,
        "expected_volumes": {
            "values": expected.theta.len(),
            "largest_relative_difference": expected_worst,
            "tolerance": VOLUME_TOLERANCE,
            "passed": expected_failed == 0,
        },
        "events": event_reports,
        "limits": limits,
        "limitations": index.limitations,
    }))
}
