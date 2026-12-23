//! Rotor and stator cell zones (MD-01, MD-02, MD-05, MD-14, FC-12): a rotor
//! zone is the volume a meridian profile encloses with its axis; the rest
//! of the fluid is the stator. The interface, a surface of revolution, is
//! built into the tetrahedral scaffold as an inner surface and cracked
//! into two sides as a zero-thickness shell is (MD-20, MD-21), so both
//! zones are meshed in one run and the interface is conformal by
//! construction. After the build every cell gets the zone of its side, and
//! the interface is written either as interior faces (for a moving
//! reference frame, FoehnCraft `[[mrf]]`) or as two patches with role
//! `interface` (for a sliding mesh, FoehnCraft `[[sliding]]`).

use std::collections::HashMap;

use mesh_algorithms::duct::{self, DuctMesh};
use mesh_algorithms::revolved_surface::RevolvedRegion;
use mesh_core::geometry::Vec3;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::{EngineError, ErrorCode};

/// How the interface between the zones is written.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum InterfaceMode {
    /// Interior faces between the zones: one conformal mesh (a moving
    /// reference frame).
    #[default]
    Internal,
    /// Two coincident patches `<rotor>_to_<stator>` and
    /// `<stator>_to_<rotor>` with role `interface` (a sliding mesh).
    Patches,
}

/// A rotor zone: the volume of revolution of `profile` about `axis`.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RotorZone {
    pub name: String,
    /// A point on the axis (model units).
    pub origin: [f64; 3],
    /// The axis direction.
    pub axis: [f64; 3],
    /// The meridian profile, (r, z) pairs: r the distance from the axis,
    /// z along the axis from `origin`. Each end lies on the axis (r = 0) or
    /// on a planar boundary patch of the STL whose edge follows that
    /// circle; the profile, the axis and that boundary enclose the zone.
    pub profile: Vec<[f64; 2]>,
    /// Cell size on the interface. Default: the local size of the build
    /// (the wall spacing graded by `advanced.rate`, and the size sources).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size: Option<f64>,
}

/// The cell zones of a build.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ZonesConfig {
    /// The rotor zones (one for now).
    pub rotors: Vec<RotorZone>,
    /// The zone of every cell outside the rotors.
    #[serde(default = "default_stator")]
    pub stator: String,
    #[serde(default)]
    pub interface: InterfaceMode,
}

fn default_stator() -> String {
    "stator".into()
}

fn invalid(m: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, m)
}

fn valid_name(n: &str) -> bool {
    !n.is_empty()
        && n.len() <= 64
        && n.chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
}

impl ZonesConfig {
    /// Check the names and profiles; return the regions.
    pub fn regions(&self) -> Result<Vec<RevolvedRegion>, EngineError> {
        if self.rotors.len() != 1 {
            return Err(invalid(
                "zones.rotors takes exactly one rotor zone for now (several rotors are a later step)",
            ));
        }
        if !valid_name(&self.stator) {
            return Err(invalid(
                "zones.stator must be a name of letters, digits, _ and - (at most 64)",
            ));
        }
        let mut out = Vec::new();
        for r in &self.rotors {
            if !valid_name(&r.name) || r.name == self.stator {
                return Err(invalid(format!(
                    "rotor zone name {:?} must be letters, digits, _ and - and differ from the stator {:?}",
                    r.name, self.stator
                )));
            }
            if r.size.is_some_and(|s| !(s.is_finite() && s > 0.0)) {
                return Err(invalid(format!(
                    "rotor zone {}: size must be positive",
                    r.name
                )));
            }
            let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
            out.push(
                RevolvedRegion::new(v(r.origin), v(r.axis), r.profile.clone())
                    .map_err(|e| invalid(format!("rotor zone {}: {e}", r.name)))?,
            );
        }
        Ok(out)
    }

    /// The two interface patch names of rotor `k`: (the side its normal
    /// points into, the stator side; the rotor side).
    pub fn side_names(&self, k: usize) -> (String, String) {
        let r = &self.rotors[k].name;
        (
            format!("{}_to_{r}", self.stator),
            format!("{r}_to_{}", self.stator),
        )
    }
}

/// The loop of wall points on the circle where an open end of a profile
/// meets the boundary: edges between two different patches whose points
/// lie on that circle (to the chord error of the STL).
pub fn rim_points(
    region: &RevolvedRegion,
    r: f64,
    z: f64,
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    group: &[usize],
) -> Result<Vec<(usize, Vec3)>, String> {
    let scale = r.max(z.abs()).max(1e-300);
    let on = |x: Vec3| {
        let (rr, zz, _) = region.frame.cylindrical(x);
        (zz - z).abs() <= 1e-6 * scale + 1e-3 * r && (rr - r).abs() <= 0.03 * r
    };
    let mut side: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (f, t) in triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            side.entry((a.min(b), a.max(b))).or_default().push(f);
        }
    }
    let mut points: Vec<usize> = Vec::new();
    let mut degree: HashMap<usize, usize> = HashMap::new();
    for (&(a, b), fs) in &side {
        if fs.len() == 2 && group[fs[0]] != group[fs[1]] && on(vertices[a]) && on(vertices[b]) {
            *degree.entry(a).or_default() += 1;
            *degree.entry(b).or_default() += 1;
        }
    }
    for (&v, &d) in &degree {
        if d != 2 {
            return Err(format!(
                "the patch edge on the circle r = {r}, z = {z} is not one closed loop (a point with {d} edges)"
            ));
        }
        points.push(v);
    }
    if points.len() < 3 {
        return Err(format!(
            "the profile ends at r = {r}, z = {z}, but the STL has no patch edge along that circle; split the boundary patch there (for example surface and surface_rotor) so the interface can meet it"
        ));
    }
    // one loop round the axis: the angles must cover the circle
    let mut theta: Vec<f64> = points
        .iter()
        .map(|&p| region.frame.cylindrical(vertices[p]).2)
        .collect();
    theta.sort_by(f64::total_cmp);
    let gap = theta
        .windows(2)
        .map(|w| w[1] - w[0])
        .chain(std::iter::once(
            theta[0] + std::f64::consts::TAU - theta[theta.len() - 1],
        ))
        .fold(0.0, f64::max);
    if gap > std::f64::consts::FRAC_PI_2 {
        return Err(format!(
            "the patch edge on the circle r = {r}, z = {z} does not go round the axis"
        ));
    }
    points.sort_unstable();
    Ok(points.into_iter().map(|p| (p, vertices[p])).collect())
}

/// A profile end on the axis whose last piece crosses a wall (a shaft
/// through the top of the rotor zone) cannot be meshed to the axis: the part
/// of the interface inside the solid is not fluid. Where that piece crosses
/// a patch edge that goes round the axis (the STL splits the wall there),
/// the end moves out to that circle, the outermost one, and the interface
/// meets the wall there as an open end does. Returns the profile to mesh and
/// the radius each end moved to.
pub fn trim_axis_ends(
    region: &RevolvedRegion,
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    group: &[usize],
) -> Result<(RevolvedRegion, Vec<(usize, f64)>), String> {
    let n = region.profile.len();
    let scale = region
        .profile
        .iter()
        .fold(0.0f64, |m, p| m.max(p[0]).max(p[1].abs()))
        .max(1e-300);
    let mut side: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (f, t) in triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            side.entry((a.min(b), a.max(b))).or_default().push(f);
        }
    }
    let mut on_edge: Vec<usize> = side
        .iter()
        .filter(|(_, fs)| fs.len() == 2 && group[fs[0]] != group[fs[1]])
        .flat_map(|(&(a, b), _)| [a, b])
        .collect();
    on_edge.sort_unstable();
    on_edge.dedup();
    let mut profile = region.profile.clone();
    let mut moved = Vec::new();
    for (end, next) in [(0, 1), (n - 1, n - 2)] {
        let (e, p) = (region.profile[end], region.profile[next]);
        let (dr, dz) = (p[0] - e[0], p[1] - e[1]);
        if e[0] > 0.0 || dr <= 0.0 {
            continue;
        }
        let len2 = dr * dr + dz * dz;
        // radii of patch-edge points on the piece, strictly between its ends
        let mut radii: Vec<f64> = on_edge
            .iter()
            .filter_map(|&v| {
                let (r, z, _) = region.frame.cylindrical(vertices[v]);
                let s = ((r - e[0]) * dr + (z - e[1]) * dz) / len2;
                let off = ((r - e[0]) * dz - (z - e[1]) * dr).abs() / len2.sqrt();
                (s > 0.0 && s < 0.97 && r > 1e-9 * scale && off <= 1e-6 * scale + 1e-3 * r)
                    .then_some(r)
            })
            .collect();
        radii.sort_by(|a, b| b.total_cmp(a));
        let mut clusters: Vec<Vec<f64>> = Vec::new();
        for r in radii {
            match clusters.last_mut() {
                Some(c) if (c[0] - r) <= 0.02 * c[0] => c.push(r),
                _ => clusters.push(vec![r]),
            }
        }
        for c in clusters {
            let r = c.iter().sum::<f64>() / c.len() as f64;
            let z = e[1] + (r - e[0]) / dr * dz;
            let mut trial = profile.clone();
            trial[end] = [r, z];
            let Ok(cut) = RevolvedRegion::new(region.frame.origin, region.frame.axis, trial) else {
                continue;
            };
            if rim_points(&cut, r, z, vertices, triangles, group).is_ok() {
                profile = cut.profile;
                moved.push((end, r));
                break;
            }
        }
    }
    let out = RevolvedRegion::new(region.frame.origin, region.frame.axis, profile)?;
    Ok((out, moved))
}

/// The zone of every cell, and what the split did.
pub struct Split {
    pub cell_zone: Vec<usize>,
    pub zones: Vec<String>,
    pub report: Value,
}

fn key_point(x: Vec3, h: f64) -> (i64, i64, i64) {
    (
        (x.x / h).round() as i64,
        (x.y / h).round() as i64,
        (x.z / h).round() as i64,
    )
}

/// The connected part of every cell: cells joined through their faces (a
/// face on an interface side joins nothing), as the root of a union-find.
pub(crate) fn parts(mesh: &DuctMesh) -> Vec<usize> {
    let n = mesh.cells.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut open: HashMap<Vec<usize>, usize> = HashMap::with_capacity(n * 3);
    for (c, cell) in mesh.cells.iter().enumerate() {
        for f in element_faces(&cell.element) {
            let mut k = f;
            k.sort_unstable();
            match open.remove(&k) {
                Some(o) => {
                    let (a, b) = (find(&mut parent, o), find(&mut parent, c));
                    if a != b {
                        parent[a] = b;
                    }
                }
                None => {
                    open.insert(k, c);
                }
            }
        }
    }
    drop(open);
    (0..n).map(|c| find(&mut parent, c)).collect()
}

/// The area of the polygon `nodes`.
pub(crate) fn ring_area(nodes: &[usize], pts: &[Vec3]) -> f64 {
    let mut a = Vec3::ZERO;
    let o = pts[nodes[0]];
    for i in 1..nodes.len() - 1 {
        a = a + (pts[nodes[i]] - o).cross(pts[nodes[i + 1]] - o);
    }
    0.5 * a.length()
}

/// The weld of the interfaces `sides`: every point of a second side onto
/// its twin on the first (the crack made one copy per side of the same
/// scaffold point, and the dual points of the two sides are built from the
/// same coordinates). Returns the point map and the number of points
/// merged.
pub(crate) fn weld_map(
    mesh: &DuctMesh,
    sides: &[(usize, usize)],
) -> Result<(Vec<usize>, usize), EngineError> {
    let failed = |m: String| EngineError::new(ErrorCode::ValidationFailed, m);
    let ext = mesh
        .points
        .iter()
        .fold(0.0f64, |m, p| m.max(p.max_abs_component()))
        .max(1e-300);
    let mut merged_points = 0usize;
    let h = 1e-9 * ext;
    let is_side = |p: usize, which: usize| {
        sides
            .iter()
            .any(|s| if which == 0 { s.0 == p } else { s.1 == p })
    };
    // the point already known at the place of `v`; the neighbouring keys
    // catch a rounding across a cell edge
    let twin = |at: &HashMap<(i64, i64, i64), usize>, v: usize| -> Option<usize> {
        let k = key_point(mesh.points[v], h);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(&w) = at.get(&(k.0 + dx, k.1 + dy, k.2 + dz))
                        && (mesh.points[w] - mesh.points[v]).length() <= 2.0 * h
                    {
                        return Some(w);
                    }
                }
            }
        }
        None
    };
    let mut at: HashMap<(i64, i64, i64), usize> = HashMap::new();
    let mut map: Vec<usize> = (0..mesh.points.len()).collect();
    let mut seen = vec![false; mesh.points.len()];
    // where three or more regions meet along a line, two first sides have
    // a copy of the same point: they become one as well
    for f in mesh.boundary.iter().filter(|f| is_side(f.patch, 0)) {
        for &v in &f.nodes {
            if std::mem::replace(&mut seen[v], true) {
                continue;
            }
            match twin(&at, v) {
                Some(w) if w != v => {
                    map[v] = w;
                    merged_points += 1;
                }
                Some(_) => {}
                None => {
                    at.insert(key_point(mesh.points[v], h), v);
                }
            }
        }
    }
    for f in mesh.boundary.iter().filter(|f| is_side(f.patch, 1)) {
        for &v in &f.nodes {
            if std::mem::replace(&mut seen[v], true) {
                continue;
            }
            let Some(w) = twin(&at, v) else {
                return Err(failed(format!(
                    "an interface point of the second side has no twin on the first side at {:?}",
                    mesh.points[v]
                )));
            };
            if w != v {
                map[v] = w;
                merged_points += 1;
            }
        }
    }
    Ok((map, merged_points))
}

/// Apply [`weld_map`]: the two sides of each interface become interior
/// faces, their boundary faces go, and the points no cell uses are dropped.
pub(crate) fn apply_weld(
    mesh: &mut DuctMesh,
    map: &[usize],
    sides: &[(usize, usize)],
) -> Result<(), EngineError> {
    let failed = |m: String| EngineError::new(ErrorCode::ValidationFailed, m);
    let mut used = vec![false; mesh.points.len()];
    for c in &mesh.cells {
        for &v in c.element.nodes() {
            used[map[v]] = true;
        }
    }
    let mut new_id = vec![usize::MAX; mesh.points.len()];
    let mut points = Vec::with_capacity(mesh.points.len());
    for (v, &u) in used.iter().enumerate() {
        if u {
            new_id[v] = points.len();
            points.push(mesh.points[v]);
        }
    }
    let remap = |v: usize| new_id[map[v]];
    for c in &mut mesh.cells {
        remap_element(&mut c.element, &remap);
    }
    mesh.boundary
        .retain(|f| !sides.iter().any(|s| s.0 == f.patch || s.1 == f.patch));
    for f in &mut mesh.boundary {
        for v in &mut f.nodes {
            *v = remap(*v);
        }
    }
    if mesh
        .boundary
        .iter()
        .flat_map(|f| &f.nodes)
        .any(|&v| v == usize::MAX)
    {
        return Err(failed("a boundary point lost its cell in the weld".into()));
    }
    mesh.points = points;
    Ok(())
}

/// Give every cell its zone and write the interface as `cfg.interface`
/// asks. `sides[k]` are the patch ids (1-based) of rotor `k`'s two sides:
/// the stator side (the interface normal points into it) and the rotor
/// side.
pub fn split(
    mesh: &mut DuctMesh,
    cfg: &ZonesConfig,
    regions: &[RevolvedRegion],
    sides: &[(usize, usize)],
) -> Result<Split, EngineError> {
    let failed = |m: String| EngineError::new(ErrorCode::ValidationFailed, m);
    let n = mesh.cells.len();
    let root = parts(mesh);
    // each part's zone by the vote of its cells' node averages; a part is
    // either inside a rotor or outside every rotor
    let mut votes: HashMap<usize, [usize; 2]> = HashMap::new();
    for (c, cell) in mesh.cells.iter().enumerate() {
        let nodes = cell.element.nodes();
        let mut x = Vec3::ZERO;
        for &v in nodes {
            x = x + mesh.points[v];
        }
        x = x * (1.0 / nodes.len() as f64);
        let inside = regions.iter().any(|r| r.contains(x));
        votes.entry(root[c]).or_default()[usize::from(inside)] += 1;
    }
    let mut zones = vec![cfg.stator.clone()];
    zones.extend(cfg.rotors.iter().map(|r| r.name.clone()));
    let mut part_zone: HashMap<usize, usize> = HashMap::new();
    let mut parts = Vec::new();
    let mut worst_vote: f64 = 0.0;
    for (&p, &[out, inn]) in &votes {
        let total = (out + inn) as f64;
        let minority = out.min(inn) as f64 / total;
        worst_vote = worst_vote.max(minority);
        if minority > 0.05 {
            return Err(failed(format!(
                "a connected part of the mesh has {inn} cells inside and {out} outside the rotor: the interface does not separate the zones (does the profile meet the boundary only along a patch edge?)"
            )));
        }
        // one rotor for now (ZonesConfig::regions)
        part_zone.insert(p, usize::from(inn > out));
        parts.push(json!({"cells": out + inn, "zone": zones[usize::from(inn > out)]}));
    }
    let cell_zone: Vec<usize> = (0..n).map(|c| part_zone[&root[c]]).collect();
    let mut zone_cells = vec![0usize; zones.len()];
    for &z in &cell_zone {
        zone_cells[z] += 1;
    }
    if zone_cells.contains(&0) {
        return Err(failed(format!(
            "a zone has no cells (cells per zone {zone_cells:?}): the rotor profile does not enclose a part of the fluid"
        )));
    }
    // the sides of the interface: every face of a side must be owned by a
    // cell of the right zone
    let mut side_faces = [0usize; 2];
    let mut side_area = [0.0f64; 2];
    for f in &mesh.boundary {
        for (k, &(stator_side, rotor_side)) in sides.iter().enumerate() {
            for (s, (id, zone)) in [(stator_side, 0), (rotor_side, k + 1)]
                .into_iter()
                .enumerate()
            {
                if f.patch == id {
                    if cell_zone[f.owner] != zone {
                        return Err(failed(format!(
                            "an interface face of side {} lies on a cell of zone {}",
                            mesh.patches[id - 1].0,
                            zones[cell_zone[f.owner]]
                        )));
                    }
                    side_faces[s] += 1;
                    side_area[s] += ring_area(&f.nodes, &mesh.points);
                }
            }
        }
    }
    let area_mismatch = (side_area[0] - side_area[1]).abs() / side_area[0].max(1e-300);
    if side_faces[0] == 0 || side_faces[0] != side_faces[1] || area_mismatch > 1e-9 {
        return Err(failed(format!(
            "the two sides of the interface differ: {} and {} faces, areas {} and {}",
            side_faces[0], side_faces[1], side_area[0], side_area[1]
        )));
    }
    let mut merged_points = 0usize;
    let mut frame_flux: Option<Value> = None;
    if cfg.interface == InterfaceMode::Internal {
        let (map, merged) = weld_map(mesh, sides)?;
        merged_points = merged;
        let is_side = |p: usize, which: usize| {
            sides
                .iter()
                .any(|s| if which == 0 { s.0 == p } else { s.1 == p })
        };
        // the frame flux of each welded face, as a moving reference frame
        // takes it (S . (Omega x r) at the face centroid): zero on an exact
        // surface of revolution; the pieces of one cell pair form one face
        let mut twin: HashMap<Vec<usize>, usize> = HashMap::new();
        for f in mesh.boundary.iter().filter(|f| is_side(f.patch, 0)) {
            let mut k: Vec<usize> = f.nodes.iter().map(|&v| map[v]).collect();
            k.sort_unstable();
            twin.insert(k, f.owner);
        }
        let mut faces: HashMap<(usize, usize), (Vec3, Vec3, f64)> = HashMap::new();
        for f in mesh.boundary.iter().filter(|f| is_side(f.patch, 1)) {
            let mut k: Vec<usize> = f.nodes.iter().map(|&v| map[v]).collect();
            k.sort_unstable();
            let Some(&other) = twin.get(&k) else {
                return Err(failed(
                    "an interface face of the rotor side has no twin".into(),
                ));
            };
            let o = mesh.points[f.nodes[0]];
            let mut s = Vec3::ZERO;
            let mut c = Vec3::ZERO;
            let mut area = 0.0;
            for i in 1..f.nodes.len() - 1 {
                let (p, q) = (mesh.points[f.nodes[i]], mesh.points[f.nodes[i + 1]]);
                let t = (p - o).cross(q - o) * 0.5;
                let a = t.length();
                s = s + t;
                c = c + (o + p + q) * (a / 3.0);
                area += a;
            }
            let e = faces
                .entry((f.owner, other))
                .or_insert((Vec3::ZERO, Vec3::ZERO, 0.0));
            e.0 = e.0 + s;
            e.1 = e.1 + c;
            e.2 += area;
        }
        let mut worst = 0.0f64;
        let mut weighted = 0.0;
        let mut total = 0.0;
        for &(s, c, area) in faces.values() {
            let x = c * (1.0 / area.max(1e-300));
            let region = &regions[0];
            let v = region.frame.axis.cross(x - region.frame.origin);
            let denom = s.length() * v.length();
            if denom > 0.0 {
                let ratio = s.dot(v).abs() / denom;
                worst = worst.max(ratio);
                weighted += ratio * area;
                total += area;
            }
        }
        frame_flux = Some(json!({
            "faces": faces.len(),
            "max_ratio": worst,
            "mean_ratio": weighted / total.max(1e-300),
            "what": "|S . (Omega x r)| / (|S| |Omega x r|) of each interface face; 0 on an exact surface of revolution",
        }));
        apply_weld(mesh, &map, sides)?;
    }
    let report = json!({
        // the volumes are in the evidence (as the solver measures the cells)
        "zones": zones.iter().enumerate().map(|(i, z)| json!({"name": z, "cells": zone_cells[i]})).collect::<Vec<_>>(),
        "interface": {
            "mode": cfg.interface,
            "faces_per_side": side_faces[0],
            "area": side_area[0],
            "relative_area_difference": area_mismatch,
            "welded_points": merged_points,
            "frame_flux": frame_flux,
            "patches": (cfg.interface == InterfaceMode::Patches).then(|| (0..sides.len()).map(|k| {
                let (a, b) = cfg.side_names(k);
                json!([a, b])
            }).collect::<Vec<_>>()),
        },
        "parts": parts,
        "largest_minority_vote": worst_vote,
    });
    Ok(Split {
        cell_zone,
        zones,
        report,
    })
}

fn element_faces(e: &duct::Element) -> Vec<Vec<usize>> {
    match e {
        duct::Element::Tet([a, b, c, d]) => {
            vec![
                vec![*a, *c, *b],
                vec![*a, *b, *d],
                vec![*b, *c, *d],
                vec![*c, *a, *d],
            ]
        }
        duct::Element::Wedge([a, b, c, d, e, f]) => vec![
            vec![*a, *c, *b],
            vec![*d, *e, *f],
            vec![*a, *b, *e, *d],
            vec![*b, *c, *f, *e],
            vec![*c, *a, *d, *f],
        ],
        duct::Element::Polyhedron(p) => p.faces.clone(),
    }
}

fn remap_element(e: &mut duct::Element, f: &dyn Fn(usize) -> usize) {
    match e {
        duct::Element::Tet(n) => n.iter_mut().for_each(|v| *v = f(*v)),
        duct::Element::Wedge(n) => n.iter_mut().for_each(|v| *v = f(*v)),
        duct::Element::Polyhedron(p) => {
            p.nodes.iter_mut().for_each(|v| *v = f(*v));
            for face in &mut p.faces {
                face.iter_mut().for_each(|v| *v = f(*v));
            }
        }
    }
}
