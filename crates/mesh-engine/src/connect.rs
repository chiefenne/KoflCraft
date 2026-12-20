//! Connect meshes of the parts of a machine into one mesh (`mesh.connect`):
//! each part is read from a Fluent mesh file, a part given as one passage
//! is copied round its axis and the copies are welded along the periodic
//! face pairs the file lists, and the surfaces where two parts meet become
//! pairs of interface patches. A part marked `rotating` is its own cell
//! zone, for FoehnCraft's `[[mrf]]` or `[[sliding]]` tables.
//!
//! The welding needs the periodic sides to match node for node (the file
//! pairs them face by face); the interfaces between parts need not match:
//! they are checked (area of both sides, distance between them) and written
//! as two patches with the role `interface`.

use std::collections::{BTreeMap, HashMap};

use mesh_core::geometry::Vec3;
use mesh_io::fluent::{FaceEdits, FaceLists, FluentMesh, read_fluent, role_of};
use mesh_io::handoff::{HandoffMesh, Patch, PatchRole, handoff_name};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::{EngineError, ErrorCode};

/// The settings of `mesh.connect`.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConnectSettings {
    pub parts: Vec<PartSettings>,
    #[serde(default)]
    pub interfaces: Vec<InterfaceSettings>,
}

/// One part: its mesh file and how it is placed.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PartSettings {
    pub name: String,
    /// A Fluent mesh file (`.msh`, ASCII).
    pub mesh: String,
    /// Multiplies the coordinates (the file carries no unit).
    #[serde(default = "one")]
    pub scale: f64,
    /// Copies round `axis` through `origin` that make the whole ring; the
    /// periodic sides of the file must be 360°/copies apart.
    #[serde(default = "one_copy")]
    pub copies: usize,
    #[serde(default = "z_axis")]
    pub axis: [f64; 3],
    #[serde(default)]
    pub origin: [f64; 3],
    /// The part turns: its cells are the zone named like the part.
    #[serde(default)]
    pub rotating: Option<Rotating>,
    /// New names of boundary zones: a zone name (or a pattern with `*`) →
    /// the name its faces get (`<part>_<name>`); zones that get one name
    /// become one patch. An exact name wins over a pattern, a longer
    /// pattern over a shorter one.
    #[serde(default)]
    pub rename: BTreeMap<String, String>,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Rotating {
    #[serde(default)]
    pub origin: [f64; 3],
    #[serde(default = "z_axis")]
    pub axis: [f64; 3],
    pub rpm: f64,
}

/// Two sides that meet: `part:zone`, the zone by its name in the file or
/// by its Fluent boundary type (`velocity-inlet`, `outflow`, ...).
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InterfaceSettings {
    pub name: String,
    pub between: [String; 2],
    /// How the two sides are joined (default: two patches).
    #[serde(default)]
    pub join: Join,
    /// The axis of the surface of revolution of `imprint` and `sliding`
    /// (default: the axis of the rotating part, else of the first part).
    #[serde(default)]
    pub axis: Option<[f64; 3]>,
    #[serde(default)]
    pub origin: Option<[f64; 3]>,
}

/// How the two sides of an interface are joined.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Join {
    /// Two patches whose faces need not match (role interface).
    #[default]
    Patches,
    /// Both sides put onto one cylinder, cone or disc about the axis and
    /// joined into interior faces: a conformal mesh (a fixed interface, or
    /// a frozen rotor for `[[mrf]]`).
    Imprint,
    /// Both sides put onto one cylinder, cone or disc about the axis and
    /// written as the two boundaries of FoehnCraft's `[[sliding]]`:
    /// `<rotor>_rotor_interface` and `<rotor>_stator_interface`, shared by
    /// every sliding interface of that rotating part.
    Sliding,
}

fn one() -> f64 {
    1.0
}

fn one_copy() -> usize {
    1
}

fn z_axis() -> [f64; 3] {
    [0.0, 0.0, 1.0]
}

fn bad(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, message)
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// `*` matches any run of characters.
fn glob(pattern: &str, text: &str) -> bool {
    let parts: Vec<&str> = pattern.split('*').collect();
    if parts.len() == 1 {
        return pattern == text;
    }
    let (first, last) = (parts[0], parts[parts.len() - 1]);
    if !text.starts_with(first) || text.len() < first.len() + last.len() || !text.ends_with(last) {
        return false;
    }
    let mut rest = &text[first.len()..text.len() - last.len()];
    for mid in &parts[1..parts.len() - 1] {
        match rest.find(mid) {
            Some(k) => rest = &rest[k + mid.len()..],
            None => return false,
        }
    }
    true
}

/// The new name of a zone: (the key that matched, the name).
fn renamed<'a>(rename: &'a BTreeMap<String, String>, label: &str) -> Option<(&'a str, &'a str)> {
    if let Some((k, v)) = rename.get_key_value(label) {
        return Some((k.as_str(), v.as_str()));
    }
    rename
        .iter()
        .filter(|(p, _)| p.contains('*') && glob(p, label))
        .max_by_key(|(p, _)| p.len())
        .map(|(p, v)| (p.as_str(), v.as_str()))
}

/// The side (0 or 1) of a sliding interface on the rotating part, and that
/// part's name.
fn sliding_rotor<'a>(
    settings: &'a ConnectSettings,
    f: &InterfaceSettings,
) -> Result<(usize, &'a str), EngineError> {
    let rotating: Vec<Option<&PartSettings>> = f
        .between
        .iter()
        .map(|s| {
            let part = s.split_once(':').map_or("", |x| x.0);
            settings
                .parts
                .iter()
                .find(|p| p.name == part && p.rotating.is_some())
        })
        .collect();
    match (rotating[0], rotating[1]) {
        (Some(p), None) => Ok((0, p.name.as_str())),
        (None, Some(p)) => Ok((1, p.name.as_str())),
        _ => Err(bad(format!(
            "interface {}: a sliding interface joins a rotating part to a part that stands still",
            f.name
        ))),
    }
}

/// A turn by `angle_deg` about `axis` through `origin`.
#[derive(Clone, Copy)]
struct Turn {
    origin: Vec3,
    k: Vec3,
    c: f64,
    s: f64,
}

impl Turn {
    fn new(origin: Vec3, axis: Vec3, angle_deg: f64) -> Self {
        let (s, c) = angle_deg.to_radians().sin_cos();
        Self {
            origin,
            k: axis * (1.0 / axis.length()),
            c,
            s,
        }
    }

    fn apply(&self, p: Vec3) -> Vec3 {
        let r = p - self.origin;
        let r = r * self.c + self.k.cross(r) * self.s + self.k * (self.k.dot(r) * (1.0 - self.c));
        self.origin + r
    }
}

struct UnionFind(Vec<usize>);

impl UnionFind {
    fn find(&mut self, mut a: usize) -> usize {
        while self.0[a] != a {
            self.0[a] = self.0[self.0[a]];
            a = self.0[a];
        }
        a
    }

    fn union(&mut self, a: usize, b: usize) {
        let (a, b) = (self.find(a), self.find(b));
        if a != b {
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            self.0[hi] = lo;
        }
    }
}

fn centroid(m: &FluentMesh, f: usize) -> Vec3 {
    let ring = m.face(f);
    let mut c = Vec3::ZERO;
    for &n in ring {
        c = c + m.points[n];
    }
    c * (1.0 / ring.len() as f64)
}

fn area(points: &[Vec3], ring: &[usize]) -> Vec3 {
    let mut a = Vec3::ZERO;
    for (k, &p) in ring.iter().enumerate() {
        let q = ring[(k + 1) % ring.len()];
        a = a + points[p].cross(points[q]);
    }
    a * 0.5
}

/// A side of an interface: the faces collected for it.
struct Side {
    interface: usize,
    which: usize,
    patch: usize,
}

/// Connect the parts. `read` gives the bytes of a file named in the
/// settings. Returns the mesh and the report (`koflcraft.connect`).
pub fn connect(
    settings: &ConnectSettings,
    read: &dyn Fn(&str) -> Result<Vec<u8>, EngineError>,
) -> Result<(HandoffMesh, Value), EngineError> {
    if settings.parts.is_empty() {
        return Err(bad("no parts to connect"));
    }
    let mut names = std::collections::HashSet::new();
    for p in &settings.parts {
        if !names.insert(p.name.as_str()) {
            return Err(bad(format!("two parts are named {}", p.name)));
        }
        if p.copies == 0 || p.copies > 1000 {
            return Err(bad(format!("part {}: copies must be 1 to 1000", p.name)));
        }
        if !(p.scale > 0.0 && p.scale.is_finite()) {
            return Err(bad(format!("part {}: scale must be positive", p.name)));
        }
        if v(p.axis).length() == 0.0 {
            return Err(bad(format!("part {}: the axis has no length", p.name)));
        }
    }
    // interface sides by part
    let mut sides_of: Vec<Vec<(usize, usize, String)>> = vec![Vec::new(); settings.parts.len()];
    for (i, f) in settings.interfaces.iter().enumerate() {
        for (w, side) in f.between.iter().enumerate() {
            let Some((part, key)) = side.split_once(':') else {
                return Err(bad(format!(
                    "interface {}: a side is `part:zone`, got {side:?}",
                    f.name
                )));
            };
            let Some(p) = settings.parts.iter().position(|x| x.name == part) else {
                return Err(bad(format!("interface {}: no part {part}", f.name)));
            };
            sides_of[p].push((i, w, key.to_string()));
        }
    }

    let mut points: Vec<Vec3> = Vec::new();
    let mut faces = FaceLists::default();
    let mut cell_zone: Vec<usize> = Vec::new();
    let zones: Vec<String> = settings
        .parts
        .iter()
        .map(|p| handoff_name(&p.name))
        .collect();
    let mut patches: Vec<Patch> = Vec::new();
    let mut patch_index: HashMap<String, usize> = HashMap::new();
    let mut side_patch: Vec<[usize; 2]> = vec![[usize::MAX; 2]; settings.interfaces.len()];
    let mut sliding_patches: std::collections::HashSet<String> = Default::default();
    for (i, f) in settings.interfaces.iter().enumerate() {
        let rotor = if f.join == Join::Sliding {
            Some(sliding_rotor(settings, f)?)
        } else {
            None
        };
        for (w, side) in f.between.iter().enumerate() {
            let part = side.split_once(':').map_or("", |s| s.0);
            if let Some((r, rotor_part)) = rotor {
                let kind = if r == w { "rotor" } else { "stator" };
                let name = handoff_name(&format!("{rotor_part}_{kind}_interface"));
                if let Some(&p) = patch_index.get(&name) {
                    if !sliding_patches.contains(&name) {
                        return Err(bad(format!(
                            "interface {}: the patch name {name} is taken",
                            f.name
                        )));
                    }
                    side_patch[i][w] = p;
                    continue;
                }
                sliding_patches.insert(name.clone());
                patch_index.insert(name.clone(), patches.len());
                side_patch[i][w] = patches.len();
                patches.push(Patch {
                    name,
                    source_name: None,
                    role: PatchRole::Interface,
                });
                continue;
            }
            let name = handoff_name(&format!("{}_{}", f.name, part));
            let name = if patch_index.contains_key(&name) {
                format!("{name}_{}", w + 1)
            } else {
                name
            };
            patch_index.insert(name.clone(), patches.len());
            side_patch[i][w] = patches.len();
            patches.push(Patch {
                name,
                source_name: None,
                role: PatchRole::Interface,
            });
        }
    }
    let mut weld = UnionFind(Vec::new());
    let mut part_reports = Vec::new();
    let mut side_found: Vec<[usize; 2]> = vec![[0; 2]; settings.interfaces.len()];
    // the boundary faces of each side, by their index among the boundary
    // faces
    let mut side_faces: Vec<[Vec<usize>; 2]> =
        vec![[Vec::new(), Vec::new()]; settings.interfaces.len()];

    for (pi, part) in settings.parts.iter().enumerate() {
        let bytes = read(&part.mesh)?;
        let mut m = read_fluent(&bytes)
            .map_err(|e| bad(format!("part {} ({}): {e}", part.name, part.mesh)))?;
        drop(bytes);
        m.scale(part.scale);
        let turned = m.orient();
        let warnings = m.warnings();
        let n = part.copies;
        let angle = 360.0 / n as f64;
        let axis = v(part.axis);
        let origin = v(part.origin);
        // periodic faces and which copy each pair welds to
        let mut periodic_face = vec![false; m.face_count()];
        let mut node_pairs: Vec<Vec<(usize, usize)>> = Vec::new();
        let mut step = 0i64;
        let mut worst_gap = 0.0f64;
        if n > 1 {
            if m.periodic.is_empty() {
                return Err(bad(format!(
                    "part {}: {n} copies need periodic face pairs, the file has none",
                    part.name
                )));
            }
            let plus = Turn::new(origin, axis, angle);
            let minus = Turn::new(origin, axis, -angle);
            let (f0, s0) = m.periodic[0];
            let size = area(&m.points, m.face(f0)).length().sqrt();
            let cs = centroid(&m, s0);
            let dp = (plus.apply(centroid(&m, f0)) - cs).length();
            let dm = (minus.apply(centroid(&m, f0)) - cs).length();
            let turn = if dp < 0.05 * size {
                step = 1;
                plus
            } else if dm < 0.05 * size {
                step = -1;
                minus
            } else {
                let a = |p: Vec3| (p - origin).y.atan2((p - origin).x).to_degrees();
                return Err(bad(format!(
                    "part {}: {n} copies are {angle:.4}° apart, but the periodic sides of the file are {:.4}° apart (about the axis {:?})",
                    part.name,
                    (a(cs) - a(centroid(&m, f0))).abs(),
                    part.axis
                )));
            };
            for &(f, s) in &m.periodic {
                periodic_face[f] = true;
                periodic_face[s] = true;
                let size = area(&m.points, m.face(f)).length().sqrt();
                let mut pairs = Vec::with_capacity(4);
                for &a in m.face(s) {
                    let pa = m.points[a];
                    let (b, d) = m
                        .face(f)
                        .iter()
                        .map(|&b| (b, (turn.apply(m.points[b]) - pa).length()))
                        .fold((usize::MAX, f64::MAX), |x, y| if y.1 < x.1 { y } else { x });
                    if d > 0.05 * size {
                        return Err(bad(format!(
                            "part {}: the periodic faces {} and {} do not match node for node (a node {d:.3e} from its partner)",
                            part.name,
                            f + 1,
                            s + 1
                        )));
                    }
                    worst_gap = worst_gap.max(d);
                    pairs.push((a, b));
                }
                node_pairs.push(pairs);
            }
        }
        // patches of the part
        let mut zone_patch = vec![usize::MAX; m.face_zones.len()];
        let mut zone_label: Vec<Option<(String, PatchRole)>> = vec![None; m.face_zones.len()];
        let mut zone_side: Vec<Option<(usize, usize)>> = vec![None; m.face_zones.len()];
        let mut rename_used: std::collections::HashSet<String> = Default::default();
        for (z, zone) in m.face_zones.iter().enumerate() {
            if zone.is_interior() {
                continue;
            }
            let raw = m.face_zone_name(z);
            for (i, w, key) in &sides_of[pi] {
                if *key == raw || *key == handoff_name(&raw) || *key == zone.bc_name() {
                    zone_side[z] = Some((*i, *w));
                }
            }
            if zone_side[z].is_some() {
                continue;
            }
            let label = zone
                .name
                .clone()
                .unwrap_or_else(|| zone.bc_name().to_string());
            let kind = m.face_zone_kind(z);
            let (label, role) = match renamed(&part.rename, &label) {
                Some((pattern, to)) => {
                    rename_used.insert(pattern.to_string());
                    // a new name says what the patch is; the type only
                    // when the name does not
                    let role = match PatchRole::from_name(to) {
                        PatchRole::Unspecified => role_of(&kind, to),
                        role => role,
                    };
                    (to.to_string(), role)
                }
                None => (label.clone(), role_of(&kind, &label)),
            };
            zone_label[z] = Some((handoff_name(&format!("{}_{}", part.name, label)), role));
        }
        let rename_unused: Vec<&String> = part
            .rename
            .keys()
            .filter(|k| !rename_used.contains(k.as_str()))
            .collect();
        for (i, w, key) in &sides_of[pi] {
            if !m
                .face_zones
                .iter()
                .enumerate()
                .any(|(z, _)| zone_side[z] == Some((*i, *w)))
            {
                let known: Vec<String> = (0..m.face_zones.len())
                    .filter(|&z| !m.face_zones[z].is_interior())
                    .map(|z| m.face_zone_name(z))
                    .collect();
                return Err(bad(format!(
                    "interface {}: part {} has no zone {key} (zones: {})",
                    settings.interfaces[*i].name,
                    part.name,
                    known.join(", ")
                )));
            }
        }
        // points and cells of every copy
        let np = m.points.len();
        let nc = m.cells;
        let point_base = points.len();
        let cell_base = cell_zone.len();
        points.reserve(np * n);
        for k in 0..n {
            let t = Turn::new(origin, axis, angle * k as f64);
            points.extend(
                m.points
                    .iter()
                    .map(|&p| if k == 0 { p } else { t.apply(p) }),
            );
        }
        cell_zone.extend(std::iter::repeat_n(pi, nc * n));
        weld.0.extend(point_base..point_base + np * n);
        let pid = |k: usize, a: usize| point_base + k * np + a;
        let cid = |k: usize, c: usize| cell_base + k * nc + c;
        let mut ring = Vec::with_capacity(8);
        let mut periodic_left = 0;
        for k in 0..n {
            for (z, zone) in m.face_zones.iter().enumerate() {
                for f in zone.faces.clone() {
                    if periodic_face[f] && n > 1 {
                        continue;
                    }
                    ring.clear();
                    ring.extend(m.face(f).iter().map(|&a| pid(k, a)));
                    match m.c1[f] {
                        Some(c1) => faces.interior(&ring, cid(k, m.c0[f]), cid(k, c1)),
                        None => {
                            let patch = match zone_side[z] {
                                Some((i, w)) => {
                                    side_found[i][w] += 1;
                                    side_faces[i][w].push(faces.boundary_count());
                                    side_patch[i][w]
                                }
                                None => {
                                    if zone_patch[z] == usize::MAX
                                        && let Some((name, role)) = &zone_label[z]
                                    {
                                        zone_patch[z] =
                                            *patch_index.entry(name.clone()).or_insert_with(|| {
                                                patches.push(Patch {
                                                    name: name.clone(),
                                                    source_name: None,
                                                    role: *role,
                                                });
                                                patches.len() - 1
                                            });
                                    }
                                    zone_patch[z]
                                }
                            };
                            if patch == usize::MAX {
                                return Err(bad(format!(
                                    "part {}: face {} of the interior zone {} has one cell",
                                    part.name,
                                    f + 1,
                                    zone.id
                                )));
                            }
                            if matches!(zone.bc, 8 | 12) {
                                periodic_left += 1;
                            }
                            faces.boundary(&ring, cid(k, m.c0[f]), patch);
                        }
                    }
                }
            }
            // welded pairs: f of copy k + step lies on s of copy k
            if n > 1 {
                let kf = (k as i64 + step).rem_euclid(n as i64) as usize;
                for (p, &(f, s)) in m.periodic.iter().enumerate() {
                    for &(a, b) in &node_pairs[p] {
                        weld.union(pid(k, a), pid(kf, b));
                    }
                    ring.clear();
                    ring.extend(m.face(f).iter().map(|&b| pid(kf, b)));
                    faces.interior(&ring, cid(kf, m.c0[f]), cid(k, m.c0[s]));
                }
            }
        }
        part_reports.push(json!({
            "name": part.name,
            "mesh": part.mesh,
            "cells_per_copy": nc,
            "copies": n,
            "cells": nc * n,
            "face_zones": m.face_zones.len(),
            "rings_turned_to_owner_rule": turned,
            "warnings": warnings,
            "periodic_pairs_welded": if n > 1 { m.periodic.len() * n } else { 0 },
            "largest_weld_gap": worst_gap,
            "periodic_faces_left_open": periodic_left,
            "rotating": part.rotating.as_ref().map(|r| json!({"origin": r.origin, "axis": r.axis, "rpm": r.rpm})),
            "rename_matched_nothing": rename_unused,
        }));
    }
    for (i, f) in settings.interfaces.iter().enumerate() {
        for (found, name) in side_found[i].iter().zip(&f.between) {
            if *found == 0 {
                return Err(bad(format!(
                    "interface {}: the side {} has no boundary faces",
                    f.name, name
                )));
            }
        }
    }
    // weld nodes, renumber
    let total = points.len();
    let mut new_id = vec![usize::MAX; total];
    let mut kept: Vec<Vec3> = Vec::new();
    for a in 0..total {
        let r = weld.find(a);
        if new_id[r] == usize::MAX {
            new_id[r] = kept.len();
            kept.push(points[r]);
        }
        new_id[a] = new_id[r];
    }
    drop(points);
    drop(weld);
    faces.map_nodes(|a| new_id[a]);
    drop(new_id);
    let (joined, patch_map) = join_interfaces(
        settings,
        &mut faces,
        &mut kept,
        &mut patches,
        &side_patch,
        &side_faces,
    )?;
    let interior = faces.interior_count();
    let boundary = faces.boundary_count();
    let sides: Vec<Side> = settings
        .interfaces
        .iter()
        .enumerate()
        .filter(|(_, f)| f.join == Join::Patches)
        .flat_map(|(i, _)| (0..2).map(move |w| (i, w)))
        .map(|(i, w)| Side {
            interface: i,
            which: w,
            patch: patch_map[side_patch[i][w]],
        })
        .collect();
    let mesh = faces
        .finish(kept, cell_zone, zones, patches)
        .map_err(|e| EngineError::new(ErrorCode::InvalidConnectivity, e))?;
    let checked = check_interfaces(&mesh, settings, &sides);
    let mut checked = checked.into_iter();
    let interfaces: Vec<Value> = settings
        .interfaces
        .iter()
        .zip(joined)
        .map(|(f, j)| match f.join {
            Join::Patches => checked.next().unwrap_or(Value::Null),
            _ => j,
        })
        .collect();
    let mut zone_cells: BTreeMap<String, usize> = BTreeMap::new();
    for &z in &mesh.cell_zone {
        *zone_cells.entry(mesh.zones[z].clone()).or_insert(0) += 1;
    }
    let rotating: Vec<Value> = settings
        .parts
        .iter()
        .filter_map(|p| {
            p.rotating.as_ref().map(|r| {
                json!({"zone": handoff_name(&p.name), "origin": r.origin, "axis": r.axis, "rpm": r.rpm})
            })
        })
        .collect();
    let report = json!({
        "format": "koflcraft.connect",
        "format_version": "1.0",
        "parts": part_reports,
        "cells": mesh.cell_count(),
        "points": mesh.points.len(),
        "interior_faces": interior,
        "boundary_faces": boundary,
        "zones": zone_cells,
        "rotating": rotating,
        "interfaces": interfaces,
        "note": "join patches: two patches (role interface) whose faces need not match; join imprint: interior faces, the mesh is conformal there; join sliding: the two boundaries of FoehnCraft's [[sliding]] on one surface of revolution",
    });
    Ok((mesh, report))
}

/// The axis of the surface of interface `f`.
fn interface_axis(settings: &ConnectSettings, f: &InterfaceSettings) -> ([f64; 3], [f64; 3]) {
    let parts: Vec<&PartSettings> = f
        .between
        .iter()
        .filter_map(|s| {
            let n = s.split_once(':').map_or("", |x| x.0);
            settings.parts.iter().find(|p| p.name == n)
        })
        .collect();
    let (origin, axis) = match parts.iter().find_map(|p| p.rotating.as_ref()) {
        Some(r) => (r.origin, r.axis),
        None => parts
            .first()
            .map_or(([0.0; 3], [0.0, 0.0, 1.0]), |p| (p.origin, p.axis)),
    };
    (f.origin.unwrap_or(origin), f.axis.unwrap_or(axis))
}

/// Join the interfaces with `join` imprint or sliding: put both sides of
/// each onto its surface of revolution, and imprint those with `imprint`
/// (their patches go). Returns a report per interface (null for `patches`)
/// and the new index of every patch (`usize::MAX` for a patch that went).
fn join_interfaces(
    settings: &ConnectSettings,
    faces: &mut FaceLists,
    points: &mut Vec<Vec3>,
    patches: &mut Vec<Patch>,
    side_patch: &[[usize; 2]],
    side_faces: &[[Vec<usize>; 2]],
) -> Result<(Vec<Value>, Vec<usize>), EngineError> {
    use crate::connect_imprint::{Axis, SideFace, grow_ring, imprint, snap};
    let mut reports = vec![Value::Null; settings.interfaces.len()];
    let identity: Vec<usize> = (0..patches.len()).collect();
    if settings.interfaces.iter().all(|f| f.join == Join::Patches) {
        return Ok((reports, identity));
    }
    let mut new_points: Vec<Vec3> = Vec::new();
    let mut merged: Vec<(usize, usize)> = Vec::new();
    let mut moved: Vec<(usize, Vec3)> = Vec::new();
    let mut pieces: Vec<(Vec<usize>, usize, usize)> = Vec::new();
    let mut edge_points: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    let mut dropped: std::collections::HashSet<usize> = Default::default();
    let mut gone = vec![false; patches.len()];
    for (i, f) in settings.interfaces.iter().enumerate() {
        if f.join == Join::Patches {
            continue;
        }
        let fail = |e: String| bad(format!("interface {}: {e}", f.name));
        let (origin, axis) = interface_axis(settings, f);
        if v(axis).length() == 0.0 {
            return Err(fail("the axis has no length".into()));
        }
        let ax = Axis::new(v(origin), v(axis));
        let ks: [&Vec<usize>; 2] = [&side_faces[i][0], &side_faces[i][1]];
        let rings: [Vec<Vec<usize>>; 2] = [0, 1].map(|w| {
            ks[w]
                .iter()
                .map(|&k| faces.boundary_face(k).0.to_vec())
                .collect()
        });
        let slices: [Vec<&[usize]>; 2] =
            [0, 1].map(|w| rings[w].iter().map(|r| r.as_slice()).collect());
        let sn = snap(points, [&slices[0], &slices[1]], ax).map_err(fail)?;
        let mut report = json!({
            "name": f.name,
            "join": match f.join { Join::Imprint => "imprint", _ => "sliding" },
            "surface": sn.shape(),
            "axis": axis,
            "origin": origin,
            "ends_rz": sn.ends(),
            "reference_side": f.between[sn.reference],
            "largest_distance_from_the_surface": sn.off_line,
            "largest_node_move": sn.moved,
            "band_before": sn.band,
            "mean_face_size": sn.face_size,
            "faces": [rings[0].len(), rings[1].len()],
        });
        if f.join == Join::Sliding {
            report["patches"] = json!([
                patches[side_patch[i][0]].name,
                patches[side_patch[i][1]].name
            ]);
            reports[i] = report;
            continue;
        }
        let side_faces: [Vec<SideFace>; 2] = [0, 1].map(|w| {
            ks[w]
                .iter()
                .map(|&k| {
                    let (ring, cell, _) = faces.boundary_face(k);
                    SideFace {
                        ring: ring.to_vec(),
                        cell,
                    }
                })
                .collect()
        });
        let imp = imprint(
            points,
            [&side_faces[0], &side_faces[1]],
            &sn,
            points.len() + new_points.len(),
        )
        .map_err(fail)?;
        let worst = imp.uncovered[0].max(imp.uncovered[1]);
        if worst > 1e-3 {
            return Err(fail(format!(
                "the imprint leaves {worst:.3e} of a face uncovered: the two sides do not cover the same surface"
            )));
        }
        report["interior_faces"] = json!(imp.pieces.len());
        report["points_added"] = json!(imp.new_points.len());
        report["nodes_merged"] = json!(imp.merged.len());
        report["largest_uncovered_part_of_a_face"] = json!(imp.uncovered);
        report["degenerate_overlaps_dropped"] = json!(imp.dropped);
        report["corners_placed_by_position"] = json!(imp.loose_corners);
        report["overlap_sides_without_an_edge"] = json!(imp.unlabelled_edges);
        report["nodes_put_onto_the_other_side"] = json!(imp.moved_nodes.len());
        reports[i] = report;
        new_points.extend(imp.new_points);
        merged.extend(imp.merged);
        moved.extend(imp.moved_nodes);
        pieces.extend(imp.pieces);
        edge_points.extend(imp.edge_points);
        for w in 0..2 {
            dropped.extend(ks[w].iter().copied());
            gone[side_patch[i][w]] = true;
        }
    }
    if pieces.is_empty() {
        return Ok((reports, identity));
    }
    for (n, p) in moved {
        points[n] = p;
    }
    // nodes of side 1 that met a node of side 0
    if !merged.is_empty() {
        let map: HashMap<usize, usize> = merged.iter().copied().collect();
        faces.map_nodes(|a| map.get(&a).copied().unwrap_or(a));
    }
    points.extend(new_points);
    // the faces that share an edge with the interfaces get its points
    let mut flag = vec![false; points.len()];
    for &(a, b) in edge_points.keys() {
        flag[a] = true;
        flag[b] = true;
    }
    let touches = |ring: &[usize]| {
        let k = ring.len();
        (0..k).any(|i| flag[ring[i]] && flag[ring[(i + 1) % k]])
    };
    let mut edits = FaceEdits::default();
    for k in 0..faces.interior_count() {
        let ring = faces.interior_ring(k);
        if touches(ring)
            && let Some(r) = grow_ring(ring, &edge_points)
        {
            edits.interior.insert(k, r);
        }
    }
    for k in 0..faces.boundary_count() {
        if dropped.contains(&k) {
            continue;
        }
        let ring = faces.boundary_face(k).0;
        if touches(ring)
            && let Some(r) = grow_ring(ring, &edge_points)
        {
            edits.boundary.insert(k, r);
        }
    }
    let grown = edits.interior.len() + edits.boundary.len();
    edits.drop_boundary = dropped;
    edits.add_interior = pieces;
    let mut patch_map = vec![usize::MAX; patches.len()];
    let mut kept_patches = Vec::new();
    for (p, patch) in std::mem::take(patches).into_iter().enumerate() {
        if !gone[p] {
            patch_map[p] = kept_patches.len();
            kept_patches.push(patch);
        }
    }
    *patches = kept_patches;
    faces.edit(edits, &patch_map);
    // points no face names any more (merged nodes)
    if !merged.is_empty() {
        let used = faces.used_nodes(points.len());
        let mut new_id = vec![usize::MAX; points.len()];
        let mut next = 0;
        let old = std::mem::take(points);
        for (a, p) in old.into_iter().enumerate() {
            if used[a] {
                new_id[a] = next;
                next += 1;
                points.push(p);
            }
        }
        faces.map_nodes(|a| new_id[a]);
    }
    for r in reports.iter_mut().filter(|r| r["join"] == "imprint") {
        r["faces_given_points_by_all_imprints"] = json!(grown);
    }
    Ok((reports, patch_map))
}

/// Area of both sides of every interface and how far each side's face
/// centres lie from the other side's nodes (an upper bound of the gap:
/// the distance to the nearest node, not to the nearest face).
fn check_interfaces(mesh: &HandoffMesh, settings: &ConnectSettings, sides: &[Side]) -> Vec<Value> {
    let mut out = Vec::new();
    for (i, f) in settings.interfaces.iter().enumerate() {
        let side: Vec<&Side> = sides.iter().filter(|s| s.interface == i).collect();
        if side.len() != 2 {
            continue;
        }
        let mut stats = Vec::new();
        let mut centres: Vec<Vec<Vec3>> = Vec::new();
        let mut nodes: Vec<Vec<Vec3>> = Vec::new();
        let mut sizes = Vec::new();
        for s in &side {
            let mut a = 0.0;
            let mut c = Vec::new();
            let mut ns = std::collections::BTreeSet::new();
            let mut edge = 0.0;
            let faces = mesh.patch_faces(s.patch);
            let count = faces.len();
            for face in faces {
                let ring = mesh.face(face);
                let ar = area(&mesh.points, ring).length();
                a += ar;
                edge += ar.sqrt();
                let mut x = Vec3::ZERO;
                for &n in ring {
                    x = x + mesh.points[n];
                    ns.insert(n);
                }
                c.push(x * (1.0 / ring.len() as f64));
            }
            sizes.push(edge / count.max(1) as f64);
            stats.push((count, a));
            centres.push(c);
            nodes.push(ns.into_iter().map(|n| mesh.points[n]).collect());
            let _ = s.which;
        }
        let gap = |from: &[Vec3], to: &[Vec3], cell: f64| -> f64 {
            let grid = Grid::new(to, cell);
            from.iter()
                .map(|&p| grid.nearest(to, p))
                .fold(0.0, f64::max)
        };
        let cell = sizes.iter().cloned().fold(0.0, f64::max).max(1e-12);
        let g01 = gap(&centres[0], &nodes[1], cell);
        let g10 = gap(&centres[1], &nodes[0], cell);
        let (a0, a1) = (stats[0].1, stats[1].1);
        out.push(json!({
            "name": f.name,
            "sides": [
                {"patch": mesh.patches[side[0].patch].name, "faces": stats[0].0, "area": a0, "mean_face_size": sizes[0]},
                {"patch": mesh.patches[side[1].patch].name, "faces": stats[1].0, "area": a1, "mean_face_size": sizes[1]},
            ],
            "area_difference": (a0 - a1).abs() / a0.max(a1).max(f64::MIN_POSITIVE),
            "largest_distance_to_the_other_side": g01.max(g10),
        }));
    }
    out
}

/// Points binned in cubes, for nearest-point queries.
struct Grid {
    cell: f64,
    bins: HashMap<(i64, i64, i64), Vec<usize>>,
}

impl Grid {
    fn key(&self, p: Vec3) -> (i64, i64, i64) {
        (
            (p.x / self.cell).floor() as i64,
            (p.y / self.cell).floor() as i64,
            (p.z / self.cell).floor() as i64,
        )
    }

    fn new(points: &[Vec3], cell: f64) -> Self {
        let mut g = Self {
            cell,
            bins: HashMap::new(),
        };
        for (i, &p) in points.iter().enumerate() {
            let k = g.key(p);
            g.bins.entry(k).or_default().push(i);
        }
        g
    }

    /// Distance to the nearest point, searching rings of cubes outwards.
    fn nearest(&self, points: &[Vec3], p: Vec3) -> f64 {
        let (x, y, z) = self.key(p);
        let mut best = f64::MAX;
        for r in 0..64i64 {
            for i in -r..=r {
                for j in -r..=r {
                    for k in -r..=r {
                        if i.abs().max(j.abs()).max(k.abs()) != r {
                            continue;
                        }
                        if let Some(b) = self.bins.get(&(x + i, y + j, z + k)) {
                            for &q in b {
                                best = best.min((points[q] - p).length());
                            }
                        }
                    }
                }
            }
            if best <= r as f64 * self.cell {
                return best;
            }
        }
        best
    }
}

/// The FoehnCraft tables a case of the connected mesh starts from: per
/// rotating part a `[[sliding]]` table when it has sliding interfaces, else
/// an `[[mrf]]` table (which needs every interface of the part imprinted);
/// a note per interface.
fn case_tables(settings: &ConnectSettings, mesh: &HandoffMesh) -> String {
    let mut t =
        String::from("# FoehnCraft tables for the connected mesh (written by mesh.connect).\n");
    let part_of = |s: &str| s.split_once(':').map_or("", |x| x.0).to_string();
    for p in &settings.parts {
        let Some(r) = &p.rotating else { continue };
        let zone = handoff_name(&p.name);
        let touching: Vec<&InterfaceSettings> = settings
            .interfaces
            .iter()
            .filter(|f| f.between.iter().any(|s| part_of(s) == p.name))
            .collect();
        let sliding = touching.iter().any(|f| f.join == Join::Sliding);
        let open: Vec<&str> = touching
            .iter()
            .filter(|f| f.join == Join::Patches)
            .map(|f| f.name.as_str())
            .collect();
        if sliding {
            let rotor = handoff_name(&format!("{}_rotor_interface", p.name));
            let stator = handoff_name(&format!("{}_stator_interface", p.name));
            t += &format!(
                "\n# the rotor {zone} turns through the stator in a transient run (needs [time];\n\
                 # [solver] extrapolation = false, outer_iterations >= 2); its walls move with it\n\
                 [[sliding]]\nzone = \"{zone}\"\norigin = {:?}\naxis = {:?}\nrpm = {:?}\n\
                 rotor_interface = \"{rotor}\"\nstator_interface = \"{stator}\"\n",
                r.origin, r.axis, r.rpm
            );
        } else {
            if !open.is_empty() {
                t += &format!(
                    "\n# the interfaces {} of {zone} are patches whose faces do not match: [[mrf]]\n\
                     # needs them joined (join = \"imprint\")\n",
                    open.join(", ")
                );
            }
            t += &format!(
                "\n[[mrf]]\nzone = \"{zone}\"\norigin = {:?}\naxis = {:?}\nrpm = {:?}\n",
                r.origin, r.axis, r.rpm
            );
        }
    }
    for f in &settings.interfaces {
        let parts: Vec<String> = f.between.iter().map(|s| part_of(s)).collect();
        match f.join {
            Join::Imprint => {
                t += &format!(
                    "\n# interface {}: imprinted, interior faces between {} and {}\n",
                    f.name, parts[0], parts[1]
                );
            }
            Join::Sliding => {
                t += &format!(
                    "\n# interface {}: sliding, the boundaries of the [[sliding]] table above\n",
                    f.name
                );
            }
            Join::Patches => {
                let name = |w: usize| {
                    let n = handoff_name(&format!("{}_{}", f.name, parts[w]));
                    mesh.patches
                        .iter()
                        .find(|p| p.name.starts_with(&n))
                        .map_or(n, |p| p.name.clone())
                };
                t += &format!(
                    "\n# interface {}: the patches {} and {}, faces that do not match; FoehnCraft joins them only as a sliding pair (join = \"sliding\"), so use join = \"imprint\" for a fixed one\n",
                    f.name,
                    name(0),
                    name(1)
                );
            }
        }
    }
    t
}

/// Connect the parts and write the bundle: `foehncraft.vtkhdf`,
/// `report.json`, `foehncraft-tables.toml` and `mesh-evidence.json` into a
/// new directory.
pub fn generate(
    settings: &ConnectSettings,
    read: &dyn Fn(&str) -> Result<Vec<u8>, EngineError>,
    dir: &crate::MeshDirectory,
    name: &std::ffi::OsStr,
) -> Result<Value, EngineError> {
    let (mesh, report) = connect(settings, read)?;
    let json_report = serde_json::to_vec_pretty(&report)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    let tables = case_tables(settings, &mesh);
    let fail = crate::handoff::stream_error;
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    let format = crate::handoff::HandoffFormat::Vtkhdf;
    bundle
        .stream(format.file_name(), |w| {
            format.write(&mesh, &[("koflcraft_algorithm", ALGORITHM.to_string())], w)
        })
        .map_err(fail)?;
    bundle
        .stream("report.json", |w| w.write_all(&json_report))
        .map_err(fail)?;
    bundle
        .stream("foehncraft-tables.toml", |w| w.write_all(tables.as_bytes()))
        .map_err(fail)?;
    let evidence = crate::handoff::evidence(&mesh, ALGORITHM, bundle.files())?;
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    bundle.finish();
    Ok(report)
}

/// The generator named in the files.
pub const ALGORITHM: &str = "mesh.connect";

#[cfg(test)]
mod tests {
    use super::*;

    /// One hexahedron spanning 90° of a ring (r 1 to 2, z 0 to 1, flat
    /// faces): its θ = 0 side is periodic with its θ = 90° side.
    const QUARTER: &str = "(2 3)
(10 (0 1 8 0 3))
(10 (1 1 8 1 3)(
1 0 0
2 0 0
2 0 1
1 0 1
0 1 0
0 2 0
0 2 1
0 1 1
))
(12 (0 1 1 0))
(12 (2 1 1 1 4))
(13 (0 1 6 0))
(13 (3 1 1 c 4)(
1 2 3 4 1 0
))
(13 (4 2 2 8 4)(
8 7 6 5 1 0
))
(18 (1 1 3 4)(
1 2
))
(13 (5 3 4 3 4)(
1 5 6 2 1 0
4 3 7 8 1 0
))
(13 (6 5 5 a 4)(
2 6 7 3 1 0
))
(13 (7 6 6 24 4)(
1 4 8 5 1 0
))
";

    fn settings(
        copies: usize,
        interfaces: Vec<InterfaceSettings>,
        second: bool,
    ) -> ConnectSettings {
        let part = |name: &str, scale: f64| PartSettings {
            name: name.into(),
            mesh: "quarter.msh".into(),
            scale,
            copies,
            axis: [0.0, 0.0, 1.0],
            origin: [0.0; 3],
            rotating: None,
            rename: BTreeMap::new(),
        };
        let mut parts = vec![part("ring", 1.0)];
        if second {
            parts.push(part("outer", 2.0));
        }
        ConnectSettings { parts, interfaces }
    }

    fn read(_: &str) -> Result<Vec<u8>, EngineError> {
        Ok(QUARTER.as_bytes().to_vec())
    }

    #[test]
    fn four_copies_of_a_quarter_close_the_ring() {
        let (mesh, report) = connect(&settings(4, vec![], false), &read).unwrap();
        let s = mesh.summary();
        // the welded periodic sides become the 4 interior faces, their
        // nodes are shared: 8 nodes of the quarter, 4 on each weld
        assert_eq!((s.cells, s.interior_faces, s.boundary_faces), (4, 4, 16));
        assert_eq!(s.points, 16);
        let quarter = connect(&settings(1, vec![], false), &read)
            .unwrap()
            .0
            .summary();
        assert!((s.total_volume - 4.0 * quarter.total_volume).abs() < 1e-12);
        let names: Vec<&str> = mesh.patches.iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names, ["ring_wall", "ring_velocity-inlet", "ring_outflow"]);
        assert_eq!(report["parts"][0]["periodic_pairs_welded"], 4);
    }

    #[test]
    fn copies_that_do_not_fit_the_periodic_sides_are_refused() {
        let e = connect(&settings(3, vec![], false), &read).unwrap_err();
        assert!(e.message.contains("90.0000° apart"), "{}", e.message);
    }

    #[test]
    fn an_interface_joins_two_parts_as_two_patches() {
        // the second ring is the first scaled by 2: r 2 to 4, so the inlet
        // of the first (r = 2) meets the outflow of the second (r = 2)
        let f = InterfaceSettings {
            name: "gap".into(),
            between: ["ring:velocity-inlet".into(), "outer:outflow".into()],
            join: Join::Patches,
            axis: None,
            origin: None,
        };
        let (mesh, report) = connect(&settings(4, vec![f], true), &read).unwrap();
        assert_eq!(mesh.zones, ["ring", "outer"]);
        let gap = &report["interfaces"][0];
        assert_eq!(gap["sides"][0]["patch"], "gap_ring");
        assert_eq!(gap["sides"][1]["patch"], "gap_outer");
        // the outer ring is twice as high: half of its inner side is
        // not on the first ring's outer side
        let (a, b) = (
            gap["sides"][0]["area"].as_f64().unwrap(),
            gap["sides"][1]["area"].as_f64().unwrap(),
        );
        assert!((b / a - 2.0).abs() < 1e-12);
        let bad = InterfaceSettings {
            name: "gap".into(),
            between: ["ring:nothing".into(), "outer:outflow".into()],
            join: Join::Patches,
            axis: None,
            origin: None,
        };
        let e = connect(&settings(4, vec![bad], true), &read).unwrap_err();
        assert!(e.message.contains("has no zone nothing"), "{}", e.message);
    }

    /// A Fluent mesh (ASCII) of a ring sector: `nr` × `nt` × `nz` hexahedra
    /// between the radii `r` and the heights `z`, `angle` degrees from the
    /// x axis, nodes on the circles; zones `inner`, `outer`, `bottom`,
    /// `top` (walls by type), the two cut sides periodic with their face
    /// pairs.
    fn sector(r: [f64; 2], z: [f64; 2], angle: f64, n: [usize; 3]) -> String {
        let [nr, nt, nz] = n;
        let node = |i: usize, j: usize, k: usize| 1 + i + (nr + 1) * (j + (nt + 1) * k);
        let cell = |i: usize, j: usize, k: usize| 1 + i + nr * (j + nt * k);
        let mut t = String::from("(2 3)\n");
        let np = (nr + 1) * (nt + 1) * (nz + 1);
        let nc = nr * nt * nz;
        t += &format!("(10 (0 1 {np:x} 0 3))\n(10 (1 1 {np:x} 1 3)(\n");
        for k in 0..=nz {
            for j in 0..=nt {
                for i in 0..=nr {
                    let rr = r[0] + (r[1] - r[0]) * i as f64 / nr as f64;
                    let th = (angle * j as f64 / nt as f64).to_radians();
                    let zz = z[0] + (z[1] - z[0]) * k as f64 / nz as f64;
                    t += &format!(
                        "{:.17e} {:.17e} {:.17e}\n",
                        rr * th.cos(),
                        rr * th.sin(),
                        zz
                    );
                }
            }
        }
        t += "))\n";
        t += &format!("(12 (0 1 {nc:x} 0))\n(12 (2 1 {nc:x} 1 4))\n");
        // faces: (zone, bc, ring, c0, c1)
        let mut zones: Vec<(usize, usize, &str, Vec<String>)> = vec![
            (3, 2, "int", vec![]),
            (4, 3, "inner", vec![]),
            (5, 3, "outer", vec![]),
            (6, 3, "bottom", vec![]),
            (7, 3, "top", vec![]),
            (8, 12, "per", vec![]),
            (9, 8, "shadow", vec![]),
        ];
        // a face across direction d at index s, its corner (a, b) lattice
        let quad = |d: usize, s: usize, a: usize, b: usize| -> [usize; 4] {
            // (r, t, z) right-handed: d = r -> (t, z), t -> (z, r), z -> (r, t)
            let at = |da: usize, db: usize| match d {
                0 => node(s, a + da, b + db),
                1 => node(b + db, s, a + da),
                _ => node(a + da, b + db, s),
            };
            [at(0, 0), at(1, 0), at(1, 1), at(0, 1)]
        };
        let ring = |q: [usize; 4], flip: bool| {
            let q = if flip { [q[0], q[3], q[2], q[1]] } else { q };
            format!("{:x} {:x} {:x} {:x}", q[0], q[1], q[2], q[3])
        };
        let mut pairs = Vec::new();
        for d in 0..3 {
            let (ns, na, nb) = match d {
                0 => (nr, nt, nz),
                1 => (nt, nz, nr),
                _ => (nz, nr, nt),
            };
            for s0 in 0..=ns {
                for a in 0..na {
                    for b in 0..nb {
                        let c = |s: usize| match d {
                            0 => cell(s, a, b),
                            1 => cell(b, s, a),
                            _ => cell(a, b, s),
                        };
                        let q = quad(d, s0, a, b);
                        // normal +d from c0 to c1; on the low end out of c0 (-d)
                        let (zone, line) = if s0 == 0 {
                            let z = [4, 8, 6][d];
                            (z, format!("{} {:x} 0", ring(q, true), c(0)))
                        } else if s0 == ns {
                            let z = [5, 9, 7][d];
                            (z, format!("{} {:x} 0", ring(q, false), c(ns - 1)))
                        } else {
                            (3, format!("{} {:x} {:x}", ring(q, false), c(s0 - 1), c(s0)))
                        };
                        if d == 1 && s0 == 0 {
                            pairs.push((a, b));
                        }
                        if let Some(x) = zones.iter_mut().find(|x| x.0 == zone) {
                            x.3.push(line);
                        }
                    }
                }
            }
        }
        let mut first = 1;
        let mut range = std::collections::HashMap::new();
        t += &format!(
            "(13 (0 1 {:x} 0))\n",
            zones.iter().map(|z| z.3.len()).sum::<usize>()
        );
        for (id, bc, _, lines) in &zones {
            let last = first + lines.len() - 1;
            range.insert(*id, first);
            t += &format!(
                "(13 ({id:x} {first:x} {last:x} {bc:x} 4)(\n{}\n))\n",
                lines.join("\n")
            );
            first = last + 1;
        }
        // periodic pairs: face k of zone 8 with face k of zone 9 (same a, b)
        let (p0, s0) = (range[&8], range[&9]);
        t += &format!("(18 ({:x} {:x} 8 9)(\n", p0, p0 + pairs.len() - 1);
        for k in 0..pairs.len() {
            t += &format!("{:x} {:x}\n", p0 + k, s0 + k);
        }
        t += "))\n";
        for (id, bc, name, _) in &zones {
            let kind = match bc {
                2 => "interior",
                12 => "periodic",
                8 => "shadow",
                _ => "wall",
            };
            t += &format!("(45 ({id} {kind} {name})())\n");
        }
        t
    }

    /// Every edge of every cell is used by two of its faces, once in each
    /// direction (faces wound out of the cell): the cells are closed
    /// polyhedra, no hanging node.
    fn watertight(mesh: &HandoffMesh) -> usize {
        let mut edges: Vec<HashMap<(usize, usize), i32>> = vec![HashMap::new(); mesh.cell_count()];
        let ni = mesh.neighbour.len();
        for f in 0..mesh.face_count() {
            let ring = mesh.face(f);
            let k = ring.len();
            let mut add = |c: usize, s: i32| {
                for i in 0..k {
                    let (a, b) = (ring[i], ring[(i + 1) % k]);
                    let (key, sign) = if a < b { ((a, b), s) } else { ((b, a), -s) };
                    *edges[c].entry(key).or_insert(0) += sign;
                }
            };
            add(mesh.owner[f], 1);
            if f < ni {
                add(mesh.neighbour[f], -1);
            }
        }
        edges
            .iter()
            .map(|e| e.values().filter(|&&v| v != 0).count())
            .sum()
    }

    fn two_rings(
        join: Join,
        outer_z: f64,
        rotating: bool,
    ) -> (ConnectSettings, HashMap<String, String>) {
        let mut files = HashMap::new();
        files.insert(
            "in.msh".to_string(),
            sector([1.0, 2.0], [0.0, 1.0], 90.0, [2, 3, 2]),
        );
        files.insert(
            "out.msh".to_string(),
            sector([2.0, 3.0], [0.0, outer_z], 72.0, [2, 2, 3]),
        );
        let part = |name: &str, mesh: &str, copies: usize| PartSettings {
            name: name.into(),
            mesh: mesh.into(),
            scale: 1.0,
            copies,
            axis: [0.0, 0.0, 1.0],
            origin: [0.0; 3],
            rotating: None,
            rename: BTreeMap::new(),
        };
        let mut a = part("rotor", "in.msh", 4);
        if rotating {
            a.rotating = Some(Rotating {
                origin: [0.0; 3],
                axis: [0.0, 0.0, 1.0],
                rpm: 100.0,
            });
        }
        let mut b = part("stator", "out.msh", 5);
        b.rename.insert("*o*".into(), "walls".into());
        let settings = ConnectSettings {
            parts: vec![a, b],
            interfaces: vec![InterfaceSettings {
                name: "gap".into(),
                between: ["rotor:outer".into(), "stator:inner".into()],
                join,
                axis: None,
                origin: None,
            }],
        };
        (settings, files)
    }

    /// Keep rule (SW-18). Invariant (MD-28 v1.47, CORE-04): the cells on
    /// both sides of an imprinted interface are closed polyhedra (every
    /// edge used twice, once each way), the interface patches are gone and
    /// the overlaps are interior faces. Breaks if the faces that touch the
    /// interface are not given the new points on their edges (`grow_ring`):
    /// the areas still add up, so only this edge count sees the hanging
    /// nodes. (Leaving out the points on overlap edges is not seen here,
    /// since these faces never meet mid-edge; the turbine needs it.)
    #[test]
    fn an_imprint_joins_two_rings_whose_faces_differ_into_closed_cells() {
        let (settings, files) = two_rings(Join::Imprint, 1.0, false);
        let read = |n: &str| Ok(files[n].as_bytes().to_vec());
        let (mesh, report) = connect(&settings, &read).unwrap();
        assert_eq!(watertight(&mesh), 0);
        let names: Vec<&str> = mesh.patches.iter().map(|p| p.name.as_str()).collect();
        assert!(!names.iter().any(|n| n.starts_with("gap")), "{names:?}");
        // bottom, top, outer and inner of the stator renamed into one
        assert!(names.contains(&"stator_walls"), "{names:?}");
        let gap = &report["interfaces"][0];
        assert_eq!(gap["surface"], "cylinder");
        let pieces = gap["interior_faces"].as_u64().unwrap();
        // 12 x 2 rotor faces, 10 x 3 stator faces on the circle: the
        // overlaps at least as many as the finer side, fewer than all pairs
        assert!(
            (30..=12 * 2 * 10 * 3).contains(&(pieces as usize)),
            "{pieces}"
        );
        assert!(gap["points_added"].as_u64().unwrap() > 0);
        assert!(gap["largest_uncovered_part_of_a_face"][0].as_f64().unwrap() < 1e-9);
        // the volume of the two rings (the cells are cut by chords, the
        // interface now runs through points on the circle)
        let v = mesh.summary().total_volume;
        let exact = std::f64::consts::PI * (9.0 - 1.0);
        assert!((v - exact).abs() < 0.08 * exact, "{v} {exact}");
    }

    /// Keep rule (SW-18). Invariant (MD-28 v1.47): the two sides of a
    /// sliding interface lie on one band of one surface of revolution and
    /// carry the boundary names of the `[[sliding]]` table. Breaks if the
    /// snap leaves the sides on their own circles or bands (FoehnCraft then
    /// refuses the areas) or if the names and the table drift apart; the
    /// imprint test does not see either, since its patches go.
    #[test]
    fn a_sliding_interface_lies_on_one_band_and_is_named_for_foehncraft() {
        let (settings, files) = two_rings(Join::Sliding, 1.0, true);
        let read = |n: &str| Ok(files[n].as_bytes().to_vec());
        let (mesh, report) = connect(&settings, &read).unwrap();
        let names: Vec<&str> = mesh.patches.iter().map(|p| p.name.as_str()).collect();
        assert!(names.contains(&"rotor_rotor_interface"), "{names:?}");
        assert!(names.contains(&"rotor_stator_interface"), "{names:?}");
        // every node of both patches on r = 2, the z of both bands 0 and 1
        for p in 0..mesh.patches.len() {
            if !mesh.patches[p].name.ends_with("_interface") {
                continue;
            }
            let (mut lo, mut hi) = (f64::MAX, f64::MIN);
            for f in mesh.patch_faces(p) {
                for &n in mesh.face(f) {
                    let q = mesh.points[n];
                    assert!((q.x.hypot(q.y) - 2.0).abs() < 1e-12);
                    lo = lo.min(q.z);
                    hi = hi.max(q.z);
                }
            }
            assert!(lo.abs() < 1e-12 && (hi - 1.0).abs() < 1e-12, "{lo} {hi}");
        }
        assert_eq!(report["interfaces"][0]["join"], "sliding");
        let tables = case_tables(&settings, &mesh);
        assert!(tables.contains("[[sliding]]\nzone = \"rotor\""), "{tables}");
        assert!(
            tables.contains("rotor_interface = \"rotor_rotor_interface\""),
            "{tables}"
        );
    }

    /// Keep rule (SW-18). Invariant (AG-08): sides that do not cover the
    /// same band are refused, never imprinted with a hole. Breaks if the
    /// uncovered share of a face stops being checked; the cell check alone
    /// would accept the uncovered rest as boundary faces of no patch.
    #[test]
    fn an_imprint_of_sides_that_do_not_cover_the_same_band_is_refused() {
        let (settings, files) = two_rings(Join::Imprint, 1.5, false);
        let read = |n: &str| Ok(files[n].as_bytes().to_vec());
        let e = connect(&settings, &read).unwrap_err();
        assert!(e.message.contains("same band"), "{}", e.message);
    }

    /// Keep rule (SW-18). Invariant: a sliding interface joins a rotating
    /// part to a standing one, so the rotor side is known. Breaks if two
    /// standing parts get a `[[sliding]]` pair named for neither; no other
    /// test has two standing parts on a sliding interface.
    #[test]
    fn a_sliding_interface_needs_one_rotating_side() {
        let (settings, files) = two_rings(Join::Sliding, 1.0, false);
        let read = |n: &str| Ok(files[n].as_bytes().to_vec());
        let e = connect(&settings, &read).unwrap_err();
        assert!(e.message.contains("rotating part"), "{}", e.message);
    }

    /// Keep rule (SW-18). Invariant: in `rename` an exact zone name wins
    /// over a pattern and a longer pattern over a shorter one, so
    /// `{"SC-Inlet": "inlet", "*": "wall"}` keeps the inlet. Breaks if the
    /// order of the map decides (BTreeMap puts `*` first); the ring tests
    /// rename with one pattern only.
    #[test]
    fn zone_names_match_patterns_exact_names_first() {
        let mut m = BTreeMap::new();
        m.insert("SC-Inlet".to_string(), "inlet".to_string());
        m.insert("*".to_string(), "wall".to_string());
        m.insert("r1_*".to_string(), "blade".to_string());
        assert_eq!(renamed(&m, "SC-Inlet").unwrap().1, "inlet");
        assert_eq!(renamed(&m, "SV-PS").unwrap().1, "wall");
        assert_eq!(renamed(&m, "r1_hub_3").unwrap().1, "blade");
        assert!(glob("a*b*c", "aXXbYc") && !glob("a*b*c", "aXXcYb"));
    }
}
