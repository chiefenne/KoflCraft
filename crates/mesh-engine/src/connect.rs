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
use mesh_io::fluent::{FaceLists, FluentMesh, read_fluent, role_of};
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
    for (i, f) in settings.interfaces.iter().enumerate() {
        for (w, side) in f.between.iter().enumerate() {
            let part = side.split_once(':').map_or("", |s| s.0);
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
            zone_label[z] = Some((
                handoff_name(&format!("{}_{}", part.name, label)),
                role_of(&m.face_zone_kind(z), &label),
            ));
        }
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
        }));
    }
    for (i, f) in settings.interfaces.iter().enumerate() {
        for w in 0..2 {
            if side_found[i][w] == 0 {
                return Err(bad(format!(
                    "interface {}: the side {} has no boundary faces",
                    f.name, f.between[w]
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
    let interior = faces.interior_count();
    let boundary = faces.boundary_count();
    // drop patches without faces? keep: every zone of the files had faces
    let sides: Vec<Side> = settings
        .interfaces
        .iter()
        .enumerate()
        .flat_map(|(i, _)| (0..2).map(move |w| (i, w)))
        .map(|(i, w)| Side {
            interface: i,
            which: w,
            patch: side_patch[i][w],
        })
        .collect();
    let mesh = faces
        .finish(kept, cell_zone, zones, patches)
        .map_err(|e| EngineError::new(ErrorCode::InvalidConnectivity, e))?;
    let interfaces = check_interfaces(&mesh, settings, &sides);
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
        "note": "interfaces between parts are written as two patches (role interface) with faces that do not match: FoehnCraft's [[sliding]] imprints a rotor-stator interface on a surface of revolution; a fixed interface that does not match (D58) is not in FoehnCraft yet",
    });
    Ok((mesh, report))
}

/// Area of both sides of every interface and how far each side's face
/// centres lie from the other side's nodes (an upper bound of the gap:
/// the distance to the nearest node, not to the nearest face).
fn check_interfaces(mesh: &HandoffMesh, settings: &ConnectSettings, sides: &[Side]) -> Vec<Value> {
    let mut out = Vec::new();
    for (i, f) in settings.interfaces.iter().enumerate() {
        let side: Vec<&Side> = sides.iter().filter(|s| s.interface == i).collect();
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

/// The FoehnCraft tables a case of the connected mesh starts from: one
/// `[[mrf]]` per rotating part and a commented `[[sliding]]` for the
/// interfaces that touch a rotating part.
fn case_tables(settings: &ConnectSettings, mesh: &HandoffMesh) -> String {
    let mut t = String::from(
        "# FoehnCraft tables for the connected mesh (written by mesh.connect).\n\
         # Interfaces between parts are two patches each whose faces do not match.\n",
    );
    for p in &settings.parts {
        if let Some(r) = &p.rotating {
            t += &format!(
                "\n[[mrf]]\nzone = \"{}\"\norigin = {:?}\naxis = {:?}\nrpm = {:?}\n",
                handoff_name(&p.name),
                r.origin,
                r.axis,
                r.rpm
            );
        }
    }
    for f in &settings.interfaces {
        let parts: Vec<&str> = f
            .between
            .iter()
            .map(|s| s.split_once(':').map_or("", |x| x.0))
            .collect();
        let rot: Vec<bool> = parts
            .iter()
            .map(|n| {
                settings
                    .parts
                    .iter()
                    .any(|p| p.name == *n && p.rotating.is_some())
            })
            .collect();
        let name = |w: usize| {
            let n = handoff_name(&format!("{}_{}", f.name, parts[w]));
            mesh.patches
                .iter()
                .find(|p| p.name.starts_with(&n))
                .map_or(n, |p| p.name.clone())
        };
        if rot[0] != rot[1] {
            let (r, s) = if rot[0] { (0, 1) } else { (1, 0) };
            t += &format!(
                "\n# interface {}: rotor side {}, stator side {} (a transient sliding mesh):\n\
                 # [[sliding]]\n# zone = \"{}\"\n# rotor_interface = \"{}\"\n# stator_interface = \"{}\"\n",
                f.name,
                name(r),
                name(s),
                handoff_name(parts[r]),
                name(r),
                name(s)
            );
        } else {
            t += &format!(
                "\n# interface {}: {} and {}, both fixed; FoehnCraft has no fixed interface whose faces do not match yet (D58)\n",
                f.name,
                name(0),
                name(1)
            );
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
        };
        let e = connect(&settings(4, vec![bad], true), &read).unwrap_err();
        assert!(e.message.contains("has no zone nothing"), "{}", e.message);
    }
}
