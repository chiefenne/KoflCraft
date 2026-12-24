//! Several regions in one mesh (MD-01, MD-02, MD-06, MD-07, MD-14, MD-20,
//! MD-21, FC-12): fluids, solids and porous bodies as cell zones that share
//! the faces of their contacts, for conjugate heat transfer and the region
//! model of FoehnCraft (its D112).
//!
//! The surfaces between the regions are built into the one tetrahedral
//! scaffold as inner surfaces and cracked into two sides, as a
//! zero-thickness shell and a rotor interface are, so every region is
//! meshed in the same run and the two sides of a contact are the same faces
//! by construction. Before the crack the scaffold's tetrahedra are flooded
//! from each region's point up to those surfaces, which names the region on
//! each side of every contact and keeps the wall layers out of the solids.
//! After the build every cell gets the zone of its side, and each contact is
//! written as interior faces between two zones or as two patches
//! `<a>_to_<b>` and `<b>_to_<a>` with role `interface`.

use std::collections::{BTreeMap, HashMap};

use mesh_algorithms::duct::{self, DuctMesh, Scaffold};
use mesh_algorithms::revolved_surface::RevolvedRegion;
use mesh_core::geometry::Vec3;
use mesh_io::handoff::{ZoneKind, ZoneTag};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::duct::ShellConfig;
use crate::zones::{InterfaceMode, RotorZone, Split, ZonesConfig};
use crate::{EngineError, ErrorCode};

/// The most regions and contact surfaces of one build.
pub const MAX_REGIONS: usize = 256;

/// The least share of a contact's area that the faces between its two
/// zones must have in the finished mesh (see [`check_contacts`]).
const CURVED_AREA_SHARE: f64 = 0.9;

/// A region. Of an STL: the part of the model around `point`, up to the
/// model's boundary and the contact surfaces. Of a STEP assembly: the
/// body or closed space of that name (`*` stands for any run of
/// characters, so `tube_*` is every tube), which needs no point.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Region {
    /// The name of its cell zone.
    pub name: String,
    /// `fluid`, `solid` or `porous` (FoehnCraft's region kinds). Needed
    /// for an STL; for a body or space of a STEP assembly the default is
    /// `solid` for a body and `fluid` for a space.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<ZoneKind>,
    /// A material tag such as `water` or `copper`; KoflCraft sets no
    /// material property.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
    /// A point inside the region, away from its walls (model units):
    /// needed for an STL, not taken for a STEP assembly.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub point: Option<[f64; 3]>,
    /// The mesher of the region (MD-23): `polyhedral_layers` for a fluid,
    /// `polyhedral` or `thin_prisms` for a solid. Left out: the first of
    /// these. `thin_prisms` needs a body of a STEP assembly that can be
    /// swept (`domain.propose` says which can).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesher: Option<crate::flow::Mesher>,
}

/// A surface between regions.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "shape", rename_all = "snake_case", deny_unknown_fields)]
pub enum ContactSurface {
    /// A flat contact: a convex polygon that reaches to the walls or past
    /// them; the part outside the model is ignored.
    Plane {
        polygon: Vec<[f64; 3]>,
        /// Cell size on the contact. Default: as on a shell.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        size: Option<f64>,
    },
    /// A contact of revolution (a tube wall): a meridian profile of (r, z)
    /// pairs about an axis, as a rotor zone's. Each end lies on the axis or
    /// on a patch edge of the boundary along that circle.
    Revolved {
        origin: [f64; 3],
        axis: [f64; 3],
        profile: Vec<[f64; 2]>,
        /// Cell size on the contact. Default: the local size of the build.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        size: Option<f64>,
    },
}

/// The regions of a build and the surfaces between them.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct DomainsConfig {
    pub regions: Vec<Region>,
    /// The surfaces that separate the regions of an STL. The contacts of
    /// a STEP assembly are the faces its bodies share, so it names none.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub contacts: Vec<ContactSurface>,
    /// How each contact is written: `internal` (default, one conformal
    /// mesh) or `patches`.
    #[serde(default)]
    pub interface: InterfaceMode,
}

fn invalid(m: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, m)
}

fn failed(m: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::ValidationFailed, m)
}

pub(crate) fn valid_name(n: &str) -> bool {
    !n.is_empty()
        && n.len() <= 64
        && n.chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
}

/// The contact surfaces in the form the scaffold takes them: the flat ones
/// as shells, the ones of revolution as rotor interfaces, in that order.
pub struct Surfaces {
    pub shells: Vec<ShellConfig>,
    pub revolved: ZonesConfig,
    pub regions: Vec<RevolvedRegion>,
    /// For each scaffold surface (shells first), the number of its contact
    /// in the settings, from 1.
    pub number: Vec<usize>,
}

impl Surfaces {
    pub fn len(&self) -> usize {
        self.number.len()
    }

    pub fn is_empty(&self) -> bool {
        self.number.is_empty()
    }

    /// The provisional patch names of surface `k`'s two sides, until the
    /// flood names the regions on them.
    pub fn provisional(&self, k: usize) -> (String, String) {
        let n = self.number[k];
        (format!("contact_{n}"), format!("contact_{n}_back"))
    }
}

impl Surfaces {
    /// `n` surfaces that are in the scaffold already (the contacts of a
    /// STEP assembly).
    pub fn given(n: usize, interface: InterfaceMode) -> Self {
        Self {
            shells: Vec::new(),
            revolved: ZonesConfig {
                rotors: Vec::new(),
                stator: String::new(),
                interface,
            },
            regions: Vec::new(),
            number: (1..=n).collect(),
        }
    }
}

impl DomainsConfig {
    /// Check the names, points and surfaces; return the surfaces for the
    /// scaffold.
    pub fn surfaces(&self) -> Result<Surfaces, EngineError> {
        if self.regions.len() < 2 {
            return Err(invalid(
                "domains.regions needs at least two regions (one region is a mesh without domains)",
            ));
        }
        if self.regions.len() > MAX_REGIONS || self.contacts.len() > MAX_REGIONS {
            return Err(invalid(format!(
                "domains takes at most {MAX_REGIONS} regions and {MAX_REGIONS} contacts"
            )));
        }
        if self.contacts.is_empty() {
            return Err(invalid(
                "domains.contacts is empty: at least one surface must separate the regions",
            ));
        }
        for (i, r) in self.regions.iter().enumerate() {
            if !valid_name(&r.name) {
                return Err(invalid(format!(
                    "region name {:?} must be letters, digits, _ and - (at most 64)",
                    r.name
                )));
            }
            if self.regions[..i].iter().any(|o| o.name == r.name) {
                return Err(invalid(format!("two regions are named {:?}", r.name)));
            }
            if r.material.as_ref().is_some_and(|m| !valid_name(m)) {
                return Err(invalid(format!(
                    "region {}: the material tag must be letters, digits, _ and - (at most 64)",
                    r.name
                )));
            }
            if r.kind.is_none() {
                return Err(invalid(format!(
                    "region {}: kind is missing (fluid, solid or porous)",
                    r.name
                )));
            }
            let Some(point) = r.point else {
                return Err(invalid(format!(
                    "region {}: point is missing (a point inside the region, away from its walls)",
                    r.name
                )));
            };
            if point.iter().any(|v| !v.is_finite()) {
                return Err(invalid(format!(
                    "region {}: the point must be finite",
                    r.name
                )));
            }
        }
        let mut out = Surfaces {
            shells: Vec::new(),
            revolved: ZonesConfig {
                rotors: Vec::new(),
                stator: String::new(),
                interface: self.interface,
            },
            regions: Vec::new(),
            number: Vec::new(),
        };
        let mut later = Vec::new();
        for (i, c) in self.contacts.iter().enumerate() {
            let n = i + 1;
            let bad_size = |s: &Option<f64>| s.is_some_and(|s| !(s.is_finite() && s > 0.0));
            match c {
                ContactSurface::Plane { polygon, size } => {
                    if bad_size(size) {
                        return Err(invalid(format!("contact {n}: size must be positive")));
                    }
                    let shell = ShellConfig {
                        name: format!("contact_{n}"),
                        polygon: polygon.clone(),
                        size: *size,
                        edge_size: None,
                    };
                    crate::duct::check_shell(&out.shells, &shell)
                        .map_err(|e| invalid(format!("contact {n}: {}", e.message)))?;
                    out.shells.push(shell);
                    out.number.push(n);
                }
                ContactSurface::Revolved {
                    origin,
                    axis,
                    profile,
                    size,
                } => {
                    if bad_size(size) {
                        return Err(invalid(format!("contact {n}: size must be positive")));
                    }
                    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
                    let region = RevolvedRegion::new(v(*origin), v(*axis), profile.clone())
                        .map_err(|e| invalid(format!("contact {n}: {e}")))?;
                    out.revolved.rotors.push(RotorZone {
                        name: format!("contact_{n}"),
                        origin: *origin,
                        axis: *axis,
                        profile: profile.clone(),
                        size: *size,
                    });
                    out.regions.push(region);
                    later.push(n);
                }
            }
        }
        out.number.extend(later);
        Ok(out)
    }

    fn tags(&self) -> Vec<ZoneTag> {
        self.regions
            .iter()
            .map(|r| ZoneTag {
                kind: r.kind,
                material: r.material.clone(),
            })
            .collect()
    }
}

/// What the flood of the scaffold found.
#[derive(Clone, Debug, PartialEq)]
pub struct Labels {
    /// For each scaffold surface: the region its normal points into and
    /// the region behind it.
    pub sides: Vec<(usize, usize)>,
    /// The final patch names of each surface's two sides:
    /// (`<front>_to_<back>`, `<back>_to_<front>`).
    pub names: Vec<(String, String)>,
    /// Scaffold tetrahedra per region.
    pub tetrahedra: Vec<usize>,
    /// The region of every scaffold tetrahedron.
    pub tet_region: Vec<usize>,
    /// Wall triangles of solid regions, which grow no layers.
    pub solid_walls: usize,
    /// The wall patches (1-based ids) that lie on solids only, so that no
    /// part of them grows layers.
    pub solid_only: Vec<usize>,
    /// Whether each side of every surface grows wall layers: the side of
    /// a fluid or porous region against a solid does (MD-13); a solid
    /// never does, and between two fluids the wall layers of both run
    /// into the contact as into a wall without layers.
    pub layered: Vec<(bool, bool)>,
    /// Points known to lie just inside a region that touches no other
    /// region, behind its wall, each with the region's number
    /// (`Scaffold::region_points`).
    pub alone: Vec<(Vec3, usize)>,
}

impl Labels {
    /// Whether the two sides of surface `k` move as one in the wall layers
    /// (a contact between two regions that are not solid).
    pub fn moves_as_one(&self, k: usize, cfg: &DomainsConfig) -> bool {
        let (a, b) = self.sides[k];
        cfg.regions[a].kind != Some(ZoneKind::Solid) && cfg.regions[b].kind != Some(ZoneKind::Solid)
    }
}

fn sorted3(mut t: [usize; 3]) -> [usize; 3] {
    t.sort_unstable();
    t
}

fn tet_faces(t: [usize; 4]) -> [[usize; 3]; 4] {
    std::array::from_fn(|o| sorted3(std::array::from_fn(|k| t[(o + 1 + k) % 4])))
}

/// Whether `x` lies in the tetrahedron (its faces included).
fn in_tet(p: [Vec3; 4], x: Vec3) -> bool {
    let vol = |a: Vec3, b: Vec3, c: Vec3, d: Vec3| (b - a).cross(c - a).dot(d - a);
    let whole = vol(p[0], p[1], p[2], p[3]);
    if whole == 0.0 {
        return false;
    }
    let eps = -1e-12 * whole.abs();
    (0..4).all(|i| {
        let mut q = p;
        q[i] = x;
        vol(q[0], q[1], q[2], q[3]) * whole.signum() >= eps
    })
}

/// Flood the scaffold's tetrahedra from each region's point up to the
/// contact surfaces (before the crack): name the region on each side of
/// every surface and take the wall layers off the walls of solid regions.
/// A part of the model without a point, two points in one part, or a
/// surface with the same region on both sides stops the build with the
/// place.
pub fn label(
    scaffold: &mut Scaffold,
    cfg: &DomainsConfig,
    surfaces: &Surfaces,
    taken: &[String],
) -> Result<Labels, EngineError> {
    label_with(scaffold, cfg, surfaces, taken, None)
}

/// [`label`] for the regions of a STEP assembly, which are known from its
/// bodies instead of from points: `known[k]` are the regions in front of
/// surface `k` and behind it. The flood then checks that the scaffold
/// keeps the regions apart.
pub fn label_known(
    scaffold: &mut Scaffold,
    cfg: &DomainsConfig,
    surfaces: &Surfaces,
    taken: &[String],
    known: &[(usize, usize)],
) -> Result<Labels, EngineError> {
    label_with(scaffold, cfg, surfaces, taken, Some(known))
}

fn label_with(
    scaffold: &mut Scaffold,
    cfg: &DomainsConfig,
    surfaces: &Surfaces,
    taken: &[String],
    known: Option<&[(usize, usize)]>,
) -> Result<Labels, EngineError> {
    let p = &scaffold.points;
    let tets = &scaffold.tetrahedra;
    let shell: HashMap<[usize; 3], usize> = scaffold
        .shells
        .iter()
        .enumerate()
        .map(|(i, (t, _))| (sorted3(*t), i))
        .collect();
    // parts: tetrahedra joined through faces that are not on a surface
    let mut parent: Vec<usize> = (0..tets.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut open: HashMap<[usize; 3], usize> = HashMap::with_capacity(tets.len() * 2);
    // the tetrahedra on each surface triangle: [front, back]
    let mut owners = vec![[usize::MAX; 2]; scaffold.shells.len()];
    for (ti, tet) in tets.iter().enumerate() {
        for (o, face) in tet_faces(*tet).into_iter().enumerate() {
            if let Some(&i) = shell.get(&face) {
                let [a, b, c] = scaffold.shells[i].0.map(|v| p[v]);
                let normal = (b - a).cross(c - a);
                let side = usize::from((p[tet[o]] - a).dot(normal) <= 0.0);
                owners[i][side] = ti;
                continue;
            }
            match open.remove(&face) {
                Some(other) => {
                    let (a, b) = (find(&mut parent, other), find(&mut parent, ti));
                    if a != b {
                        parent[a] = b;
                    }
                }
                None => {
                    open.insert(face, ti);
                }
            }
        }
    }
    // the wall triangles left in `open` are owned by one tetrahedron each
    let root: Vec<usize> = (0..tets.len()).map(|t| find(&mut parent, t)).collect();
    let mut part_cells: BTreeMap<usize, usize> = BTreeMap::new();
    for &r in &root {
        *part_cells.entry(r).or_default() += 1;
    }
    let mut part_region: BTreeMap<usize, usize> = BTreeMap::new();
    match known {
        // each region's part: the one whose tetrahedron holds its point
        None => {
            for (ri, r) in cfg.regions.iter().enumerate() {
                let Some(point) = r.point else {
                    return Err(invalid(format!("region {}: point is missing", r.name)));
                };
                let x = Vec3::new(point[0], point[1], point[2]);
                let Some(ti) = tets.iter().position(|t| in_tet(t.map(|v| p[v]), x)) else {
                    return Err(invalid(format!(
                        "region {}: its point {:?} is not inside the model",
                        r.name, point
                    )));
                };
                if let Some(&other) = part_region.get(&root[ti]) {
                    return Err(invalid(format!(
                        "regions {} and {} are not separated: no contact surface closes the part of the model between their points (does every contact reach the walls all round?)",
                        cfg.regions[other].name, r.name
                    )));
                }
                part_region.insert(root[ti], ri);
            }
        }
        // each part's region: the one its surface triangles name
        Some(known) => {
            for (i, (t, k)) in scaffold.shells.iter().enumerate() {
                let Some(&(front, back)) = known.get(*k) else {
                    return Err(failed("a surface triangle of an unknown contact"));
                };
                for (tet, region) in [(owners[i][0], front), (owners[i][1], back)] {
                    if tet == usize::MAX {
                        continue;
                    }
                    match part_region.insert(root[tet], region) {
                        Some(seen) if seen != region => {
                            let c = (p[t[0]] + p[t[1]] + p[t[2]]) * (1.0 / 3.0);
                            return Err(failed(format!(
                                "the volume mesh does not keep {} and {} apart: the surface between two bodies has a hole near ({:.6}, {:.6}, {:.6})",
                                cfg.regions[seen].name, cfg.regions[region].name, c.x, c.y, c.z
                            )));
                        }
                        _ => {}
                    }
                }
            }
        }
    }
    // a region that touches no other region is named by no surface:
    // its part is the one that holds a point known to lie in it
    if known.is_some() {
        for &(x, region) in &scaffold.region_points {
            if part_region.values().any(|&r| r == region) {
                continue;
            }
            let Some(ti) = tets.iter().position(|t| in_tet(t.map(|v| p[v]), x)) else {
                continue;
            };
            if !part_region.contains_key(&root[ti]) {
                part_region.insert(root[ti], region);
            }
        }
    }
    if let Some((&part, &n)) = part_cells
        .iter()
        .find(|(r, _)| !part_region.contains_key(r))
    {
        let at = tets[part].map(|v| p[v]);
        let c = (at[0] + at[1] + at[2] + at[3]) * 0.25;
        return Err(invalid(if known.is_some() {
            format!(
                "a part of the model touches no other body and no closed space ({n} scaffold tetrahedra, one of them at ({:.6}, {:.6}, {:.6}))",
                c.x, c.y, c.z
            )
        } else {
            format!(
                "a part of the model closed off by the contacts has no region ({n} scaffold tetrahedra, one of them at ({:.6}, {:.6}, {:.6})); add a region with a point inside it",
                c.x, c.y, c.z
            )
        }));
    }
    let region_of = |t: usize| part_region[&root[t]];
    let mut tetrahedra = vec![0usize; cfg.regions.len()];
    for t in 0..tets.len() {
        tetrahedra[region_of(t)] += 1;
    }
    if let Some(r) = tetrahedra.iter().position(|&n| n == 0) {
        return Err(failed(format!(
            "region {} has no tetrahedra in the volume mesh",
            cfg.regions[r].name
        )));
    }
    // the regions on the two sides of each surface
    let mut sides: Vec<Option<(usize, usize)>> = vec![None; surfaces.len()];
    for (i, (t, k)) in scaffold.shells.iter().enumerate() {
        let n = surfaces.number.get(*k).copied().unwrap_or(0);
        let [front, back] = owners[i];
        if front == usize::MAX || back == usize::MAX {
            return Err(failed(format!(
                "contact {n}: a triangle of the surface is not inside the model (a tetrahedron on one side only)"
            )));
        }
        let pair = (region_of(front), region_of(back));
        let c = (p[t[0]] + p[t[1]] + p[t[2]]) * (1.0 / 3.0);
        if pair.0 == pair.1 {
            return Err(invalid(format!(
                "contact {n} has region {} on both sides at ({:.6}, {:.6}, {:.6}): the surface does not separate two regions there (it must reach the walls all round)",
                cfg.regions[pair.0].name, c.x, c.y, c.z
            )));
        }
        match sides[*k] {
            None => sides[*k] = Some(pair),
            Some(seen) if seen != pair => {
                return Err(invalid(format!(
                    "contact {n} lies between regions {} and {} and also between {} and {} (at ({:.6}, {:.6}, {:.6})); give each pair of regions its own contact surface",
                    cfg.regions[seen.0].name,
                    cfg.regions[seen.1].name,
                    cfg.regions[pair.0].name,
                    cfg.regions[pair.1].name,
                    c.x,
                    c.y,
                    c.z
                )));
            }
            Some(_) => {}
        }
    }
    let mut out_sides = Vec::with_capacity(surfaces.len());
    for (k, s) in sides.iter().enumerate() {
        let Some(pair) = s else {
            return Err(invalid(format!(
                "contact {} does not cross the model",
                surfaces.number[k]
            )));
        };
        out_sides.push(*pair);
    }
    // the names of the sides; a second surface between the same two
    // regions gets a number
    let mut names: Vec<(String, String)> = Vec::with_capacity(out_sides.len());
    let mut used: Vec<String> = taken.to_vec();
    for &(a, b) in &out_sides {
        let (ra, rb) = (&cfg.regions[a].name, &cfg.regions[b].name);
        let mut pair = (format!("{ra}_to_{rb}"), format!("{rb}_to_{ra}"));
        let mut n = 2;
        while used.contains(&pair.0) || used.contains(&pair.1) {
            pair = (format!("{ra}_to_{rb}_{n}"), format!("{rb}_to_{ra}_{n}"));
            n += 1;
        }
        used.push(pair.0.clone());
        used.push(pair.1.clone());
        names.push(pair);
    }
    // no wall layers in a solid: its wall triangles get the no-layer mark
    let mut solid_walls = 0;
    // per wall patch: (triangles on solids, triangles on other regions)
    let mut share: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    let solid: Vec<bool> = cfg
        .regions
        .iter()
        .map(|r| r.kind == Some(ZoneKind::Solid))
        .collect();
    for (t, tag) in &mut scaffold.boundary {
        if !duct::is_wall(*tag) {
            continue;
        }
        let Some(&owner) = open.get(&sorted3(*t)) else {
            return Err(failed(
                "a wall triangle of the scaffold has no tetrahedron behind it",
            ));
        };
        let count = share.entry(duct::patch_index(*tag)).or_default();
        if solid[region_of(owner)] {
            *tag += duct::SLIP;
            solid_walls += 1;
            count.0 += 1;
        } else {
            count.1 += 1;
        }
    }
    let solid_only = share
        .iter()
        .filter(|&(_, &(on_solid, other))| on_solid > 0 && other == 0)
        .map(|(&id, _)| id)
        .collect();
    let layered = out_sides
        .iter()
        .map(|&(a, b)| (!solid[a] && solid[b], !solid[b] && solid[a]))
        .collect();
    let tet_region = (0..tets.len()).map(region_of).collect();
    Ok(Labels {
        alone: scaffold.region_points.clone(),
        sides: out_sides,
        names,
        tetrahedra,
        tet_region,
        solid_walls,
        solid_only,
        layered,
    })
}

/// Give every cell the zone of its region and write each contact as
/// `cfg.interface` asks. `sides[k]` are the patch ids (1-based) of
/// surface `k`'s two sides: the side its normal points into, and the other.
pub fn split(
    mesh: &mut DuctMesh,
    cfg: &DomainsConfig,
    labels: &Labels,
    sides: &[(usize, usize)],
) -> Result<(Split, Vec<ZoneTag>), EngineError> {
    let n = mesh.cells.len();
    let root = crate::zones::parts(mesh);
    // each part's region from the contact sides its cells own
    let mut part_region: HashMap<usize, usize> = HashMap::new();
    let mut side_faces = vec![[0usize; 2]; sides.len()];
    let mut side_area = vec![[0.0f64; 2]; sides.len()];
    for f in &mesh.boundary {
        for (k, &(front, back)) in sides.iter().enumerate() {
            for (s, (id, region)) in [(front, labels.sides[k].0), (back, labels.sides[k].1)]
                .into_iter()
                .enumerate()
            {
                if f.patch != id {
                    continue;
                }
                side_faces[k][s] += 1;
                side_area[k][s] += crate::zones::ring_area(&f.nodes, &mesh.points);
                match part_region.insert(root[f.owner], region) {
                    Some(seen) if seen != region => {
                        return Err(failed(format!(
                            "a connected part of the mesh has faces of regions {} and {}: the contact {} does not separate them in the finished mesh",
                            cfg.regions[seen].name, cfg.regions[region].name, labels.names[k].0
                        )));
                    }
                    _ => {}
                }
            }
        }
    }
    // a region that touches no other region has no contact side: its
    // part is the one that owns the boundary face nearest to a point
    // known to lie just behind the region's wall
    for &(x, region) in &labels.alone {
        if part_region.values().any(|&r| r == region) {
            continue;
        }
        let near = |f: &duct::BoundaryFace| {
            (f.nodes.iter())
                .map(|&n| (mesh.points[n] - x).length())
                .fold(f64::INFINITY, f64::min)
        };
        let nearest = (mesh.boundary.iter())
            .filter(|f| !part_region.contains_key(&root[f.owner]))
            .min_by(|a, b| near(a).total_cmp(&near(b)));
        if let Some(f) = nearest {
            part_region.insert(root[f.owner], region);
        }
    }
    let mut cell_zone = Vec::with_capacity(n);
    for (c, r) in root.iter().enumerate() {
        let Some(&z) = part_region.get(r) else {
            return Err(failed(format!(
                "cell {c} belongs to a part of the mesh that touches no contact surface, so it has no region"
            )));
        };
        cell_zone.push(z);
    }
    let mut zone_cells = vec![0usize; cfg.regions.len()];
    for &z in &cell_zone {
        zone_cells[z] += 1;
    }
    if let Some(z) = zone_cells.iter().position(|&c| c == 0) {
        return Err(failed(format!(
            "region {} has no cells",
            cfg.regions[z].name
        )));
    }
    let mut contacts = Vec::with_capacity(sides.len());
    for k in 0..sides.len() {
        let (f, a) = (side_faces[k], side_area[k]);
        let mismatch = (a[0] - a[1]).abs() / a[0].max(1e-300);
        if f[0] == 0 || f[0] != f[1] || mismatch > 1e-9 {
            return Err(failed(format!(
                "the two sides of contact {} differ: {} and {} faces, areas {} and {}",
                labels.names[k].0, f[0], f[1], a[0], a[1]
            )));
        }
        let (ra, rb) = labels.sides[k];
        contacts.push(json!({
            "regions": [cfg.regions[ra].name, cfg.regions[rb].name],
            "faces_per_side": f[0],
            "area": a[0],
            "relative_area_difference": mismatch,
            "patches": (cfg.interface == InterfaceMode::Patches)
                .then(|| json!([labels.names[k].0, labels.names[k].1])),
        }));
    }
    let mut welded_points = 0;
    if cfg.interface == InterfaceMode::Internal {
        let (map, merged) = crate::zones::weld_map(mesh, sides)?;
        welded_points = merged;
        crate::zones::apply_weld(mesh, &map, sides)?;
    }
    // the regions in groups that hang together through contacts; two
    // groups touch nowhere
    let mut first: Vec<usize> = (0..cfg.regions.len()).collect();
    for &(a, b) in &labels.sides {
        let (x, y) = (first[a], first[b]);
        if x != y {
            for g in &mut first {
                if *g == x.max(y) {
                    *g = x.min(y);
                }
            }
        }
    }
    let mut groups: Vec<Vec<&str>> = Vec::new();
    for (r, &g) in first.iter().enumerate() {
        if g == r {
            groups.push(
                (0..cfg.regions.len())
                    .filter(|&i| first[i] == g)
                    .map(|i| cfg.regions[i].name.as_str())
                    .collect(),
            );
        }
    }
    let report = json!({
        // the volumes are in the evidence (as the solver measures the cells)
        "groups": groups,
        "regions": cfg.regions.iter().enumerate().map(|(i, r)| json!({
            "name": r.name,
            "kind": r.kind,
            "material": r.material,
            "cells": zone_cells[i],
            "scaffold_tetrahedra": labels.tetrahedra[i],
        })).collect::<Vec<_>>(),
        "contacts": contacts,
        "interface": cfg.interface,
        "welded_points": welded_points,
        "solid_wall_triangles_without_layers": labels.solid_walls,
    });
    Ok((
        Split {
            cell_zone,
            zones: cfg.regions.iter().map(|r| r.name.clone()).collect(),
            report,
        },
        cfg.tags(),
    ))
}

/// MD-14 on the hand-off mesh: the interior faces between two zones are
/// exactly the contacts the flood found, with their areas. `found` are the
/// hand-off's contacts (zone names, faces, area).
pub fn check_contacts(
    cfg: &DomainsConfig,
    labels: &Labels,
    report: &Value,
    found: &[(String, String, usize, f64)],
) -> Result<(), EngineError> {
    if cfg.interface != InterfaceMode::Internal {
        if let Some((a, b, n, _)) = found.first() {
            return Err(failed(format!(
                "{n} interior faces join the zones {a} and {b}, but the contacts are written as patches"
            )));
        }
        return Ok(());
    }
    let mut expected: BTreeMap<(usize, usize), f64> = BTreeMap::new();
    for (k, &(a, b)) in labels.sides.iter().enumerate() {
        *expected.entry((a.min(b), a.max(b))).or_default() +=
            report["contacts"][k]["area"].as_f64().unwrap_or(0.0);
    }
    let index = |n: &str| cfg.regions.iter().position(|r| r.name == n);
    let mut seen = 0;
    for (a, b, faces, area) in found {
        let (Some(ia), Some(ib)) = (index(a), index(b)) else {
            return Err(failed(format!("unknown zones {a} and {b} in the mesh")));
        };
        let Some(&want) = expected.get(&(ia.min(ib), ia.max(ib))) else {
            return Err(failed(format!(
                "{faces} interior faces join the zones {a} and {b}, which have no contact surface between them"
            )));
        };
        // the hand-off joins the pieces between two cells into one face,
        // whose area on a curved contact is a little below the pieces' sum
        if *area > want * (1.0 + 1e-9) || *area < CURVED_AREA_SHARE * want {
            return Err(failed(format!(
                "the faces between the zones {a} and {b} have the area {area}, the contact surface {want}"
            )));
        }
        seen += 1;
    }
    if seen != expected.len() {
        return Err(failed(
            "a contact surface is missing between the zones of the finished mesh",
        ));
    }
    Ok(())
}
