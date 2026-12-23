//! STEP B-rep input (section 4b of the requirements: STP-01 to STP-04,
//! STP-07 to STP-09): bodies, their faces on exact surfaces and their edges
//! on exact curves, in metres.
//!
//! Parsing and the B-rep structure come from the `step-io` crate (MIT OR
//! Apache-2.0, pinned, OPEN-13 / STP-10), used through its public API only;
//! this module is the project-owned B-rep interface around it, so the
//! reader can be replaced. Surfaces are kept in their exact form
//! ([`CadSurface`]): planes, cylinders, cones, spheres and tori with their
//! frames, every other kind as the rational B-spline `step-io` converts it
//! to; edges are the exact rational B-splines of their bounded curves.
//!
//! The product structure is flattened: each part's solids and surface
//! models are placed by the composed placements of the occurrences above
//! it (STP-03), so a part used twice gives two bodies. A file that places
//! its parts by mapped items instead (`MAPPED_ITEM`) is followed too. A
//! solid's cavities are shells of it, their faces turned to point out of
//! the material. Names in the file are data (AG-20). Faces and edges are
//! numbered in reading order; the numbers are stable for one file.
//!
//! The parser is not ours: what makes it stop with a panic is turned into
//! an error like any other unreadable file (STP-08).

use std::collections::{BTreeMap, HashMap, HashSet};

pub use crate::Vec3;
use step_io::model as m;
use step_io::scene::{
    Face, MappedInstance, ProductDef, Rgb, Scene, Shell, Solid, SurfaceKind, SurfaceModel,
};

use crate::cad::{CadSurface, Frame, NurbsCurve, NurbsSurface, Placement};
use crate::trimmed::TrimmedFace;

/// Largest STEP file read (bytes), checked before parsing (STP-08).
pub const MAX_STEP_BYTES: usize = 1 << 30;

/// Deepest assembly nesting followed (STP-08: no reference cycles).
const MAX_DEPTH: usize = 64;
/// Most parts placed: an assembly that uses each part twice on every level
/// has more than any memory holds after a few dozen levels (STP-08).
const MAX_PLACED: usize = 100_000;

/// Whether `bytes` begin like a STEP file (ISO 10303-21): blanks and a byte
/// order mark may stand before it.
pub fn is_step(bytes: &[u8]) -> bool {
    start_of(bytes).starts_with(b"ISO-10303-21")
}

/// `bytes` without what may stand before a STEP file's first word.
fn start_of(bytes: &[u8]) -> &[u8] {
    let bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes);
    let start = bytes
        .iter()
        .position(|b| !b.is_ascii_whitespace())
        .unwrap_or(bytes.len());
    &bytes[start..]
}

/// A B-rep read from a STEP file, in metres.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StepBrep {
    /// The file's length unit and its factor to metres (STP-02).
    pub unit: String,
    pub to_metre: f64,
    /// The modelling uncertainty of the file, in metres, if it gives one.
    pub precision: Option<f64>,
    /// `originating_system` of the header (STP-09).
    pub system: String,
    pub bodies: Vec<StepBody>,
    pub faces: Vec<StepFace>,
    pub edges: Vec<StepEdge>,
    /// Faces skipped and why (surface kinds without an exact form here),
    /// and the reader's warnings; never silent (STP-01).
    pub skipped: Vec<String>,
    /// What else the file holds that is not used here, and what the parser
    /// repaired: no geometry is missing because of it.
    pub notes: Vec<String>,
}

/// A solid (closed shell) or a surface model (open shells) of the file.
#[derive(Clone, Debug, PartialEq)]
pub struct StepBody {
    /// The body's name, unique in the model (made unique with `[k]`).
    pub name: String,
    /// The name of the part (product) it belongs to.
    pub part: String,
    /// A manifold solid (true) or a surface model (false).
    pub solid: bool,
    pub faces: Vec<usize>,
    /// The faces shell by shell. A solid has its outer shell first, then
    /// one for each cavity inside it.
    pub shells: Vec<Vec<usize>>,
    /// The colour the file gives the body (red, green, blue, 0 to 1).
    pub color: Option<[f64; 3]>,
    /// The material the file names for its part.
    pub material: Option<String>,
    /// Whether the file hides the body.
    pub hidden: bool,
}

/// One face of a body.
#[derive(Clone, Debug, PartialEq)]
pub struct StepFace {
    /// The face's name in the file (often empty).
    pub name: String,
    pub body: usize,
    /// The exact surface, placed and in metres.
    pub surface: CadSurface,
    /// Whether the face's outward normal is the surface's normal.
    pub same_sense: bool,
    /// The edges of its boundary loops.
    pub edges: Vec<usize>,
    /// Its boundary loops as the face runs them: each edge with `true`
    /// where the loop runs it from its start to its end (the oriented
    /// edge's flag, reversed for a reversed bound). Seen from the side the
    /// face's outward normal points to, the face lies left of its loops.
    pub loops: Vec<Vec<(usize, bool)>>,
    /// The colour the file gives this face alone.
    pub color: Option<[f64; 3]>,
}

/// One edge: an exact curve between two vertices, and the faces it bounds.
#[derive(Clone, Debug, PartialEq)]
pub struct StepEdge {
    pub curve: NurbsCurve,
    pub ends: [Vec3; 2],
    pub faces: Vec<usize>,
}

impl StepBrep {
    /// Face counts by surface kind.
    pub fn kinds(&self) -> BTreeMap<&'static str, usize> {
        let mut out = BTreeMap::new();
        for f in &self.faces {
            *out.entry(f.surface.kind()).or_insert(0) += 1;
        }
        out
    }

    /// A face with its loops in the parameter plane, and why the loops
    /// could not be used, when they could not.
    pub fn trimmed(&self, face: &StepFace) -> (TrimmedFace, Option<String>) {
        let loops: Vec<Vec<(&NurbsCurve, bool)>> = face
            .loops
            .iter()
            .map(|l| {
                l.iter()
                    .map(|&(e, fw)| (&self.edges[e].curve, fw))
                    .collect()
            })
            .collect();
        TrimmedFace::new(face.surface.clone(), face.same_sense, &loops)
    }

    /// The body named `name`.
    pub fn body(&self, name: &str) -> Option<usize> {
        self.bodies.iter().position(|b| b.name == name)
    }
}

fn v3(a: &[f64]) -> Option<Vec3> {
    match a {
        [x, y, z] => Some(Vec3::new(*x, *y, *z)),
        [x, y] => Some(Vec3::new(*x, *y, 0.0)),
        _ => None,
    }
}

/// What the file says about a body besides its faces.
#[derive(Default)]
struct Looks {
    color: Option<[f64; 3]>,
    hidden: bool,
}

fn rgb(c: Option<Rgb>) -> Option<[f64; 3]> {
    c.map(|c| [c.red, c.green, c.blue])
}

/// The part a body belongs to.
struct Part {
    name: String,
    material: Option<String>,
}

struct Reader<'m> {
    model: &'m step_io::StepModel,
    /// The materials by the product definition they are given to.
    materials: HashMap<m::EntityKey, String>,
    /// Solids and surface models placed by mapped items only: not read
    /// where their part stands.
    mapped: HashSet<m::EntityKey>,
    out: StepBrep,
    /// (instance, edge entity) -> edge index
    edges: HashMap<(usize, m::EntityKey), usize>,
    instance: usize,
    /// How many parts were placed.
    placed: usize,
    /// The names given to bodies, each with the number to try next where
    /// another body wants it.
    names: HashMap<String, usize>,
}

impl<'m> Reader<'m> {
    fn point(&self, r: &m::CartesianPointRef) -> Option<Vec3> {
        match r {
            m::CartesianPointRef::CartesianPoint(id) => v3(&self.model[*id].coordinates),
            _ => None,
        }
    }

    fn direction(&self, r: &m::DirectionRef) -> Option<Vec3> {
        match r {
            m::DirectionRef::Direction(id) => v3(&self.model[*id].direction_ratios),
            _ => None,
        }
    }

    fn frame(&self, r: &m::Axis2Placement3dRef) -> Option<Frame> {
        let m::Axis2Placement3dRef::Axis2Placement3d(id) = r else {
            return None;
        };
        let a = &self.model[*id];
        let origin = self.point(&a.location)?;
        let axis = match &a.axis {
            Some(d) => self.direction(d)?,
            None => Vec3::new(0.0, 0.0, 1.0),
        };
        let reference = match &a.ref_direction {
            Some(d) => self.direction(d)?,
            None => Vec3::new(1.0, 0.0, 0.0),
        };
        Frame::from_axes(origin, axis, reference)
    }

    /// The exact surface of a face in the part's coordinates.
    fn surface(&self, face: &Face<'m>) -> Option<CadSurface> {
        let s = face.surface();
        let analytic = match s.kind() {
            SurfaceKind::Plane(p) => Some(CadSurface::Plane {
                frame: self.frame(&p.position)?,
            }),
            SurfaceKind::Cylindrical(c) => Some(CadSurface::Cylinder {
                frame: self.frame(&c.position)?,
                radius: c.radius,
            }),
            SurfaceKind::Conical(c) => Some(CadSurface::Cone {
                frame: self.frame(&c.position)?,
                radius: c.radius,
                semi_angle: c.semi_angle,
            }),
            SurfaceKind::Spherical(c) => Some(CadSurface::Sphere {
                frame: self.frame(&c.position)?,
                radius: c.radius,
            }),
            SurfaceKind::Toroidal(c) => Some(CadSurface::Torus {
                frame: self.frame(&c.position)?,
                major: c.major_radius,
                minor: c.minor_radius,
            }),
            _ => None,
        };
        if analytic.is_some() {
            return analytic;
        }
        let n = s.to_nurbs().or_else(|| face.to_nurbs())?;
        let (cu, cv) = (n.control_points.len(), n.control_points.first()?.len());
        let mut points = Vec::with_capacity(cu * cv);
        let mut weights = Vec::with_capacity(cu * cv);
        for (row, wrow) in n.control_points.iter().zip(&n.weights) {
            if row.len() != cv || wrow.len() != cv {
                return None;
            }
            for (p, w) in row.iter().zip(wrow) {
                points.push(v3(p)?);
                weights.push(*w);
            }
        }
        NurbsSurface::new(
            n.degree_u, n.degree_v, cu, cv, points, weights, n.knots_u, n.knots_v,
        )
        .map(|s| CadSurface::Nurbs(Box::new(s)))
    }

    /// The faces of one shell of a body. `reversed`: the body uses the shell
    /// turned inside out, as most writers do for a cavity.
    fn add_shell(&mut self, shell: &Shell<'m>, reversed: bool, body: usize, place: &Placement) {
        let first = self.out.faces.len();
        self.add_faces(shell.faces(), body, place);
        if reversed {
            for f in &mut self.out.faces[first..] {
                f.same_sense = !f.same_sense;
                for l in &mut f.loops {
                    l.reverse();
                    for e in l.iter_mut() {
                        e.1 = !e.1;
                    }
                }
            }
        }
        let faces = (first..self.out.faces.len()).collect();
        self.out.bodies[body].shells.push(faces);
    }

    fn add_faces(&mut self, faces: impl Iterator<Item = Face<'m>>, body: usize, place: &Placement) {
        for face in faces {
            let Some(surface) = self.surface(&face) else {
                let kind = match face.surface().kind() {
                    SurfaceKind::Other(k) => k.to_string(),
                    other => format!("{other:?}")
                        .split('(')
                        .next()
                        .unwrap_or("?")
                        .to_string(),
                };
                self.out.skipped.push(format!(
                    "a face of body {} on a surface without an exact form here ({kind})",
                    self.out.bodies[body].name
                ));
                continue;
            };
            let f = self.out.faces.len();
            let mut edges = Vec::new();
            let mut loops = Vec::new();
            for bound in face.bounds() {
                let flip = !matches!(bound.orientation(), step_io::Orientation::Forward);
                let mut run = Vec::new();
                for (edge, sense) in bound.oriented_edges() {
                    let key = (self.instance, edge.key());
                    let e = match self.edges.get(&key) {
                        Some(&e) => e,
                        None => {
                            let Some(c) = edge.to_nurbs() else {
                                self.out.skipped.push(format!(
                                    "an edge of body {} without an exact curve",
                                    self.out.bodies[body].name
                                ));
                                continue;
                            };
                            let pts: Option<Vec<Vec3>> =
                                c.control_points.iter().map(|p| v3(p)).collect();
                            let Some(curve) = pts
                                .and_then(|pts| NurbsCurve::new(c.degree, pts, c.weights, c.knots))
                            else {
                                self.out.skipped.push(format!(
                                    "an edge of body {} with an invalid B-spline",
                                    self.out.bodies[body].name
                                ));
                                continue;
                            };
                            let curve = curve.placed(place);
                            let (a, b) = curve.domain();
                            let ends = [curve.point(a), curve.point(b)];
                            self.out.edges.push(StepEdge {
                                curve,
                                ends,
                                faces: Vec::new(),
                            });
                            let e = self.out.edges.len() - 1;
                            self.edges.insert(key, e);
                            e
                        }
                    };
                    if !self.out.edges[e].faces.contains(&f) {
                        self.out.edges[e].faces.push(f);
                    }
                    if !edges.contains(&e) {
                        edges.push(e);
                    }
                    run.push((e, matches!(sense, step_io::Orientation::Forward) != flip));
                }
                if flip {
                    run.reverse();
                }
                if !run.is_empty() {
                    loops.push(run);
                }
            }
            self.out.faces.push(StepFace {
                name: face.name().to_string(),
                body,
                surface: surface.placed(place),
                same_sense: matches!(face.orientation(), step_io::Orientation::Forward),
                edges,
                loops,
                color: rgb(face.color()),
            });
            self.out.bodies[body].faces.push(f);
        }
    }

    fn new_body(&mut self, name: &str, part: &Part, solid: bool, looks: Looks) -> usize {
        let base = if name.trim().is_empty() {
            if part.name.trim().is_empty() {
                "body".to_string()
            } else {
                part.name.trim().to_string()
            }
        } else {
            name.trim().to_string()
        };
        let mut unique = base.clone();
        if self.names.contains_key(&unique) {
            let mut k = self.names[&unique];
            while self.names.contains_key(&unique) {
                unique = format!("{base}[{k}]");
                k += 1;
            }
            self.names.insert(base, k);
        }
        self.names.insert(unique.clone(), 1);
        self.out.bodies.push(StepBody {
            name: unique,
            part: part.name.clone(),
            solid,
            faces: Vec::new(),
            shells: Vec::new(),
            color: looks.color,
            material: part.material.clone(),
            hidden: looks.hidden,
        });
        self.instance += 1;
        self.out.bodies.len() - 1
    }

    /// The solids and surface models of a part, each a body. Those placed
    /// by mapped items are read only from there (`stamped`).
    fn add_geometry(
        &mut self,
        solids: impl Iterator<Item = Solid<'m>>,
        models: impl Iterator<Item = SurfaceModel<'m>>,
        part: &Part,
        place: &Placement,
        stamped: bool,
    ) {
        for solid in solids {
            if !stamped && self.mapped.contains(&solid.key()) {
                continue;
            }
            let looks = Looks {
                color: rgb(solid.color()),
                hidden: !solid.is_visible(),
            };
            let b = self.new_body(solid.name(), part, true, looks);
            let turned = |o| !matches!(o, step_io::Orientation::Forward);
            match solid.outer() {
                Some((shell, o)) => self.add_shell(&shell, turned(o), b, place),
                None => self.out.skipped.push(format!(
                    "the outer shell of body {}",
                    self.out.bodies[b].name
                )),
            }
            for (shell, o) in solid.voids() {
                self.add_shell(&shell, turned(o), b, place);
            }
        }
        for model in models {
            if !stamped && self.mapped.contains(&model.key()) {
                continue;
            }
            let looks = Looks {
                color: rgb(model.color()),
                hidden: !model.is_visible(),
            };
            let b = self.new_body(model.name(), part, false, looks);
            for (shell, o) in model.shells() {
                let turned = !matches!(o, step_io::Orientation::Forward);
                self.add_shell(&shell, turned, b, place);
            }
        }
    }

    /// A mapped item: the geometry it stamps, placed, and the mapped items
    /// inside that.
    fn stamp(&mut self, item: MappedInstance<'m>, place: Placement, depth: usize) {
        if !self.room() {
            return;
        }
        if depth > MAX_DEPTH {
            self.out
                .skipped
                .push(format!("parts mapped deeper than {MAX_DEPTH} levels"));
            return;
        }
        let Some(local) = item.transform().and_then(|t| t.matrix()) else {
            self.out.skipped.push(format!(
                "a mapped part {} without a placement",
                item.name().trim()
            ));
            return;
        };
        let place = place.after(&placement_of(&local));
        let part = Part {
            name: item.name().to_string(),
            material: None,
        };
        self.add_geometry(item.solids(), item.surface_models(), &part, &place, true);
        for child in item.mapped_children() {
            self.stamp(child, place, depth + 1);
        }
    }

    /// Whether one more part may be placed; says once when not.
    fn room(&mut self) -> bool {
        self.placed += 1;
        if self.placed == MAX_PLACED + 1 {
            self.out.skipped.push(format!(
                "the assembly places more than {MAX_PLACED} parts: the rest is left out"
            ));
        }
        self.placed <= MAX_PLACED
    }

    fn walk(&mut self, def: ProductDef<'m>, place: Placement, depth: usize) {
        if !self.room() {
            return;
        }
        if depth > MAX_DEPTH {
            self.out
                .skipped
                .push(format!("assembly deeper than {MAX_DEPTH} levels"));
            return;
        }
        let part = Part {
            name: def
                .product()
                .map_or(String::new(), |p| p.name().to_string()),
            material: self.materials.get(&def.key()).cloned(),
        };
        self.add_geometry(def.solids(), def.surface_models(), &part, &place, false);
        for occ in def.occurrences() {
            let Some(child) = occ.definition() else {
                continue;
            };
            let local = match occ.transform().and_then(|t| t.matrix()) {
                Some(mx) => placement_of(&mx),
                None => Placement::IDENTITY,
            };
            // the child's geometry, placed in this definition, then here
            let inner = Placement {
                scale: 1.0,
                ..local
            };
            let composed = place.after(&inner);
            self.walk(child, composed, depth + 1);
        }
    }
}

fn placement_of(mx: &[[f64; 4]; 4]) -> Placement {
    Placement {
        rotation: [
            Vec3::new(mx[0][0], mx[0][1], mx[0][2]),
            Vec3::new(mx[1][0], mx[1][1], mx[1][2]),
            Vec3::new(mx[2][0], mx[2][1], mx[2][2]),
        ],
        translation: Vec3::new(mx[0][3], mx[1][3], mx[2][3]),
        scale: 1.0,
    }
}

/// The materials of a file by the product definition they are given to: the
/// text of the property a product calls `material property` (the CAx
/// Implementor Forum's recommended practice, written by most systems).
fn materials_of(model: &step_io::StepModel) -> HashMap<m::EntityKey, String> {
    let mut out = HashMap::new();
    for (_, link) in model.all::<m::PropertyDefinitionRepresentation>() {
        let m::RepresentedDefinitionRef::PropertyDefinition(property) = link.definition else {
            continue;
        };
        let property = &model[property];
        if !model
            .text(property.name)
            .to_ascii_lowercase()
            .contains("material")
        {
            continue;
        }
        let owner = match property.definition {
            m::CharacterizedDefinitionRef::ProductDefinition(i) => {
                m::EntityKey::ProductDefinition(i)
            }
            m::CharacterizedDefinitionRef::ProductDefinitionWithAssociatedDocuments(i) => {
                m::EntityKey::ProductDefinitionWithAssociatedDocuments(i)
            }
            _ => continue,
        };
        let items = match link.used_representation {
            m::RepresentationRef::Representation(i) => &model[i].items,
            m::RepresentationRef::ShapeRepresentation(i) => &model[i].items,
            _ => continue,
        };
        // the name of the item or, where that is only its kind, its text
        let name = items.iter().find_map(|i| {
            let m::RepresentationItemRef::DescriptiveRepresentationItem(i) = i else {
                return None;
            };
            let item = &model[*i];
            let (name, text) = (model.text(item.name).trim(), model.text(item.description));
            let kind = name.is_empty() || name.to_ascii_lowercase().contains("material");
            let word = if kind { text.trim() } else { name };
            (!word.is_empty()).then(|| word.to_string())
        });
        if let Some(name) = name {
            out.entry(owner).or_insert(name);
        }
    }
    out
}

/// The mapped items a file places parts with: those among the items of a
/// shape (not those of drawing views), without the ones inside another.
fn placing_items<'m>(
    model: &'m step_io::StepModel,
    scene: &'m Scene<'m>,
) -> Vec<MappedInstance<'m>> {
    let mut keys: HashSet<m::EntityKey> = HashSet::new();
    let mut take = |items: &[m::RepresentationItemRef]| {
        for i in items {
            if let m::RepresentationItemRef::MappedItem(i) = i {
                keys.insert(m::EntityKey::MappedItem(*i));
            }
        }
    };
    for (_, r) in model.all::<m::ShapeRepresentation>() {
        take(&r.items);
    }
    for (_, r) in model.all::<m::AdvancedBrepShapeRepresentation>() {
        take(&r.items);
    }
    for (_, r) in model.all::<m::ManifoldSurfaceShapeRepresentation>() {
        take(&r.items);
    }
    if keys.is_empty() {
        return Vec::new();
    }
    let all: Vec<MappedInstance<'m>> = scene
        .all_mapped_instances()
        .filter(|i| keys.contains(&i.key()))
        .collect();
    let inner: HashSet<m::EntityKey> = all
        .iter()
        .flat_map(|i| i.mapped_children())
        .map(|c| c.key())
        .collect();
    all.into_iter()
        .filter(|i| !inner.contains(&i.key()))
        .collect()
}

/// The solids and surface models the mapped items `items` stamp, with those
/// of the mapped items inside them.
fn stamped_by(items: &[MappedInstance<'_>]) -> HashSet<m::EntityKey> {
    let mut out = HashSet::new();
    let mut stack: Vec<(MappedInstance<'_>, usize)> = items.iter().map(|&i| (i, 0)).collect();
    while let Some((i, depth)) = stack.pop() {
        out.extend(i.solids().map(|s| s.key()));
        out.extend(i.surface_models().map(|s| s.key()));
        if depth < MAX_DEPTH {
            stack.extend(i.mapped_children().map(|c| (c, depth + 1)));
        }
    }
    out
}

/// Whether one of `keys` belongs to a part an occurrence places.
fn placed_by_occurrence(roots: &[ProductDef<'_>], keys: &HashSet<m::EntityKey>) -> bool {
    let mut seen = HashSet::new();
    let mut stack: Vec<(ProductDef<'_>, bool)> = roots.iter().map(|&d| (d, false)).collect();
    while let Some((def, placed)) = stack.pop() {
        if !seen.insert((def.key(), placed)) {
            continue;
        }
        if placed
            && (def.solids().any(|s| keys.contains(&s.key()))
                || def.surface_models().any(|s| keys.contains(&s.key())))
        {
            return true;
        }
        for occ in def.occurrences() {
            if let Some(child) = occ.definition() {
                stack.push((child, placed || occ.transform().is_some()));
            }
        }
    }
    false
}

/// Read a STEP file's bodies, faces and edges, converted to metres.
pub fn read_step(bytes: &[u8]) -> Result<StepBrep, String> {
    if bytes.len() > MAX_STEP_BYTES {
        return Err(format!(
            "the STEP file has {} bytes, more than the {MAX_STEP_BYTES} read",
            bytes.len()
        ));
    }
    if !is_step(bytes) {
        return Err(
            "this is not a STEP file: it does not begin with ISO-10303-21 (ISO 10303-21)".into(),
        );
    }
    let bytes = start_of(bytes);
    let end = b"END-ISO-10303-21";
    if !bytes.windows(end.len()).rev().any(|w| w == end) {
        return Err(
            "the STEP file is cut off: it does not end with END-ISO-10303-21, so a part of the \
             model may be missing. Copy or export it again"
                .into(),
        );
    }
    // the closure owns nothing that outlives a panic in the parser
    std::panic::catch_unwind(|| read(bytes)).unwrap_or_else(|_| {
        Err(
            "the STEP file could not be read: the parser stopped at a part of it that is \
             damaged or not standard"
                .into(),
        )
    })
}

fn read(bytes: &[u8]) -> Result<StepBrep, String> {
    let (model, report) =
        step_io::read(bytes).map_err(|e| format!("the STEP file could not be read: {e}"))?;
    let scene = model.scene();
    let units = scene.units();
    let (unit, factor) = match &units.length {
        Some(u) if u.to_si.is_finite() && u.to_si > 0.0 => (u.name.clone(), u.to_si),
        _ => {
            return Err("the STEP file has no length unit that could be read".into());
        }
    };
    let mut r = Reader {
        model: &model,
        materials: materials_of(&model),
        mapped: HashSet::new(),
        out: StepBrep {
            unit,
            to_metre: factor,
            precision: units.precision.map(|p| p * factor),
            system: model.header().originating_system.clone(),
            ..StepBrep::default()
        },
        edges: HashMap::new(),
        instance: 0,
        placed: 0,
        names: HashMap::new(),
    };
    let to_si = Placement {
        scale: factor,
        ..Placement::IDENTITY
    };
    let roots: Vec<ProductDef<'_>> = scene.root_definitions().collect();
    // parts placed by mapped items, unless the product structure places the
    // same parts itself
    let mut placing = placing_items(&model, &scene);
    let stamped = stamped_by(&placing);
    if stamped.is_empty() || placed_by_occurrence(&roots, &stamped) {
        if !stamped.is_empty() {
            r.out.notes.push(format!(
                "{} mapped parts are not used: the assembly structure places the same parts",
                placing.len()
            ));
        }
        placing.clear();
    } else {
        r.mapped = stamped;
    }
    if roots.is_empty() {
        // a file without product structure: its solids as they are
        let none = Part {
            name: String::new(),
            material: None,
        };
        r.add_geometry(
            scene.all_solids(),
            scene.all_surface_models(),
            &none,
            &to_si,
            false,
        );
    }
    for root in roots {
        r.walk(root, to_si, 0);
    }
    for item in placing {
        r.stamp(item, to_si, 0);
    }
    for w in scene.warnings() {
        r.out.skipped.push(format!("reader: {w:?}"));
    }
    if !report.dropped.is_empty() {
        r.out.notes.push(format!(
            "{} of the {} entries of the file are of kinds that are not used",
            report.dropped.len(),
            report.entities_read
        ));
    }
    for w in report.parse_warnings.iter().take(5) {
        r.out.notes.push(format!("repaired while reading: {w}"));
    }
    if report.parse_warnings.len() > 5 {
        r.out.notes.push(format!(
            "and {} more repairs",
            report.parse_warnings.len() - 5
        ));
    }
    if r.out.faces.is_empty() {
        return Err("the STEP file has no faces on surfaces that can be read here".into());
    }
    Ok(r.out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> Vec<u8> {
        let root = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/heat-exchanger/"
        );
        std::fs::read(format!("{root}{name}")).unwrap()
    }

    /// Invariant (STP-01 to STP-04): the heat exchanger reads as its README
    /// lists it: unit millimetre (factor 1e-3), 13 solids with their unique
    /// names in three parts, 117 faces (41 planes, 64 cylinders, 4 cones,
    /// 4 tori, 4 B-spline surfaces as the file has them),
    /// every edge between at most two faces of one body and on its curve at
    /// both ends; tube_center's cylinder faces have the tube's radius in
    /// metres; the closed file adds the four named cap faces as surface
    /// bodies with their planes. Ignoring the unit, the assembly placement
    /// or the surface models breaks one of these.
    #[test]
    fn the_heat_exchanger_reads_as_listed() {
        let b = read_step(&fixture("SHELL_TUBE_HX.step")).unwrap();
        assert!(
            (b.to_metre - 1e-3).abs() < 1e-15,
            "{} {}",
            b.unit,
            b.to_metre
        );
        assert_eq!(
            b.bodies.len(),
            13,
            "{:?}",
            b.bodies.iter().map(|x| &x.name).collect::<Vec<_>>()
        );
        for name in ["tube_center", "housing", "baffle_2", "tube_sheet_outlet"] {
            assert!(b.body(name).is_some(), "{name}");
        }
        assert_eq!(b.faces.len(), 117, "{:?} {:?}", b.kinds(), b.skipped);
        let kinds = b.kinds();
        let expect: BTreeMap<&str, usize> = [
            ("plane", 41),
            ("cylinder", 64),
            ("cone", 4),
            ("torus", 4),
            ("bspline", 4),
        ]
        .into();
        assert_eq!(kinds, expect);
        for e in &b.edges {
            assert!(!e.faces.is_empty() && e.faces.len() <= 2);
            let body = b.faces[e.faces[0]].body;
            assert!(e.faces.iter().all(|&f| b.faces[f].body == body));
            for p in e.ends {
                assert!((e.curve.closest(p).point - p).length() < 1e-12);
            }
        }
        // every edge lies on the faces it bounds (its ends and 7 points
        // between), within the file's uncertainty (0.01 mm)
        let precision = b.precision.unwrap();
        assert!((precision - 1e-5).abs() < 1e-12, "{precision}");
        let mut worst: (f64, &str) = (0.0, "");
        for e in &b.edges {
            let (u0, u1) = e.curve.domain();
            let mut along = e.ends.to_vec();
            along.extend((1..8).map(|k| e.curve.point(u0 + (u1 - u0) * k as f64 / 8.0)));
            for &f in &e.faces {
                for &p in &along {
                    let (q, _) = b.faces[f].surface.closest(p).unwrap();
                    let d = (q - p).length();
                    if d > worst.0 {
                        worst = (d, b.faces[f].surface.kind());
                    }
                    assert!(d < precision, "edge end {d:e} off face {f}");
                }
            }
        }
        eprintln!(
            "worst edge point off its face: {:e} m on a {}",
            worst.0, worst.1
        );
        let tube = b.body("tube_center").unwrap();
        let radii: Vec<f64> = b.bodies[tube]
            .faces
            .iter()
            .filter_map(|&f| match b.faces[f].surface {
                CadSurface::Cylinder { radius, .. } => Some(radius),
                _ => None,
            })
            .collect();
        assert!(
            !radii.is_empty() && radii.iter().all(|r| *r > 1e-3 && *r < 0.05),
            "{radii:?}"
        );
        let closed = read_step(&fixture("SHELL_TUBE_HX_closed_fluid_domains.step")).unwrap();
        assert_eq!(closed.bodies.len(), 17);
        let caps: Vec<&StepBody> = closed.bodies.iter().filter(|x| !x.solid).collect();
        assert_eq!(caps.len(), 4);
        let inlet = closed.body("water_inlet").unwrap();
        let f = closed.bodies[inlet].faces[0];
        let CadSurface::Plane { frame } = closed.faces[f].surface else {
            panic!("water_inlet is not planar");
        };
        assert!((frame.local(Vec3::new(0.0, -0.030, 0.100)).z).abs() < 1e-12);
    }
}
