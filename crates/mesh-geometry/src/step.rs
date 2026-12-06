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
//! it (STP-03), so a part used twice gives two bodies. Names in the file
//! are data (AG-20). Faces and edges are numbered in reading order; the
//! numbers are stable for one file.

use std::collections::{BTreeMap, HashMap};

use mesh_core::geometry::Vec3;
use step_io::model as m;
use step_io::scene::{Face, ProductDef, SurfaceKind};

use crate::cad::{CadSurface, Frame, NurbsCurve, NurbsSurface, Placement};

/// Largest STEP file read (bytes), checked before parsing (STP-08).
pub const MAX_STEP_BYTES: usize = 1 << 30;

/// Deepest assembly nesting followed (STP-08: no reference cycles).
const MAX_DEPTH: usize = 64;

/// A B-rep read from a STEP file, in metres.
#[derive(Clone, Debug, Default)]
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

struct Reader<'m> {
    model: &'m step_io::StepModel,
    out: StepBrep,
    /// (instance, edge entity) -> edge index
    edges: HashMap<(usize, m::EntityKey), usize>,
    instance: usize,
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
            });
            self.out.bodies[body].faces.push(f);
        }
    }

    fn new_body(&mut self, name: &str, part: &str, solid: bool) -> usize {
        let base = if name.trim().is_empty() {
            if part.trim().is_empty() {
                "body".to_string()
            } else {
                part.trim().to_string()
            }
        } else {
            name.trim().to_string()
        };
        let mut unique = base.clone();
        let mut k = 1;
        while self.out.bodies.iter().any(|b| b.name == unique) {
            unique = format!("{base}[{k}]");
            k += 1;
        }
        self.out.bodies.push(StepBody {
            name: unique,
            part: part.to_string(),
            solid,
            faces: Vec::new(),
        });
        self.instance += 1;
        self.out.bodies.len() - 1
    }

    fn walk(&mut self, def: ProductDef<'m>, place: Placement, depth: usize) {
        if depth > MAX_DEPTH {
            self.out
                .skipped
                .push(format!("assembly deeper than {MAX_DEPTH} levels"));
            return;
        }
        let part = def
            .product()
            .map_or(String::new(), |p| p.name().to_string());
        for solid in def.solids() {
            let b = self.new_body(solid.name(), &part, true);
            self.add_faces(solid.faces(), b, &place);
        }
        for model in def.surface_models() {
            let b = self.new_body(model.name(), &part, false);
            self.add_faces(model.faces(), b, &place);
        }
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

/// Read a STEP file's bodies, faces and edges, converted to metres.
pub fn read_step(bytes: &[u8]) -> Result<StepBrep, String> {
    if bytes.len() > MAX_STEP_BYTES {
        return Err(format!(
            "the STEP file has {} bytes, more than the {MAX_STEP_BYTES} read",
            bytes.len()
        ));
    }
    let (model, _report) =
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
        out: StepBrep {
            unit,
            to_metre: factor,
            precision: units.precision.map(|p| p * factor),
            system: model.header().originating_system.clone(),
            ..StepBrep::default()
        },
        edges: HashMap::new(),
        instance: 0,
    };
    let to_si = Placement {
        scale: factor,
        ..Placement::IDENTITY
    };
    let roots: Vec<ProductDef<'_>> = scene.root_definitions().collect();
    if roots.is_empty() {
        // a file without product structure: its solids as they are
        for solid in scene.all_solids() {
            let b = r.new_body(solid.name(), "", true);
            r.add_faces(solid.faces(), b, &to_si);
        }
    }
    for root in roots {
        r.walk(root, to_si, 0);
    }
    for w in scene.warnings() {
        r.out.skipped.push(format!("reader: {w:?}"));
    }
    if r.out.faces.is_empty() {
        return Err("the STEP file has no faces on surfaces KoflCraft can read".into());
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
