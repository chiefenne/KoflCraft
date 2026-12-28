//! The 2D mesher in the engine (requirements section 4h, PL-01 to PL-42).
//!
//! A part with one constant section between two flat parallel faces, or a
//! flat part without thickness, is found in a STEP file or in triangles
//! ([`detect`]), its boundaries get names ([`names`]), and the section is
//! meshed in its plane and extruded ([`build`]). The section with its
//! names is a file of its own, `koflcraft.section`, which the engineer
//! edits through the `section.*` tools and `kofl mesh` reads.

pub mod blocks;
pub mod build;
pub mod detect;
pub mod edit;
pub mod names;
pub mod settings;

use mesh_algorithms::mesh2d::{Curve, P2};
use mesh_core::units::Units;
use serde::{Deserialize, Serialize};

use crate::patches::PatchRole;
use crate::{EngineError, ErrorCode};

pub const SECTION_FORMAT: &str = "koflcraft.section";
pub const SECTION_FORMAT_VERSION: u32 = 1;

pub(crate) fn invalid(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, message)
}

/// The plane of a section in space: a point of it, two unit vectors in it
/// and the normal `u × v`, along which the part is extruded.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Plane {
    pub origin: [f64; 3],
    pub u: [f64; 3],
    pub v: [f64; 3],
    pub normal: [f64; 3],
}

impl Plane {
    /// The plane through `origin` with the unit normal `n`: for a normal
    /// along a coordinate axis, u and v are the two other axes in their
    /// cyclic order (x and y for a normal along z).
    pub fn with_normal(origin: [f64; 3], n: [f64; 3]) -> Self {
        // the normal's largest component positive
        let k = (0..3)
            .max_by(|&a, &b| n[a].abs().total_cmp(&n[b].abs()))
            .unwrap_or(2);
        let n = if n[k] < 0.0 { [-n[0], -n[1], -n[2]] } else { n };
        let mut a = [0.0; 3];
        a[(k + 1) % 3] = 1.0;
        // u: the next axis, made normal to n; v = n × u
        let d = a[0] * n[0] + a[1] * n[1] + a[2] * n[2];
        let mut u = [a[0] - d * n[0], a[1] - d * n[1], a[2] - d * n[2]];
        let l = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        for x in &mut u {
            *x /= l;
            // an axis stays an axis to the last digit
            if x.abs() < 1e-15 {
                *x = 0.0;
            }
        }
        let mut v = [
            n[1] * u[2] - n[2] * u[1],
            n[2] * u[0] - n[0] * u[2],
            n[0] * u[1] - n[1] * u[0],
        ];
        for x in &mut v {
            if x.abs() < 1e-15 {
                *x = 0.0;
            }
        }
        Self {
            origin,
            u,
            v,
            normal: n,
        }
    }

    /// The coordinates of a point in the plane, and its height above it.
    pub fn local(&self, p: [f64; 3]) -> (P2, f64) {
        let d = [
            p[0] - self.origin[0],
            p[1] - self.origin[1],
            p[2] - self.origin[2],
        ];
        let dot = |a: &[f64; 3]| d[0] * a[0] + d[1] * a[1] + d[2] * a[2];
        ([dot(&self.u), dot(&self.v)], dot(&self.normal))
    }

    /// The point of space at the plane coordinates `p`, `height` above it.
    pub fn global(&self, p: P2, height: f64) -> [f64; 3] {
        [0, 1, 2]
            .map(|k| self.origin[k] + p[0] * self.u[k] + p[1] * self.v[k] + height * self.normal[k])
    }
}

/// One curve of a section as the file holds it.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum CurveFile {
    Line {
        from: P2,
        to: P2,
    },
    Arc {
        centre: P2,
        from: P2,
        to: P2,
        counter_clockwise: bool,
    },
    /// A full circle, counter-clockwise from `from`.
    Circle {
        centre: P2,
        from: P2,
    },
    Smooth {
        points: Vec<P2>,
    },
}

impl CurveFile {
    pub fn of(curve: &Curve) -> Self {
        match curve {
            Curve::Line { a, b } => Self::Line { from: *a, to: *b },
            Curve::Arc { centre, sweep, .. } => {
                if (sweep.abs() - std::f64::consts::TAU).abs() < 1e-12 {
                    Self::Circle {
                        centre: *centre,
                        from: curve.start(),
                    }
                } else {
                    Self::Arc {
                        centre: *centre,
                        from: curve.start(),
                        to: curve.end(),
                        counter_clockwise: *sweep > 0.0,
                    }
                }
            }
            Curve::Smooth { points, .. } => Self::Smooth {
                points: points.clone(),
            },
        }
    }

    pub fn curve(&self) -> Result<Curve, EngineError> {
        match self {
            Self::Line { from, to } => Ok(Curve::line(*from, *to)),
            Self::Arc {
                centre,
                from,
                to,
                counter_clockwise,
            } => Ok(Curve::arc(*centre, *from, *to, *counter_clockwise)),
            Self::Circle { centre, from } => Ok(Curve::arc(*centre, *from, *from, true)),
            Self::Smooth { points } => Curve::smooth(points.clone())
                .ok_or_else(|| invalid("a smooth curve of the section has fewer than two points")),
        }
    }
}

/// A named boundary of a section: a wall, an opening, one inner body.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Boundary {
    pub name: String,
    pub role: PatchRole,
    /// May be moved between runs (PL-25): a vane of an optimisation.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub moving: bool,
    /// Its edges: (loop, edge in the loop).
    pub edges: Vec<[usize; 2]>,
    /// Why the tool proposed this name and role.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub why: Option<String>,
}

/// What an outline read from facets was recognised as (PL-05).
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RecognisedReport {
    pub lines: usize,
    pub arcs: usize,
    pub smooth: usize,
    /// The largest distance of a facet corner from the shape found.
    pub corner_error: f64,
    /// The largest distance of the middle of a facet edge from the shape
    /// found: how coarse the facets are.
    pub facet_error: f64,
}

/// Where a section came from.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Source {
    /// `step`, `triangles` or `drawn`.
    pub kind: String,
    /// The digest that names the geometry file, as patch maps have it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub recognised: Option<RecognisedReport>,
}

/// One region of one material (PL-41): its loops in the section's loop
/// list, the outer one first.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Region {
    pub name: String,
    /// `fluid` or `solid`.
    pub kind: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
    pub loops: Vec<usize>,
}

/// The section of a 2D part: the file `koflcraft.section`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Section {
    pub format: String,
    pub format_version: u32,
    pub source: Source,
    /// The unit of the numbers below.
    pub units: Units,
    pub plane: Plane,
    /// The distance between the two flat faces; none for a flat part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    /// Whether a person has looked at the names (PL-07).
    #[serde(default)]
    pub confirmed: bool,
    pub regions: Vec<Region>,
    pub boundaries: Vec<Boundary>,
    /// The loops of curves; the end of each curve is the start of the
    /// next.
    pub loops: Vec<Vec<CurveFile>>,
}

impl Section {
    /// The boundary of every edge: `[loop][edge]`, an index into
    /// `boundaries`. An edge in no boundary, or in two, is an error.
    pub fn boundary_of(&self) -> Result<Vec<Vec<usize>>, EngineError> {
        let mut of: Vec<Vec<Option<usize>>> =
            self.loops.iter().map(|l| vec![None; l.len()]).collect();
        for (b, boundary) in self.boundaries.iter().enumerate() {
            for &[l, e] in &boundary.edges {
                let slot = of.get_mut(l).and_then(|x| x.get_mut(e)).ok_or_else(|| {
                    invalid(format!(
                        "boundary {} names edge {e} of loop {l}, which the section does not have",
                        boundary.name
                    ))
                })?;
                if let Some(other) = slot.replace(b) {
                    return Err(invalid(format!(
                        "edge {e} of loop {l} is in two boundaries, {} and {}",
                        self.boundaries[other].name, boundary.name
                    )));
                }
            }
        }
        of.into_iter()
            .enumerate()
            .map(|(l, edges)| {
                edges
                    .into_iter()
                    .enumerate()
                    .map(|(e, b)| {
                        b.ok_or_else(|| {
                            invalid(format!(
                                "edge {e} of loop {l} of the section has no boundary"
                            ))
                        })
                    })
                    .collect()
            })
            .collect()
    }

    /// The checks of a section file that was read.
    pub fn check(&self) -> Result<(), EngineError> {
        if self.format != SECTION_FORMAT {
            return Err(EngineError::new(
                ErrorCode::UnsupportedSchema,
                format!(
                    "not a section file: format {} (expected {SECTION_FORMAT})",
                    self.format
                ),
            ));
        }
        if self.format_version != SECTION_FORMAT_VERSION {
            return Err(EngineError::new(
                ErrorCode::UnsupportedSchema,
                format!(
                    "section file of version {}; this KoflCraft reads version {SECTION_FORMAT_VERSION}",
                    self.format_version
                ),
            ));
        }
        self.boundary_of()?;
        let mut names = std::collections::BTreeSet::new();
        for b in &self.boundaries {
            if b.name.is_empty() || !names.insert(b.name.as_str()) {
                return Err(invalid(format!(
                    "the boundaries of a section need names, each its own: {:?} is empty or twice",
                    b.name
                )));
            }
        }
        if let Some(t) = self.thickness
            && !(t.is_finite() && t > 0.0)
        {
            return Err(invalid("the thickness of the section must be positive"));
        }
        Ok(())
    }

    pub fn curves(&self) -> Result<Vec<Vec<Curve>>, EngineError> {
        self.loops
            .iter()
            .map(|l| l.iter().map(CurveFile::curve).collect())
            .collect()
    }
}

impl Section {
    /// The section of a part that was found, with the names proposed for
    /// its boundaries.
    pub fn of(found: &detect::Found, units: Units, kind: &str, sha256: Option<String>) -> Self {
        Self {
            format: SECTION_FORMAT.to_owned(),
            format_version: SECTION_FORMAT_VERSION,
            source: Source {
                kind: kind.to_owned(),
                sha256,
                recognised: found.recognised.clone(),
            },
            units,
            plane: found.plane,
            thickness: found.thickness,
            confirmed: false,
            regions: vec![Region {
                name: "fluid".to_owned(),
                kind: "fluid".to_owned(),
                material: None,
                loops: (0..found.loops.len()).collect(),
            }],
            boundaries: names::propose(&found.loops),
            loops: found
                .loops
                .iter()
                .map(|l| l.iter().map(CurveFile::of).collect())
                .collect(),
        }
    }

    /// The smallest box round the section: (min, max).
    pub fn extent(&self) -> Result<(P2, P2), EngineError> {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for l in self.curves()? {
            for c in l {
                for t in c.sample(1e-3 * c.length(), 0.0) {
                    let p = c.point(t);
                    lo = [lo[0].min(p[0]), lo[1].min(p[1])];
                    hi = [hi[0].max(p[0]), hi[1].max(p[1])];
                }
            }
        }
        Ok((lo, hi))
    }

    /// The picture of the section with its names.
    pub fn picture(&self) -> Result<String, EngineError> {
        let of = self.boundary_of()?;
        let loops: Vec<Vec<(Curve, usize)>> = self
            .curves()?
            .into_iter()
            .zip(of)
            .map(|(l, b)| l.into_iter().zip(b).collect())
            .collect();
        let names: Vec<String> = self.boundaries.iter().map(|b| b.name.clone()).collect();
        let notes: Vec<String> = self
            .boundaries
            .iter()
            .map(|b| {
                let role = serde_json::to_value(b.role)
                    .ok()
                    .and_then(|v| v.as_str().map(str::to_owned))
                    .unwrap_or_default();
                if b.moving {
                    format!("{role}, moving")
                } else {
                    role
                }
            })
            .collect();
        Ok(mesh_algorithms::mesh2d::svg::outline(
            &loops, &names, &notes, 1400.0,
        ))
    }
}

/// What a geometry file is to the 2D mesher.
pub enum Part {
    /// One section of a constant thickness, or a flat part.
    Section(Box<Section>, Box<detect::Found>),
    /// Not one: why.
    No(String),
}

/// The section of a STEP file, an STL or a surface file, with the names
/// proposed. `units` is the unit of the triangles' numbers; a STEP file is
/// read in metres.
pub fn part(data: &[u8], units: Units) -> Result<Part, EngineError> {
    let digest = crate::surface::source_digest(data).ok();
    let (found, units, kind) = if crate::step_input::is_step(data) {
        let brep = mesh_geometry::step::read_step(data).map_err(invalid)?;
        (detect::in_step(&brep), Units::Metres, "step")
    } else if crate::surface::is_surface_file(data) {
        let file = crate::surface::read_surface_file(data)?;
        (
            detect::in_triangles(&file.points, &file.triangles),
            units,
            "surface_file",
        )
    } else {
        let (points, triangles, _) =
            mesh_geometry::import_stl_facets(data, mesh_geometry::StlOptions::default())
                .map_err(invalid)?;
        let points: Vec<[f64; 3]> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
        let triangles: Vec<[usize; 3]> = triangles.iter().map(|t| t.vertices).collect();
        (detect::in_triangles(&points, &triangles), units, "stl")
    };
    Ok(match found {
        Ok(found) => Part::Section(
            Box::new(Section::of(&found, units, kind, digest)),
            Box::new(found),
        ),
        Err(detect::NotFlat(why)) => Part::No(why),
    })
}

/// Whether a section is thin: thinner than its outline is wide, measured
/// where the outline is narrowest. Such a part is meshed in 2D without
/// being asked (PL-01); a thicker one (a straight duct is one section
/// too) only when asked.
pub fn thin(section: &Section) -> Result<bool, EngineError> {
    let Some(t) = section.thickness else {
        return Ok(true);
    };
    // a square bar is not thinner than wide, whatever the rounding says
    Ok(t < (1.0 - 1e-6) * narrowest(section)?)
}

/// The smallest width of the outer loop of a section: the distance of the
/// two closest parallel lines it fits between. They lie along a side of
/// its convex hull.
fn narrowest(section: &Section) -> Result<f64, EngineError> {
    let curves = section.curves()?;
    let mut points: Vec<P2> = Vec::new();
    for c in curves.first().map(Vec::as_slice).unwrap_or_default() {
        points.extend(
            c.sample(1e-4 * c.length(), 0.0)
                .into_iter()
                .map(|t| c.point(t)),
        );
    }
    points.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    points.dedup();
    // the convex hull: the lower chain, then the upper one
    let turn = |o: P2, a: P2, b: P2| (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    let mut hull: Vec<P2> = Vec::new();
    for pass in 0..2 {
        let start = hull.len();
        let ordered: Box<dyn Iterator<Item = &P2>> = if pass == 0 {
            Box::new(points.iter())
        } else {
            Box::new(points.iter().rev())
        };
        for &p in ordered {
            while hull.len() >= start + 2
                && turn(hull[hull.len() - 2], hull[hull.len() - 1], p) <= 0.0
            {
                hull.pop();
            }
            hull.push(p);
        }
        hull.pop();
    }
    let n = hull.len();
    if n < 3 {
        return Err(invalid("the outline of the section has no width"));
    }
    let mut least = f64::INFINITY;
    for i in 0..n {
        let (a, b) = (hull[i], hull[(i + 1) % n]);
        let length = (b[0] - a[0]).hypot(b[1] - a[1]);
        if length > 0.0 {
            let width = hull
                .iter()
                .map(|&p| turn(a, b, p) / length)
                .fold(0.0, f64::max);
            least = least.min(width);
        }
    }
    Ok(least)
}

/// The named solids of an ASCII STL (0 for a binary one or a file that
/// cannot be read): more than one means its faces were named for 3D.
pub fn stl_solids(data: &[u8]) -> usize {
    mesh_geometry::import_stl_facets(data, mesh_geometry::StlOptions::default())
        .map(|(_, _, names)| names.len())
        .unwrap_or(0)
}

impl Section {
    /// The lines, arcs (with full circles) and smooth curves of the
    /// section.
    pub fn curve_counts(&self) -> [usize; 3] {
        let mut kinds = [0usize; 3];
        for c in self.loops.iter().flatten() {
            match c {
                CurveFile::Line { .. } => kinds[0] += 1,
                CurveFile::Arc { .. } | CurveFile::Circle { .. } => kinds[1] += 1,
                CurveFile::Smooth { .. } => kinds[2] += 1,
            }
        }
        kinds
    }

    /// The length of each boundary.
    pub fn lengths(&self) -> Result<Vec<f64>, EngineError> {
        let curves = self.curves()?;
        Ok(self
            .boundaries
            .iter()
            .map(|b| {
                b.edges
                    .iter()
                    .filter_map(|&[l, e]| curves.get(l).and_then(|c| c.get(e)))
                    .map(Curve::length)
                    .sum()
            })
            .collect())
    }
}
