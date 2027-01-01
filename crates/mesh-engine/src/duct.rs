//! Mesh an annotated STL using a validated partition: the polyhedral mesh
//! behind `kofl mesh` (a scaffold built in Rust, a median dual, Voronoi or
//! hex core, and prism layers on the walls).
use crate::handoff::HandoffFormat;
use crate::{
    EngineError, ErrorCode, MeshDirectory,
    artifact::{digest, require_schema, vector},
};
use mesh_algorithms::duct;
use mesh_algorithms::hexcore::{self, HexCore};
use mesh_algorithms::sizing::surface::SurfaceGeometry;
use mesh_algorithms::{remesh, scaffold as scaffold_build, shell_surface};
use mesh_core::units::Units;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsStr;
use std::time::Instant;

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Partition {
    pub schema_version: u32,
    pub source_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volume_scaffold: Option<ScaffoldConfig>,
    pub first_thickness: f64,
    pub growth: f64,
    pub layers: usize,
    /// Names of wall patches that grow no layers (planar patches only): the
    /// layers of the walls around run straight into them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub no_layers: Vec<String>,
    /// Names of planar wall patches whose layers yield: they keep their
    /// layers, and every wall that crosses them (at a right angle) runs its
    /// own layers straight through down to them, with no mitre.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub layers_yield: Vec<String>,
    /// Layers along the flow at the inlets and outlets listed under
    /// `no_layers`: each such opening's slab (the part of the domain below
    /// a level of the opening's harmonic potential) is extruded along the
    /// potential's field lines, so the first cells at the opening are
    /// layers of the opening's own cell size, not core cells cut by it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub opening_layers: Option<OpeningLayers>,
    /// Zero-thickness shells inside the fluid (baffles, plates, fins), cut
    /// into the finished mesh as walls with two sides.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shells: Vec<ShellConfig>,
    /// Rotor and stator cell zones with their interface (MD-01, MD-05).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zones: Option<crate::zones::ZonesConfig>,
    /// Several regions in one mesh with shared contact faces (MD-01, MD-06).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub domains: Option<crate::domains::DomainsConfig>,
}

/// The layers of the openings' slabs (see [`Partition::opening_layers`]).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct OpeningLayers {
    /// Layers per opening; 0 turns the slabs off.
    pub layers: usize,
    /// Height of the first layer: at the opening, or at the polyhedra with
    /// `from_core`. Default: the mean edge length of the opening's faces on
    /// the scaffold (the local cell size).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    /// Height ratio of each layer to the one before it.
    #[serde(default = "default_opening_growth")]
    pub growth: f64,
    /// Largest ratio of the thickest to the thinnest part of a slab (the
    /// field-line distance from the opening to the cut); an opening above
    /// it keeps no slab, and the report says so.
    #[serde(default = "default_slab_thickness_ratio")]
    pub max_thickness_ratio: f64,
    /// The first layer lies at the polyhedra and the layers grow towards
    /// the opening (settings of version 3); before, the first one lay at
    /// the opening and they grew into the domain.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub from_core: bool,
    /// What was asked for by name: it is built or refused. The rest may
    /// give way where it does not fit.
    #[serde(default, skip_serializing_if = "Asked::is_nothing")]
    pub asked: Asked,
    /// Openings with layers of their own, by name.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub patches: BTreeMap<String, OnePatchLayers>,
}

/// What of the opening layers was asked for by name.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct Asked {
    pub layers: bool,
    pub thickness: bool,
    pub growth: bool,
}

impl Asked {
    pub fn is_nothing(&self) -> bool {
        *self == Self::default()
    }
}

/// The layers of one opening.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct OnePatchLayers {
    pub layers: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    pub growth: f64,
    #[serde(default, skip_serializing_if = "Asked::is_nothing")]
    pub asked: Asked,
}

/// Default layers of an opening slab.
/// None on a STEP file unless asked for (see [`setup`]).
pub const DEFAULT_OPENING_LAYERS: usize = 3;

fn default_opening_growth() -> f64 {
    1.0
}

fn default_slab_thickness_ratio() -> f64 {
    2.0
}

impl OpeningLayers {
    /// The default slabs: three layers of the opening's cell size.
    pub fn default_on() -> Self {
        Self {
            layers: DEFAULT_OPENING_LAYERS,
            thickness: None,
            growth: default_opening_growth(),
            max_thickness_ratio: default_slab_thickness_ratio(),
            from_core: false,
            asked: Asked::default(),
            patches: BTreeMap::new(),
        }
    }

    /// The layers of the opening `name`.
    fn of(&self, name: &str) -> OnePatchLayers {
        self.patches.get(name).cloned().unwrap_or(OnePatchLayers {
            layers: self.layers,
            thickness: self.thickness,
            growth: self.growth,
            asked: self.asked,
        })
    }

    /// Whether layers that do not fit are refused: something of them was
    /// asked for by name (before version 3 they gave way in silence).
    fn refuses(&self, one: &OnePatchLayers) -> bool {
        self.from_core && !one.asked.is_nothing()
    }

    /// Whether any opening gets layers.
    pub fn any(&self) -> bool {
        self.layers > 0 || self.patches.values().any(|p| p.layers > 0)
    }

    /// The layer heights from the opening to the polyhedra, with a first
    /// layer of height `first`.
    fn steps(&self, one: &OnePatchLayers, first: f64) -> Vec<f64> {
        let mut steps: Vec<f64> = (0..one.layers)
            .map(|i| first * one.growth.powi(i as i32))
            .collect();
        if self.from_core {
            steps.reverse();
        }
        steps
    }

    /// The first of the layer heights `steps`.
    fn first(&self, steps: &[f64]) -> f64 {
        let first = if self.from_core {
            steps.last()
        } else {
            steps.first()
        };
        first.copied().unwrap_or(0.0)
    }
}

/// A planar zero-thickness shell: a convex polygon, its corners
/// counter-clockwise about the side named `name` (the other side is
/// `<name>_back`). A shell that should span the duct may reach past the
/// wall; the part outside the fluid is ignored.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ShellConfig {
    pub name: String,
    pub polygon: Vec<[f64; 3]>,
    /// Cell size on the shell. Default: the build's `max_size` or an
    /// eighth of the shell's narrow width inside the STL's box, whichever
    /// is smaller (about eight cells across).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size: Option<f64>,
    /// Cell size along the shell's free edges. Default: half the shell's
    /// size.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub edge_size: Option<f64>,
}

/// The sizes a shell is built to, and whether each was set or chosen.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShellSizes {
    pub size: f64,
    pub edge_size: f64,
    pub size_set: bool,
    pub edge_size_set: bool,
}

impl ShellConfig {
    /// The shell's sizes in a build (see the fields' defaults); `lo`, `hi`
    /// bound the STL.
    pub fn sizes(
        &self,
        build: &ScaffoldBuild,
        lo: mesh_core::geometry::Vec3,
        hi: mesh_core::geometry::Vec3,
    ) -> Result<ShellSizes, EngineError> {
        let invalid = |m: String| EngineError::new(ErrorCode::InvalidArguments, m);
        let positive = |v: f64| v.is_finite() && v > 0.0;
        let polygon: Vec<mesh_core::geometry::Vec3> =
            self.polygon.iter().map(|&p| vector(p)).collect();
        let size = match self.size {
            Some(v) if positive(v) => v.min(build.max_size),
            Some(_) => {
                return Err(invalid(format!(
                    "shell {}: size must be positive",
                    self.name
                )));
            }
            None => shell_surface::narrow_width(&polygon, lo, hi)
                .map_err(|e| invalid(format!("shell {}: {e}", self.name)))?
                .map_or(build.max_size, |w| (w / 8.0).min(build.max_size)),
        };
        let edge_size = match self.edge_size {
            Some(v) if positive(v) => v.min(build.max_size),
            Some(_) => {
                return Err(invalid(format!(
                    "shell {}: edge_size must be positive",
                    self.name
                )));
            }
            None => size / 2.0,
        };
        Ok(ShellSizes {
            size,
            edge_size,
            size_set: self.size.is_some(),
            edge_size_set: self.edge_size.is_some(),
        })
    }
}

/// Check the zero-thickness shell `shell` against the `shells` there are
/// (SHL-01): its name and `<name>_back` must be free, the polygon planar,
/// convex and counter-clockwise about the `name` side, the sizes positive,
/// and the shell may not touch another (not supported yet).
pub fn check_shell(shells: &[ShellConfig], shell: &ShellConfig) -> Result<(), EngineError> {
    let invalid = |m: String| EngineError::new(ErrorCode::InvalidArguments, m);
    let name = shell.name.as_str();
    if name.is_empty() || name.chars().any(|c| c.is_control() || c.is_whitespace()) {
        return Err(invalid(
            "a shell name must be nonempty, without spaces or control characters".into(),
        ));
    }
    let sides = |n: &str| [n.to_string(), format!("{n}_back")];
    for other in shells {
        if sides(&other.name).iter().any(|o| sides(name).contains(o)) {
            return Err(invalid(format!(
                "shell {} exists (its sides are {} and {}_back); remove it first or pick another name",
                other.name, other.name, other.name
            )));
        }
    }
    let polygon: Vec<mesh_core::geometry::Vec3> =
        shell.polygon.iter().map(|&p| vector(p)).collect();
    shell_surface::check_polygon(&polygon).map_err(|e| invalid(format!("shell {name}: {e}")))?;
    for (v, what) in [(shell.size, "size"), (shell.edge_size, "edge_size")] {
        if v.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
            return Err(invalid(format!("shell {name}: {what} must be positive")));
        }
    }
    for other in shells {
        let theirs: Vec<mesh_core::geometry::Vec3> =
            other.polygon.iter().map(|&p| vector(p)).collect();
        if shell_surface::polygons_touch(&polygon, &theirs).unwrap_or(false) {
            return Err(invalid(format!(
                "shell {name} touches shell {}; shells that meet are not supported yet",
                other.name
            )));
        }
    }
    Ok(())
}

/// The shells as `shell.list` shows them: name, sides, polygon and its
/// area, and the sizes (`sizes`: those a build would use, when known).
pub fn list_shells(shells: &[ShellConfig], sizes: Vec<Option<ShellSizes>>) -> Value {
    let listed: Vec<Value> = shells
        .iter()
        .zip(sizes)
        .map(|(s, z)| {
            let polygon: Vec<mesh_core::geometry::Vec3> =
                s.polygon.iter().map(|&p| vector(p)).collect();
            let mut n = mesh_core::geometry::Vec3::ZERO;
            for i in 0..polygon.len() {
                n = n
                    + (polygon[i] - polygon[0])
                        .cross(polygon[(i + 1) % polygon.len()] - polygon[0]);
            }
            let area = n.length() / 2.0;
            let normal = if area > 0.0 { n / (2.0 * area) } else { n };
            let (size, size_from, edge, edge_from) = match z {
                Some(z) => (
                    json!(z.size),
                    if z.size_set {
                        "set"
                    } else {
                        "default: max_size or narrow width / 8"
                    },
                    json!(z.edge_size),
                    if z.edge_size_set {
                        "set"
                    } else {
                        "default: size / 2"
                    },
                ),
                None => (
                    json!(s.size),
                    if s.size.is_some() {
                        "set"
                    } else {
                        "default (give `geometry` to see it)"
                    },
                    json!(s.edge_size),
                    if s.edge_size.is_some() {
                        "set"
                    } else {
                        "default (give `geometry` to see it)"
                    },
                ),
            };
            json!({
                "name": s.name,
                "sides": {"front": s.name, "back": format!("{}_back", s.name)},
                "polygon": s.polygon,
                "normal": [normal.x, normal.y, normal.z],
                "polygon_area": area,
                "size": size, "size_from": size_from,
                "edge_size": edge, "edge_size_from": edge_from,
            })
        })
        .collect();
    json!({ "shells": listed })
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ScaffoldConfig {
    /// Build the scaffold in Rust from the STL: remesh the wall onto it to a
    /// chord tolerance, then tetrahedralize and refine the interior.
    pub build: ScaffoldBuild,
    pub(crate) max_relative_geometry_error: f64,
    /// Largest allowed sampled distance between the scaffold wall and the
    /// STL wall, both ways, in model units.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_wall_deviation: Option<f64>,
    /// Polyhedral core built on the scaffold.
    #[serde(default, skip_serializing_if = "CoreKind::is_default")]
    pub core: CoreKind,
    /// Lloyd iterations of the Voronoi core.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lloyd_iterations: Option<usize>,
    /// How the wall layers meet the Voronoi core.
    #[serde(default, skip_serializing_if = "WallJoinKind::is_default")]
    pub wall_join: WallJoinKind,
    /// Settings of the hex core.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hex_core: Option<HexCoreConfig>,
    /// Merge the two cells of an interior face more non-orthogonal than
    /// this (degrees) into one where that makes the faces around them
    /// better; none: no merge. The median dual and hex cores only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub merge_cells_above: Option<f64>,
    /// Grow the wall layers without the smooth field of BL-12
    /// ([`duct::Scaffold::plain_growth`]).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub plain_layer_growth: bool,
    /// The first layers that keep their height where a stack is squeezed
    /// (`layers.keep_first`; 0: every layer takes its share).
    #[serde(default, skip_serializing_if = "keeps_none")]
    pub keep_first_layers: usize,
    /// Leave the corners of the cells' wall faces on the flat triangles of
    /// the surface mesh. Otherwise, with a STEP file, they are moved onto
    /// its faces and edge curves ([`duct::WallLift`]).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub flat_wall_faces: bool,
    /// Of a STEP assembly: the chord tolerance of single zones and
    /// patches, by name, where it is below that of the build.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub tolerance_of: std::collections::BTreeMap<String, f64>,
}

/// How the wall layers meet the Voronoi core.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum WallJoinKind {
    /// A poly-prism column under each core cell and wall plane.
    #[default]
    Columns,
    /// One innermost polyhedron with a split cap per shared wall triangle.
    SplitCap,
}

impl WallJoinKind {
    fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// The settings of a scaffold built in Rust (lengths in model units).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ScaffoldBuild {
    /// Largest distance of a wall facet from the STL (chord tolerance).
    pub tolerance: f64,
    pub min_size: f64,
    pub max_size: f64,
    /// Growth of the spacing per unit distance (wall and interior).
    pub rate: f64,
    /// Wall spacing at the port rims.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rim_size: Option<f64>,
    /// Source edges sharper than this (degrees) are kept as feature lines.
    #[serde(default = "default_feature_angle")]
    pub feature_angle: f64,
    #[serde(default = "default_remesh_iterations")]
    pub iterations: usize,
    /// The wall follows only the feature lines the shared crate
    /// `mesh-features` proposes to keep (FE-03, FE-04) instead of every
    /// edge sharper than `feature_angle`, and a gap gets at least 3
    /// cells across or stops the build (FE-06).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub feature_lines: bool,
    /// Wall spacing from the local thickness of gaps and thin walls.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<ThicknessBuild>,
    /// Local sizes from datum objects and coordinate regions (GRD-02,
    /// GRD-03): wall and interior spacing follow min(own sizes, grading).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grading: Option<Grading>,
    /// Keep the port caps exactly as given (not part of the file format):
    /// the fill's cut faces must match the sweeps' end faces node for
    /// node. Otherwise planar caps are meshed in their plane at the rim
    /// size (`cap_mesh`).
    #[serde(skip)]
    pub fixed_caps: bool,
}

/// Datum objects and coordinate regions of a duct build, the `sources` and
/// `frames` of an STL size field (kinds `datum` and `region` only). The
/// field's growth limit is the build's `rate` and its largest size the
/// build's `max_size`.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Grading {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub frames: Vec<crate::sizing::FrameConfig>,
    pub sources: Vec<crate::sizing::SourceConfig>,
}

impl Grading {
    /// The size field of the sources within the build's limits.
    pub fn field(
        &self,
        build: &ScaffoldBuild,
    ) -> Result<mesh_algorithms::sizing::SizeField, EngineError> {
        let config = crate::sizing::SizeFieldConfig {
            min_size: self
                .sources
                .iter()
                .map(|s| s.size())
                .fold(build.min_size, f64::min),
            max_size: build.max_size,
            gradation: 1.0 + build.rate,
            frames: self.frames.clone(),
            sources: self.sources.clone(),
        };
        config.field()
    }

    /// Add a datum or region source, and the frame it names when that is
    /// new (GRD-08): the name must be free and a frame of the same name
    /// must have the same axes.
    pub fn add(
        &mut self,
        source: crate::sizing::SourceConfig,
        frame: Option<crate::sizing::FrameConfig>,
    ) -> Result<(), EngineError> {
        let invalid = |m: String| EngineError::new(ErrorCode::InvalidSizeField, m);
        if self.sources.iter().any(|s| s.name() == source.name()) {
            return Err(invalid(format!(
                "a size source {} exists; remove it first or pick another name",
                source.name()
            )));
        }
        if let Some(f) = frame {
            match self.frames.iter().find(|g| g.name == f.name) {
                Some(g) if *g != f => {
                    return Err(invalid(format!("frame {} exists with other axes", f.name)));
                }
                Some(_) => {}
                None => self.frames.push(f),
            }
        }
        self.sources.push(source);
        Ok(())
    }

    /// Remove the source `name`; frames no source uses any more go too.
    pub fn remove(&mut self, name: &str) -> Result<(), EngineError> {
        let before = self.sources.len();
        self.sources.retain(|s| s.name() != name);
        if self.sources.len() == before {
            let known: Vec<&str> = self.sources.iter().map(|s| s.name()).collect();
            return Err(EngineError::new(
                ErrorCode::InvalidArguments,
                if known.is_empty() {
                    format!("no size source {name}; there are none")
                } else {
                    format!("no size source {name}; there are {}", known.join(", "))
                },
            ));
        }
        let used: Vec<String> = self
            .sources
            .iter()
            .filter_map(|s| s.frame().map(str::to_string))
            .collect();
        self.frames.retain(|f| used.contains(&f.name));
        Ok(())
    }
}

/// Wall spacing = local thickness / `across`, not below `min_size` (which
/// may lie below the build's `min_size`). The thickness is the medial-ball
/// diameter between opposite walls, on the fluid and on the solid side.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ThicknessBuild {
    pub across: f64,
    pub min_size: f64,
    /// Walls within this angle (degrees) of opposite count as a gap.
    #[serde(default = "default_wedge_angle")]
    pub wedge_angle: f64,
}

fn default_wedge_angle() -> f64 {
    45.0
}

/// How much sharper than the wedge angle a wedge between two CAD faces must
/// be for its walls to count as a gap (degrees).
const WEDGE_SLACK: f64 = 2.0;

/// Cells across a gap with `feature_lines` (FE-06).
const GAP_CELLS: f64 = 3.0;

/// The smallest cell size allowed in thin gaps: the settings'
/// (`advanced.thickness.min_size`, else the build's `min_size`), the
/// prepared file's (`feature_settings.min_size`) and the file's zones
/// (HEAL-07, HEAL-09). The smaller of the two wins: both say how small
/// a gap's cells may get.
struct GapMinSize {
    settings: f64,
    file: Option<f64>,
    used: f64,
    zones: Vec<mesh_features::SizeZone>,
}

impl GapMinSize {
    fn new(b: &ScaffoldBuild, stored: Option<&crate::features::StoredMarks>) -> Self {
        let settings = b.thickness.map_or(b.min_size, |t| t.min_size);
        let file = stored
            .and_then(|m| m.min_size)
            .filter(|m| m.is_finite() && *m > 0.0);
        let zones = stored.map_or(Vec::new(), |m| {
            m.min_size_zones
                .iter()
                .copied()
                .filter(|z| z.min_size.is_finite() && z.min_size > 0.0)
                .collect()
        });
        Self {
            settings,
            file,
            used: file.map_or(settings, |f| f.min(settings)),
            zones,
        }
    }

    /// The smallest size anywhere: the remesh may go down to it, since a
    /// gap outside a zone that would need it stops the run first.
    fn smallest(&self) -> f64 {
        self.zones
            .iter()
            .map(|z| z.min_size)
            .fold(self.used, f64::min)
    }

    fn at(&self, p: [f64; 3]) -> f64 {
        self.zones
            .iter()
            .filter(|z| z.shape.contains(p))
            .map(|z| z.min_size)
            .fold(self.used, f64::min)
    }

    fn report(&self) -> Value {
        let mut r = json!({"settings": self.settings, "used": self.used});
        if let Some(f) = self.file {
            r["surface_file"] = json!(f);
            if (f - self.settings).abs() > 1e-12 * f.max(self.settings) {
                r["warning"] = json!(format!(
                    "the surface file allows cells of {f} in gaps, the settings {}: the smaller, {}, is used",
                    self.settings, self.used
                ));
            }
        }
        if !self.zones.is_empty() {
            r["zones"] = json!(self.zones.len());
            r["smallest_in_a_zone"] = json!(self.smallest());
        }
        r
    }
}

/// The source edges the wall follows and what was decided about the
/// lines and small features of the surface (FE-10).
struct KeptLines {
    edges: Vec<(usize, usize)>,
    /// The kept lines of the narrow rings to resolve, with the ring's
    /// width: the wall there gets edges of the width and the layers are
    /// limited by it (FE-06).
    rings: Vec<([mesh_core::geometry::Vec3; 2], f64)>,
    report: Value,
    /// Every line kept or relaxed, by number (the file's, else the
    /// proposal's), for the run report's line check (FE-10).
    lines: Vec<crate::run_report::LinePoints>,
}

/// Share of a narrow ring's width that the wall layers may fill at the
/// ring's lines: the layers taper to it at a small step (card "Taper the
/// layers at the step"); at half the width they fanned into the step's
/// corner and the flow run diverged there.
const RING_SHARE: f64 = 0.05;
/// Growth of that limit per unit length away from the ring's lines.
const RING_GROWTH: f64 = 0.3;

/// Runs the shared crate's three steps on the surface the wall is
/// remeshed from: the lines to keep, with the wall's own curvature
/// spacing as the local cell size, and the small features. A gap too
/// thin for `GAP_CELLS` cells of `gap_min_size` stops the build and is
/// named (FE-06, FE-11).
fn feature_lines(
    vertices: &[mesh_core::geometry::Vec3],
    triangles: &[[usize; 3]],
    keep: &[bool],
    group: &[usize],
    options: &remesh::RemeshOptions,
    gap_sizes: &GapMinSize,
    stored: Option<&crate::features::StoredMarks>,
) -> Result<KeptLines, String> {
    let gap_min_size = gap_sizes.used;
    use mesh_features::{Action, CellSize, Class, Kind};
    let points: Vec<[f64; 3]> = vertices.iter().map(|p| [p.x, p.y, p.z]).collect();
    let corners: Vec<[u32; 3]> = triangles.iter().map(|t| t.map(|v| v as u32)).collect();
    let surface = mesh_features::Surface::new(points, corners).map_err(|e| e.to_string())?;
    // the cell size at a point: the smallest curvature spacing of the
    // wall facets around it, the rim spacing on a port rim
    let facet_size = remesh::curvature_sizes(vertices, triangles, options);
    let mut size = vec![f64::INFINITY; vertices.len()];
    let mut on_cap = vec![false; vertices.len()];
    for (f, t) in triangles.iter().enumerate() {
        for &v in t {
            if keep[f] {
                on_cap[v] = true;
            } else {
                size[v] = size[v].min(facet_size[f]);
            }
        }
    }
    for (v, h) in size.iter_mut().enumerate() {
        if on_cap[v] {
            *h = h.min(options.rim_size.unwrap_or(options.max_size));
        }
        *h = h.clamp(options.min_size, options.max_size);
    }
    let patch: Vec<i32> = group.iter().map(|&g| g as i32).collect();
    let detection = mesh_features::detect(
        &surface,
        &mesh_features::DetectOptions::default(),
        Some(&patch),
    );
    let cells = CellSize::AtPoints(&size);
    let proposal = mesh_features::propose(
        &surface,
        &detection,
        cells,
        None,
        &mesh_features::ProposeOptions {
            resolve_rings: Some(gap_min_size),
            ..Default::default()
        },
    );
    let at = |p: u32| vertices[p as usize];
    let mut rings: Vec<([mesh_core::geometry::Vec3; 2], f64)> = Vec::new();
    for face in &proposal.narrow_faces {
        let Some(width) = face.resolve else { continue };
        for &l in &face.lines {
            rings.extend(
                proposal.lines[l as usize]
                    .points
                    .windows(2)
                    .map(|w| ([at(w[0]), at(w[1])], width)),
            );
        }
    }
    let small = mesh_features::small_features(
        &surface,
        &proposal,
        cells,
        &mesh_features::SmallOptions {
            gap_cells: GAP_CELLS,
            min_size: gap_min_size,
            min_size_zones: gap_sizes.zones.clone(),
            ..Default::default()
        },
    );
    let mut edges = Vec::new();
    let mut kept = 0;
    let mut reasons: std::collections::BTreeMap<&str, (usize, f64)> = Default::default();
    for (line, mark) in proposal.lines.iter().zip(&proposal.marks) {
        if mark.class == Class::Keep {
            kept += 1;
            edges.extend(
                line.points
                    .windows(2)
                    .map(|w| (w[0] as usize, w[1] as usize)),
            );
        } else {
            let entry = reasons.entry(mark.reason.text()).or_default();
            entry.0 += 1;
            entry.1 += line.length;
        }
    }
    let name = |k: Kind| match k {
        Kind::ShortLine => "short line",
        Kind::LooseSharpLine => "sharp line with a loose end",
        Kind::NarrowFace => "narrow face",
        Kind::ThinGap => "thin gap",
        Kind::ThinWall => "thin wall",
    };
    // the marks of a prepared surface file replace the proposal made
    // here: its kept lines, found again by their points (the caps may
    // have been meshed anew, so numbers do not carry over)
    if let Some(marks) = stored {
        // the surface here may be a remesh of the file's (caps meshed
        // anew, the wall shortened at opening slabs), so the kept lines
        // are found again in space: a candidate edge is kept when its
        // ends and its middle lie on a kept line of the file
        let reach = 2.0 * options.tolerance;
        let longest = marks
            .kept
            .iter()
            .map(|[a, b]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt())
            .fold(reach, f64::max);
        let cell = (longest + reach).max(1e-300);
        let index = |p: [f64; 3]| p.map(|x| (x / cell).floor() as i64);
        let mut grid: std::collections::HashMap<[i64; 3], Vec<usize>> = Default::default();
        for (n, [a, b]) in marks.kept.iter().enumerate() {
            let mid = [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]));
            grid.entry(index(mid)).or_default().push(n);
        }
        let on_kept = |p: [f64; 3]| {
            let c = index(p);
            (-1..=1).any(|i| {
                (-1..=1).any(|j| {
                    (-1..=1).any(|k| {
                        grid.get(&[c[0] + i, c[1] + j, c[2] + k])
                            .is_some_and(|list| {
                                list.iter().any(|&n| {
                                    let [a, b] = marks.kept[n];
                                    let ab = [0, 1, 2].map(|k| b[k] - a[k]);
                                    let ap = [0, 1, 2].map(|k| p[k] - a[k]);
                                    let l2: f64 = ab.iter().map(|x| x * x).sum();
                                    let t = if l2 > 0.0 {
                                        ((0..3).map(|k| ab[k] * ap[k]).sum::<f64>() / l2)
                                            .clamp(0.0, 1.0)
                                    } else {
                                        0.0
                                    };
                                    let d2: f64 = (0..3).map(|k| (ap[k] - t * ab[k]).powi(2)).sum();
                                    d2 <= reach * reach
                                })
                            })
                    })
                })
            })
        };
        edges.clear();
        for line in &detection.lines {
            for w in line.points.windows(2) {
                let (a, b) = (surface.points[w[0] as usize], surface.points[w[1] as usize]);
                let mid = [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]));
                if on_kept(a) && on_kept(b) && on_kept(mid) {
                    edges.push((w[0] as usize, w[1] as usize));
                }
            }
        }
        kept = marks.kept_lines;
        reasons.clear();
        let v = |p: [f64; 3]| mesh_core::geometry::Vec3::new(p[0], p[1], p[2]);
        rings = marks
            .rings
            .iter()
            .map(|&([a, b], width)| ([v(a), v(b)], width))
            .collect();
    }
    let near = |p: &[f64; 3], f: &mesh_features::SmallFeature| {
        let d: f64 = (0..3).map(|k| (p[k] - f.location[k]).powi(2)).sum();
        d.sqrt() <= f.size.max(f.cell)
    };
    // a gap a person set to resolve with their own cell size (HEAL-09)
    let by_hand = |f: &mesh_features::SmallFeature| {
        stored.and_then(|m| {
            // the finder here may name another place of the same gap: a
            // place within the box of the gap's walls counts too
            m.resolved.iter().find(|r| {
                let pad = f.size.max(f.cell);
                near(&r.location, f)
                    || (0..3)
                        .all(|k| f.location[k] >= r.lo[k] - pad && f.location[k] <= r.hi[k] + pad)
            })
        })
    };
    let let_go = |f: &mesh_features::SmallFeature| {
        stored.is_some_and(|m| m.relaxed_small.iter().any(|p| near(p, f))) || by_hand(f).is_some()
    };
    let stops: Vec<(usize, &mesh_features::SmallFeature)> = small
        .iter()
        .enumerate()
        .filter(|(_, f)| f.kind == Kind::ThinGap && f.action == Action::Stop && !let_go(f))
        .collect();
    if let Some((number, first)) = stops.first() {
        let place = |f: &mesh_features::SmallFeature| {
            format!(
                "({:.4}, {:.4}, {:.4})",
                f.location[0], f.location[1], f.location[2]
            )
        };
        let thinnest = stops
            .iter()
            .map(|(_, f)| f.size)
            .fold(f64::INFINITY, f64::min);
        let others: Vec<String> = stops
            .iter()
            .skip(1)
            .take(5)
            .map(|(i, f)| format!("{i}: {:.4} at {}", f.size, place(f)))
            .collect();
        return Err(format!(
            "small feature {number}: the gap of {:.4} at {} is too thin for {GAP_CELLS} cells of the smallest size allowed in gaps ({}){}. Allow cells of {:.3} there (advanced.thickness.min_size, or min_size in the surface file's feature settings), let the mesh go over it (feature.small with relax) or close the gap in the geometry",
            first.size,
            place(first),
            gap_sizes.at(first.location),
            if others.is_empty() {
                String::new()
            } else {
                format!("; {} gaps in all, also {}", stops.len(), others.join(", "))
            },
            0.999 * thinnest / GAP_CELLS,
        ));
    }
    let report = json!({
        "marks": if stored.is_some() { "the surface file" } else { "automatic proposal" },
        "gap_min_size": gap_sizes.report(),
        "candidate_lines": stored.map_or(detection.lines.len(), |m| m.lines),
        "kept_lines": kept,
        "kept_edges": edges.len(),
        "resolved_ring_edges": rings.len(),
        "narrowest_resolved_ring": rings
            .iter()
            .map(|r| r.1)
            .fold(None, |m: Option<f64>, w| Some(m.map_or(w, |m| m.min(w)))),
        "relaxed_lines": reasons
            .iter()
            .map(|(reason, (count, length))| json!({"reason": reason, "lines": count, "length": length}))
            .collect::<Vec<_>>(),
        "small_features": small
            .iter()
            .enumerate()
            .map(|(i, f)| {
                let mut entry = json!({
                    "number": i,
                    "kind": name(f.kind),
                    "size": f.size,
                    "cell": f.cell,
                    "location": f.location,
                });
                entry["action"] = match (f.action, by_hand(f)) {
                    (_, Some(r)) => json!({"resolve": r.cell_size, "set": "by hand"}),
                    (Action::Relax, _) => json!("relax"),
                    (Action::Resolve { size }, _) => json!({"resolve": size}),
                    (Action::Stop, _) => json!("stop"),
                    (Action::Cap, _) => json!("cap"),
                };
                entry
            })
            .collect::<Vec<_>>(),
    });
    let lines = match stored {
        Some(m) => m
            .marked
            .iter()
            .map(|l| crate::run_report::LinePoints {
                number: l.number,
                keep: l.keep,
                points: l.points.clone(),
            })
            .collect(),
        None => proposal
            .lines
            .iter()
            .zip(&proposal.marks)
            .enumerate()
            .map(|(number, (line, mark))| crate::run_report::LinePoints {
                number,
                keep: mark.class == Class::Keep,
                points: line
                    .points
                    .iter()
                    .map(|&p| surface.points[p as usize])
                    .collect(),
            })
            .collect(),
    };
    Ok(KeptLines {
        edges,
        rings,
        report,
        lines,
    })
}

fn default_feature_angle() -> f64 {
    30.0
}
fn default_remesh_iterations() -> usize {
    10
}

/// Limits of a scaffold build.
const MAX_REMESH_ITERATIONS: usize = 50;
const MAX_SCAFFOLD_POINTS: usize = 2_000_000;
/// Shortest wall edge (share of the model extent) a scaffold is built on.
const WALL_EDGE_FLOOR: f64 = 1e-7;
/// Times the wall is remeshed with its chord tolerance divided by √2 when
/// it misses the STL's volume or a patch area by more than the build's
/// limit: a coarse first look should not fail on a round pipe, and where
/// the wall passes nothing changes.
const WALL_TOLERANCE_RETRIES: usize = 2;

/// The polyhedral core of a scaffold mesh.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum CoreKind {
    /// Clipped Voronoi diagram restricted to the scaffold, Lloyd-relaxed
    /// (M4). On hold since the solver rules decide (2026-11-25): its
    /// wall-join cells can break them.
    Voronoi,
    /// Vertex-centred median dual of the scaffold (M1b), cells that break
    /// the solver rules split into valid parts. The default, as the dual of
    /// a tet mesh is in production polyhedral meshers.
    #[default]
    MedianDual,
    /// Octree cubes in the bulk, the median dual between them and the wall
    /// layers ("hex core with layers", prototype; research/hex-core.md).
    /// Needs a built scaffold.
    HexCore,
    /// Octree cubes down to the wall, cut at the top of the layers, which
    /// grow from the cut faces (ALG-08, research/hex-core-cut.md). Needs no
    /// scaffold: [`crate::hex_cut`] builds it.
    HexCut,
}

/// Settings of the hex core (`"core": "hex_core"`).
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct HexCoreConfig {
    /// Cube edge over the local scaffold spacing (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size_factor: Option<f64>,
    /// Gap between the layer stack and the cubes, in cube edges (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub margin: Option<f64>,
}

impl CoreKind {
    fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// Layer cells per wall triangle and layer assumed by the estimate of a
/// Voronoi core with wall columns (measured 0.70 on the elbow, 0.98 on
/// Manifold). The margin also covers the core cells of the conforming wall
/// seeds, one per seeded wall triangle in place of one per wall vertex.
const COLUMN_CELLS_PER_WALL: usize = 2;

/// Rebuilds of a Voronoi core that FoehnCraft would reject.
const VORONOI_RETRIES: usize = 2;

/// Most Lloyd iterations a partition may request.
pub const MAX_LLOYD_ITERATIONS: usize = 200;

impl Partition {
    /// Whether the cubes are cut at the top of the layers.
    fn hex_cut(&self) -> bool {
        (self.volume_scaffold.as_ref()).is_some_and(|s| s.core == CoreKind::HexCut)
    }

    /// Whether a build has wall columns under a Voronoi core, whose layer
    /// cell count only the built core decides.
    pub fn wall_columns(&self) -> bool {
        self.volume_scaffold
            .as_ref()
            .is_some_and(|s| s.core == CoreKind::Voronoi && s.wall_join == WallJoinKind::Columns)
    }
}

/// The boundary of a duct: a port file (`schema_version` 1: a `walls`
/// default patch and one inlet and one outlet facet range) or a
/// `koflcraft.patch-map` from the `patch.*` tools, whose patches are one
/// inlet, one outlet and walls (BC-01). A patch map names any facets, so the
/// ports need not be contiguous in the STL.
#[derive(Serialize)]
#[serde(untagged)]
pub enum PatchMap {
    Ports(PortFile),
    Map(crate::patches::PatchMap),
}

impl<'de> Deserialize<'de> for PatchMap {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        use serde::de::Error;
        let value = Value::deserialize(d)?;
        if value.get("format").is_some() {
            serde_json::from_value(value)
                .map(Self::Map)
                .map_err(D::Error::custom)
        } else {
            serde_json::from_value(value)
                .map(Self::Ports)
                .map_err(D::Error::custom)
        }
    }
}

impl PatchMap {
    pub fn facet_count(&self) -> usize {
        match self {
            Self::Ports(p) => p.facet_count,
            Self::Map(m) => m.facet_count,
        }
    }

    /// The resolution of the STEP file the map belongs to, where it is not
    /// the normal one.
    pub fn resolution(&self) -> Option<mesh_geometry::resolution::Resolution> {
        match self {
            Self::Ports(_) => None,
            Self::Map(m) => m.resolution,
        }
    }
}

#[derive(Deserialize, Serialize)]
pub struct PortFile {
    schema_version: u32,
    source_sha256: String,
    pub facet_count: usize,
    default_patch: Patch,
    ports: [Port; 2],
}
#[derive(Deserialize, Serialize)]
struct Patch {
    name: String,
    role: String,
}
#[derive(Deserialize, Serialize)]
struct Port {
    name: String,
    role: String,
    facet_range: [usize; 2],
}
/// The viewer files a bundle holds beside the solver mesh and the JSON
/// files: the ParaView files (`volume.vtu`, one VTU per patch group and
/// `mesh.vtm`) and the Gmsh `mesh.msh`; and the unit of the geometry, from
/// which every mesh file is written in metres.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExtraFiles {
    pub paraview: bool,
    pub gmsh: bool,
    /// What one of the geometry's lengths is; the report keeps its numbers.
    pub units: Units,
}

impl Default for ExtraFiles {
    /// No viewer file, a geometry in metres.
    fn default() -> Self {
        Self {
            paraview: false,
            gmsh: false,
            units: Units::Metres,
        }
    }
}

/// The unit the lengths of a report are in, beside that of the mesh files.
pub(crate) fn units_report(units: Units) -> Value {
    json!({"report": units.name(), "mesh": "m", "factor": units.metres()})
}

impl ExtraFiles {
    /// Every file: the viewer files and Gmsh.
    pub const ALL: Self = Self {
        paraview: true,
        gmsh: true,
        units: Units::Metres,
    };
}

#[allow(clippy::too_many_arguments)]
pub fn generate(
    data: &[u8],
    patch_map: &PatchMap,
    plan: &Partition,
    dir: &MeshDirectory,
    name: &OsStr,
    handoff_format: HandoffFormat,
) -> Result<Value, EngineError> {
    generate_with(
        data,
        patch_map,
        plan,
        dir,
        name,
        handoff_format,
        ExtraFiles::ALL,
    )
}

/// [`generate`] with only the `extra` viewer files beside the solver mesh,
/// `report.json` and `mesh-evidence.json`. Every run also writes its run
/// report (FE-10, FE-11, HEAL-10): beside the solver mesh as
/// `<mesh>.report.toml` when it is built, beside the output directory as
/// `<name>.report.toml` when it fails (replacing one an earlier failed run
/// left there).
#[allow(clippy::too_many_arguments)]
pub fn generate_with(
    data: &[u8],
    patch_map: &PatchMap,
    plan: &Partition,
    dir: &MeshDirectory,
    name: &OsStr,
    handoff_format: HandoffFormat,
    extra: ExtraFiles,
) -> Result<Value, EngineError> {
    let stage = std::cell::Cell::new("start");
    let result = generate_run(
        data,
        patch_map,
        plan,
        dir,
        name,
        handoff_format,
        extra,
        &stage,
    );
    let Err(error) = result else {
        return result;
    };
    // the failure's own report; the run's error stays the answer, also
    // when the report cannot be written
    let marks = crate::features::stored_marks(data).ok().flatten();
    let places = marks.as_ref().map_or(Vec::new(), |m| {
        m.small
            .iter()
            .map(crate::run_report::Place::of_stored)
            .collect()
    });
    let lines: Vec<crate::run_report::LinePoints> = marks.as_ref().map_or(Vec::new(), |m| {
        m.marked
            .iter()
            .map(|l| crate::run_report::LinePoints {
                number: l.number,
                keep: l.keep,
                points: l.points.clone(),
            })
            .collect()
    });
    let code = serde_json::to_value(error.code)
        .ok()
        .and_then(|v| v.as_str().map(str::to_string))
        .unwrap_or_default();
    if let Ok(text) = crate::run_report::failure(
        &mesh_io::file_digest(crate::step_input::named_by(data)),
        &code,
        &error.message,
        stage.get(),
        places,
        &lines,
    ) {
        let mut file = name.to_os_string();
        file.push(".report.toml");
        let _ = dir.write_replace(&file, text.as_bytes());
    }
    Err(error)
}

#[allow(clippy::too_many_arguments)]
fn generate_run(
    data: &[u8],
    patch_map: &PatchMap,
    plan: &Partition,
    dir: &MeshDirectory,
    name: &OsStr,
    handoff_format: HandoffFormat,
    extra: ExtraFiles,
    stage_done: &std::cell::Cell<&'static str>,
) -> Result<Value, EngineError> {
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    // a prepared surface file is meshed with its own marks (FE-03)
    let stored_marks = crate::features::stored_marks(data)?;
    let start = Instant::now();
    // KOFL_TRACE=1: the wall-clock seconds of each stage on standard error
    let mut stage = Instant::now();
    let mut lap = |name: &'static str| {
        stage_done.set(name);
        if mesh_algorithms::trace_enabled() {
            eprintln!(
                "kofl trace: stage {name}: {:.1} s{}",
                stage.elapsed().as_secs_f64(),
                mesh_algorithms::trace_memory()
            );
        }
        stage = Instant::now();
    };
    let (mut surface, mut patches, mut names) = prepare(data, patch_map, plan)?;
    if plan.hex_cut() {
        return crate::hex_cut::generate(
            data,
            patch_map,
            (&surface, &patches, &names),
            plan,
            dir,
            name,
            handoff_format,
            extra,
            start,
            &mut lap,
        );
    }
    // STP-05: a STEP file's wall is remeshed onto its exact faces
    let step = crate::step_input::read(data, patch_map.resolution())?;
    // MD-06: the bodies of a STEP assembly are the regions of the mesh
    let joined = step.as_ref().and_then(|x| x.joined.as_ref());
    // their kinds and materials are the file's, or those of the settings
    let joined_domains = joined
        .map(|j| j.domains(plan.domains.as_ref()))
        .transpose()?;
    let domains = joined_domains.as_ref().or(plan.domains.as_ref());
    // MD-24: the solids of the assembly that are swept
    let swept_solids = match (&step, &joined_domains) {
        (Some(x), Some(d)) => x.swept(d)?,
        _ => Vec::new(),
    };
    if joined_domains.is_none() {
        let asked = (plan.domains.iter())
            .flat_map(|d| &d.regions)
            .find(|r| r.mesher == Some(crate::flow::Mesher::ThinPrisms));
        if let Some(r) = asked {
            return Err(invalid(&format!(
                "domains.regions, {}: thin_prisms needs the bodies of a STEP assembly (kofl mesh part.step). The regions of an STL are filled with polyhedral cells: leave the mesher out",
                r.name
            )));
        }
    }
    let swept_plan = std::cell::RefCell::new(crate::swept_cells::Plan::default());
    let mut swept_cells: Vec<Value> = Vec::new();
    // FE-06: dead-end gaps the file marks for capping are closed first, so
    // every later step (scaffold, checks, areas) sees the capped wall
    let mut capped_gaps = Vec::new();
    if let Some(caps) = stored_marks
        .as_ref()
        .map(|m| &m.caps)
        .filter(|c| !c.is_empty())
    {
        let (s, p, report) = crate::features::cap_gaps(&surface, &patches, caps)?;
        (surface, patches, capped_gaps) = (s, p, report);
        lap("cap dead-end gaps");
    }
    // the STL's own patches; shells built into the scaffold follow them
    let stl_patches = names.len();
    let median_dual = plan
        .volume_scaffold
        .as_ref()
        .is_some_and(|s| matches!(s.core, CoreKind::MedianDual));
    let zone_regions = match &plan.zones {
        Some(z) => {
            if !median_dual {
                return Err(invalid(
                    "zones need the median dual core (mesher.core median_dual)",
                ));
            }
            if !plan.layers_yield.is_empty() {
                return Err(invalid(
                    "zones with layers.yield_on in one build are not supported yet",
                ));
            }
            z.regions()?
        }
        None => Vec::new(),
    };
    // several regions: their contact surfaces go into the scaffold as the
    // shells and the rotor interfaces do
    let domain_surfaces = match domains {
        Some(d) => {
            if !median_dual {
                return Err(invalid(
                    "domains need the median dual core (mesher.core median_dual)",
                ));
            }
            if !plan.layers_yield.is_empty() {
                return Err(invalid(
                    "domains with layers.yield_on in one build are not supported yet",
                ));
            }
            if plan.zones.is_some() || !plan.shells.is_empty() {
                return Err(invalid(
                    "domains with zones or shells in one build are not supported yet",
                ));
            }
            Some(match joined {
                // the contacts of an assembly come with its surface mesh
                Some(j) => crate::domains::Surfaces::given(j.pairs.len(), d.interface),
                None => d.surfaces()?,
            })
        }
        None => None,
    };
    let scaffold_shells = (!plan.shells.is_empty() || plan.zones.is_some()) && median_dual;
    if let Some(ds) = &domain_surfaces {
        for k in 0..ds.len() {
            let (a, b) = ds.provisional(k);
            for name in [a, b] {
                if names.iter().any(|(n, _)| *n == name) {
                    return Err(invalid(&format!(
                        "patch name {name:?} of the STL is reserved for a contact surface"
                    )));
                }
                names.push((name, "interface".to_string()));
            }
        }
    }
    if scaffold_shells {
        if !plan.layers_yield.is_empty() {
            return Err(invalid(
                "shells and layers_yield in one build are not supported yet",
            ));
        }
        for s in &plan.shells {
            for name in [s.name.clone(), format!("{}_back", s.name)] {
                if name.is_empty() || names.iter().any(|(n, _)| *n == name) {
                    return Err(invalid(&format!(
                        "shell patch name {name:?} is empty or already used"
                    )));
                }
                names.push((name, "wall".to_string()));
            }
        }
        if let Some(z) = &plan.zones {
            for k in 0..z.rotors.len() {
                let (a, b) = z.side_names(k);
                for name in [a, b] {
                    if names.iter().any(|(n, _)| *n == name) {
                        return Err(invalid(&format!(
                            "interface patch name {name:?} is already a patch of the STL"
                        )));
                    }
                    names.push((name, "interface".to_string()));
                }
            }
        }
    }
    let source_digest = crate::surface::source_digest(data)?;
    let mut steps = Vec::new();
    {
        if plan.layers == 0
            || !plan.growth.is_finite()
            || plan.growth <= 0.
            || !plan.first_thickness.is_finite()
            || plan.first_thickness <= 0.
        {
            return Err(invalid(
                "layer count, growth and thickness must be positive",
            ));
        }
        plan.layers
            .checked_mul(surface.facets().len())
            .and_then(|count| count.checked_mul(std::mem::size_of::<duct::Cell>()))
            .ok_or_else(|| invalid("layer mesh size overflow"))?;
        steps
            .try_reserve_exact(plan.layers)
            .map_err(|_| invalid("layer count exceeds addressable memory"))?;
        let mut total = 0.0;
        let mut step = plan.first_thickness;
        for _ in 0..plan.layers {
            if !step.is_finite()
                || step <= 0.
                || total + step <= total
                || total + step >= surface.bounds().extent().max_abs_component()
            {
                return Err(invalid("unrepresentable or oversized layer thickness"));
            }
            total += step;
            steps.push(step);
            step *= plan.growth;
        }
    }
    // Walls whose layers yield: build on a domain with their planes moved
    // in by the layer height, then extrude the slab back out.
    let full_source = surface.clone();
    let mut yielding_ids: Vec<usize> = Vec::new();
    let mut yield_planes = Vec::new();
    let surface = if plan.layers_yield.is_empty() {
        surface
    } else {
        let core_ok = plan
            .volume_scaffold
            .as_ref()
            .is_some_and(|s| matches!(s.core, CoreKind::MedianDual));
        if !core_ok {
            return Err(invalid(
                "layers_yield needs a built scaffold and the median dual core",
            ));
        }
        yielding_ids = (1..=names.len())
            .filter(|&id| plan.layers_yield.contains(&names[id - 1].0))
            .collect();
        // flush openings inside a yielding wall yield with it
        let geometry = SurfaceGeometry::new(&surface);
        for id in duct::WALL..=names.len() {
            if names[id - 1].1 != "wall"
                && geometry.edges.iter().any(|e| {
                    let [f, g] = e.facets;
                    let (a, b) = (duct::patch_index(patches[f]), duct::patch_index(patches[g]));
                    (a == id && yielding_ids.contains(&b)) || (b == id && yielding_ids.contains(&a))
                })
            {
                yielding_ids.push(id);
            }
        }
        let yielding: Vec<bool> = patches
            .iter()
            .map(|&p| duct::is_slip(p) && yielding_ids.contains(&duct::patch_index(p)))
            .collect();
        let (short, planes) = duct::shorten_yielding(&surface, &yielding, steps.iter().sum())
            .map_err(|e| invalid(&e))?;
        yield_planes = planes;
        short
    };
    // Openings with layers along the flow: build on the domain cut at each
    // opening's slab level, then extrude the slabs back out.
    let full_patches = patches.clone();
    // what the mesh is to enclose: the exact faces of a STEP file, which the
    // triangles of its start mesh do not hold, else the surface itself
    let measured = |s: &mesh_geometry::ClosedSurface, p: &[usize]| {
        let triangles: Vec<_> = s.facets().iter().map(|f| f.triangle.vertices).collect();
        WallMeasures::of(s.vertices(), &triangles, p)
    };
    let full_aim = match &step {
        Some(x) => WallMeasures::exact(x, &full_patches)?,
        None => measured(&full_source, &full_patches),
    };
    let whole = step.as_ref().map(|input| ExactWall {
        input,
        patches: &full_patches,
        names: &names,
        moved: &[],
        exact: &full_aim,
        swept: &swept_solids,
        planned: &swept_plan,
    });
    let mut slab_setup = opening_slabs(&surface, &patches, &names, plan, &steps, whole)?;
    let (surface, patches) = match &mut slab_setup {
        Some(s) => match s.shorten()? {
            Some((short, moved)) => {
                if mesh_algorithms::trace_enabled() {
                    eprintln!(
                        "kofl trace: opening slabs: STL of {} facets remeshed to {}, {moved:?} vertices moved",
                        surface.facets().len(),
                        s.wall.facets().len()
                    );
                }
                (short, s.wall_patches.clone())
            }
            None => (surface, patches),
        },
        None => (surface, patches),
    };
    lap("opening slab fields");
    // the shortened wall was remeshed from the STL already and is remeshed
    // again: what it is to enclose makes up for what the first one misses,
    // or the two add up and only the finished mesh is found to miss too much
    let shortened_aim = slab_setup
        .as_ref()
        .filter(|s| step.is_none() && !s.slabs.is_empty())
        .map(|s| {
            let cuts: Vec<usize> = s.slabs.iter().map(|x| x.potential.patch).collect();
            measured(&surface, &patches).making_up(
                &full_aim,
                &measured(&s.wall, &s.wall_patches),
                &cuts,
            )
        });
    // a wall without layers must be planar in each piece; only the cut of
    // an opening slab (inside the domain) may curve
    let cut_ids: Vec<usize> = slab_setup
        .as_ref()
        .map(|s| s.slabs.iter().map(|x| x.potential.patch).collect())
        .unwrap_or_default();
    if let Some(id) = curved_slip_patch(&surface, &patches, &cut_ids) {
        let why = slab_setup
            .as_ref()
            .and_then(|s| s.skipped.iter().find(|(k, _)| *k == id))
            .map(|(_, w)| format!("; its opening slab was not made: {w}"))
            .unwrap_or_default();
        let why = if crate::step_input::is_flow_space(data) {
            format!(
                "{why}; a duct in front of it ends flat (extend_mm in the flow space file, about as long as it is wide)"
            )
        } else {
            why
        };
        return Err(invalid(&format!(
            "patch {:?} has no layers, so each connected piece of it must be planar (a curved inlet or outlet takes opening layers, layers.openings.count){why}",
            names[id - 1].0
        )));
    }
    let validated = |e: String| EngineError::new(ErrorCode::ValidationFailed, e);
    let mut scaffold_volume: Option<f64>;
    let scaffold_report: Option<Value>;
    let shell_report: Vec<(
        ShellConfig,
        shell_surface::ShellSurfaceStats,
        duct::CrackStats,
        Option<ShellSizes>,
    )>;
    let grading_field;
    let mut domain_labels: Option<crate::domains::Labels> = None;
    // MD-14: the zones of an assembly are checked against the volumes of
    // their bodies at the end
    let zones_held =
        joined_domains.is_some() && plan.zones.is_none() && !full_aim.regions.is_empty();
    let mut voronoi: Option<duct::VoronoiStats> = None;
    let scale = surface.bounds().extent().max_abs_component();
    let aim = if step.is_some() && plan.layers_yield.is_empty() && cut_ids.is_empty() {
        full_aim.clone()
    } else {
        measured(&surface, &patches)
    };
    // the mesh is held to the faces of the CAD model, or to the triangles
    let source_name = if step.is_some() { "CAD faces" } else { "STL" };
    let Some(spec) = &plan.volume_scaffold else {
        return Err(invalid(
            "the partition has no volume_scaffold; kofl mesh writes one from the settings",
        ));
    };
    let mesh = {
        let limit = spec.max_relative_geometry_error;
        if !limit.is_finite() || !(0.0..1.0).contains(&limit) {
            return Err(invalid("invalid scaffold geometry error limit"));
        }
        let shell_configs: &[ShellConfig] = match &domain_surfaces {
            Some(ds) => &ds.shells,
            None if scaffold_shells => &plan.shells,
            None => &[],
        };
        let zone_input = match &domain_surfaces {
            Some(ds) => (!ds.regions.is_empty()).then_some((&ds.revolved, ds.regions.as_slice())),
            None => plan.zones.as_ref().map(|z| (z, zone_regions.as_slice())),
        };
        let (input, built, hex, shell_surfaces) = load_scaffold(
            &surface,
            &patches,
            spec,
            steps.iter().sum(),
            shell_configs,
            zone_input,
            stored_marks.as_ref(),
            step.as_ref().map(|input| ExactWall {
                input,
                patches: &full_patches,
                names: &names,
                moved: &cut_ids,
                exact: &full_aim,
                swept: &swept_solids,
                planned: &swept_plan,
            }),
            shortened_aim,
        )?;
        lap("scaffold");
        let deviation = match &step {
            Some(x) if cut_ids.is_empty() => exact_wall_deviation(x, &input),
            // the openings stand inside the model now: the way back is
            // measured from the moved surface
            Some(x) => {
                let [_, back] = wall_deviation(&surface, &patches, &input);
                [to_exact_walls(x, &input, &cut_ids), back]
            }
            None => wall_deviation(&surface, &patches, &input),
        };
        lap("wall deviation");
        // the shells' two sides become boundary faces (patches without
        // layers: the wall layers run into a shell as into a no_layers wall)
        let inner_surfaces = match (joined, &domain_surfaces) {
            (Some(_), Some(ds)) => ds.len(),
            _ => shell_surfaces.len() + zone_input.map_or(0, |(z, _)| z.rotors.len()),
        };
        let sides: Vec<(usize, usize)> = (0..inner_surfaces)
            .map(|k| {
                (
                    stl_patches + 1 + 2 * k + duct::SLIP,
                    stl_patches + 2 + 2 * k + duct::SLIP,
                )
            })
            .collect();
        // several regions: the flood names the region on each side of
        // every contact and takes the layers off the walls of the solids
        let mut input = input;
        if let (Some(d), Some(ds)) = (domains, &domain_surfaces) {
            let taken: Vec<String> = names[..stl_patches]
                .iter()
                .map(|(n, _)| n.clone())
                .collect();
            let labels = match joined {
                Some(j) => {
                    // an inner triangle's normal points into the second
                    // region of its pair
                    let known: Vec<(usize, usize)> = j.pairs.iter().map(|&(a, b)| (b, a)).collect();
                    crate::domains::label_known(&mut input, d, ds, &taken, &known)?
                }
                None => crate::domains::label(&mut input, d, ds, &taken)?,
            };
            for (k, (front, back)) in labels.names.iter().enumerate() {
                names[stl_patches + 2 * k].0 = front.clone();
                names[stl_patches + 2 * k + 1].0 = back.clone();
            }
            domain_labels = Some(labels);
            lap("regions");
        }
        // MD-13: the side of a fluid against a solid is a wall with layers
        let sides: Vec<(usize, usize)> = match &domain_labels {
            Some(l) => sides
                .iter()
                .zip(&l.layered)
                .map(|(&(a, b), &(la, lb))| {
                    (
                        if la { a - duct::SLIP } else { a },
                        if lb { b - duct::SLIP } else { b },
                    )
                })
                .collect(),
            None => sides,
        };
        let (mut input, crack) = duct::crack_shells(input, &sides).map_err(validated)?;
        // MD-24: the swept solids leave the scaffold; their prism columns
        // come back after the cells of the others are made
        let swept_regions: std::collections::HashSet<usize> =
            (swept_plan.borrow().solids.iter().map(|s| s.region)).collect();
        if let Some(l) = &domain_labels {
            crate::swept_cells::prune(&mut input, &l.tet_region, &swept_regions);
            // a cell beside a swept solid shares its faces on it with one
            // prism: the check of the cells as exported joins them
            for (k, side) in crate::swept_cells::neighbour_sides(&swept_plan.borrow()) {
                if let Some(&(front, back)) = sides.get(k) {
                    input.joined.insert(if side == 0 { front } else { back });
                }
            }
        }
        if let (Some(d), Some(l)) = (domains, &domain_labels) {
            // a solid's side of a contact stays where it is: only the two
            // sides of a contact between fluids move as one
            let mut together = vec![false; input.points.len()];
            for (t, tag) in &input.boundary {
                if sides
                    .iter()
                    .enumerate()
                    .any(|(k, s)| (s.0 == *tag || s.1 == *tag) && l.moves_as_one(k, d))
                {
                    for &v in t {
                        together[v] = true;
                    }
                }
            }
            input.twins.retain(|&(c, o)| together[c] && together[o]);
            // a solid's side of a contact never moves
            let solid = |r: usize| d.regions[r].kind == Some(mesh_io::handoff::ZoneKind::Solid);
            input.passive_sides = sides
                .iter()
                .zip(&l.sides)
                .flat_map(|(&(a, b), &(ra, rb))| [solid(ra).then_some(a), solid(rb).then_some(b)])
                .flatten()
                .collect();
        }
        // the interface sides are welded after the build: each split part
        // keeps its faces on them as one disk
        if plan
            .zones
            .as_ref()
            .is_some_and(|z| z.interface == crate::zones::InterfaceMode::Internal)
        {
            input.weld_sides = sides[shell_surfaces.len()..]
                .iter()
                .flat_map(|&(a, b)| [a, b])
                .collect();
        }
        if domains.is_some_and(|d| d.interface == crate::zones::InterfaceMode::Internal) {
            // a contact with a swept solid has one side in the scaffold
            let both = |k: usize| {
                domain_labels.as_ref().is_none_or(|l| {
                    l.sides.get(k).is_none_or(|&(a, b)| {
                        !swept_regions.contains(&a) && !swept_regions.contains(&b)
                    })
                })
            };
            // a contact between two solids keeps its edges: see
            // `Scaffold::crease_sides`
            if let (Some(d), Some(l)) = (domains, &domain_labels) {
                let solid = |r: usize| d.regions[r].kind == Some(mesh_io::handoff::ZoneKind::Solid);
                input.crease_sides = (sides.iter().zip(&l.sides).enumerate())
                    .filter(|&(k, (_, &(ra, rb)))| both(k) && solid(ra) && solid(rb))
                    .flat_map(|(_, (&(a, b), _))| [a, b])
                    .collect();
            }
            input.weld_sides = (sides.iter().enumerate())
                .filter(|&(k, _)| both(k))
                .flat_map(|(_, &(a, b))| [a, b])
                .collect();
        }
        shell_report = shell_surfaces
            .iter()
            .enumerate()
            .filter(|_| domains.is_none())
            .map(|(k, st)| {
                let s = &plan.shells[k];
                let sizes = s.sizes(&spec.build, surface.bounds().min(), surface.bounds().max())?;
                Ok((s.clone(), *st, crack, Some(sizes)))
            })
            .collect::<Result<_, EngineError>>()?;
        if let Some(max) = spec.max_wall_deviation {
            if !max.is_finite() || max <= 0.0 {
                return Err(invalid("invalid wall deviation limit"));
            }
            // FE-03: the wall goes over relaxed lines and cuts their
            // corners by up to half an edge, so with feature_lines the
            // limit is half the largest wall spacing
            let max = if spec.build.feature_lines || stored_marks.is_some() {
                max.max(0.5 * spec.build.max_size)
            } else {
                max
            };
            if deviation[0].max(deviation[1]) > max {
                return Err(validated(format!(
                    "scaffold wall deviates from the STL by {:.4} (limit {max})",
                    deviation[0].max(deviation[1])
                )));
            }
        }
        grading_field = spec
            .build
            .grading
            .as_ref()
            .map(|g| g.field(&spec.build))
            .transpose()?;
        let mut report = json!({
            "source": "rust_remesh_delaunay_v1",
            "build": built,
            "wall_deviation": {"max_scaffold_to_stl": deviation[0], "max_stl_to_scaffold": deviation[1], "measured_against": if step.is_some() { "the exact STEP faces" } else { "the STL facets" }},
        });
        if let Some(step) = &step {
            report["step"] = step.report();
        }
        scaffold_report = Some(report);
        input.plain_growth = spec.plain_layer_growth;
        input.keep_first_layers = spec.keep_first_layers;
        if let Some(above) = spec.merge_cells_above {
            if spec.core == CoreKind::Voronoi {
                return Err(invalid(
                    "advanced.merge_cells_above works with the median dual and hex cores, not with mesher.core voronoi",
                ));
            }
            input.merge_above = Some(above);
        }
        let retry_input = input.clone();
        let (mesh, shell) = match spec.core {
            // (the cut left right after the input was read)
            CoreKind::HexCut => return Err(invalid("mesher.core hex_cut has no scaffold")),
            CoreKind::MedianDual => duct::build_volume_dual(input, &steps).map_err(validated)?,
            CoreKind::HexCore => {
                let core = hex
                    .as_ref()
                    .ok_or_else(|| invalid("the hex core was not built"))?;
                duct::build_volume_dual_hex(input, &steps, core).map_err(validated)?
            }
            CoreKind::Voronoi => {
                let lloyd_iterations = spec
                    .lloyd_iterations
                    .unwrap_or(duct::DEFAULT_LLOYD_ITERATIONS);
                if lloyd_iterations > MAX_LLOYD_ITERATIONS {
                    return Err(invalid("too many Lloyd iterations"));
                }
                // The repairs at reentrant wall edges are local and can
                // miss a face on a rare site layout; FoehnCraft's own test
                // (one face per cell pair, S·d > 0) decides, and a failed
                // layout is rebuilt with one more Lloyd iteration.
                let mut input = Some(input);
                let mut attempt = 0;
                loop {
                    let scaffold = match input.take() {
                        Some(s) => s,
                        None => retry_input.clone(),
                    };
                    let (mesh, shell, mut stats) = duct::build_voronoi_core(
                        scaffold,
                        &steps,
                        duct::VoronoiOptions {
                            lloyd_iterations: lloyd_iterations + attempt,
                            wall_join: match spec.wall_join {
                                WallJoinKind::Columns => duct::WallJoin::Columns,
                                WallJoinKind::SplitCap => duct::WallJoin::SplitCap,
                            },
                        },
                    )
                    .map_err(validated)?;
                    let valid =
                        mesh_io::duct::handoff(&mesh).is_ok_and(|h| h.inverted_faces() == 0);
                    if valid || attempt == VORONOI_RETRIES {
                        stats.retries = attempt;
                        voronoi = Some(stats);
                        break (mesh, shell);
                    }
                    attempt += 1;
                }
            }
        };
        lap("core, layers and checks");
        let mut mesh = mesh;
        unmark_slip(&mut mesh, names.len());
        // MD-24: the prism columns of the swept solids
        let mut swept_volume = 0.0;
        if !swept_plan.borrow().solids.is_empty() {
            let built = crate::swept_cells::append(
                &mut mesh,
                &swept_plan.borrow(),
                names.len(),
                &|k, s| stl_patches + 1 + 2 * k + s,
                &duct::patch_index,
            )
            .map_err(validated)?;
            for b in built {
                swept_volume += b.volume;
                swept_cells.push(json!({
                    "region": domains.and_then(|d| d.regions.get(b.region)).map(|r| r.name.clone()),
                    "cells": b.cells,
                    "volume": b.volume,
                    "maximum_inner_non_orthogonality": b.maximum_non_orthogonality,
                    "inner_faces_above_70": b.faces_above_70,
                    "corners_left_flat": b.corners_left,
                    "columns_cut": b.columns_cut,
                    "cells_from_cuts": b.cells_from_cuts,
                }));
            }
            lap("swept prisms");
        }
        scaffold_volume = Some(shell.volume() + swept_volume);
        let volume_error = (shell.volume() + swept_volume) / aim.volume - 1.;
        // of an assembly every zone is held to the volume of its body
        // once its cells are measured (`check_zone_volumes`), and the
        // volume inside the outer boundary is their sum: the flat
        // triangles of the scaffold, which the wall corners of the cells
        // leave for the exact faces, miss more than the cells do
        if !zones_held && volume_error.abs() > limit {
            return Err(invalid(&format!(
                "remeshed volume differs from the {source_name} by {:.3}% (limit {:.3}%); a finer level or a smaller advanced.tolerance in the settings helps",
                100. * volume_error,
                100. * limit
            )));
        }
        if let Some((i, (a, b))) = mesh
            .measurements
            .areas
            .iter()
            .enumerate()
            .filter_map(|(i, b)| Some((i, (*aim.areas.get(&(i + 1))?, *b))))
            .find(|&(_, (a, b))| a > 0. && (b / a - 1.).abs() > limit)
        {
            return Err(invalid(&format!(
                "remeshed area of patch {:?} differs from the {source_name} by {:.3}% (limit {:.3}%); a finer level or a smaller advanced.tolerance in the settings helps",
                names[i].0,
                100. * (b / a - 1.),
                100. * limit
            )));
        }
        for tag in 1..duct::WALL {
            // the opening's mean plane: the plane it was laid flat on
            // when the STL has it a hair out of plane (`flatten_caps`)
            let mut normal = mesh_core::geometry::Vec3::ZERO;
            let mut origin = mesh_core::geometry::Vec3::ZERO;
            let mut area = 0.0;
            for (f, _) in surface
                .facets()
                .iter()
                .zip(&patches)
                .filter(|(_, p)| **p == tag)
            {
                let [a, b, c] = f.triangle.vertices.map(|v| surface.vertices()[v]);
                let n = (b - a).cross(c - a);
                normal = normal + n;
                origin = origin + (a + b + c) * (n.length() / 3.0);
                area += n.length();
            }
            if area <= 0.0 || normal.length() <= 0.0 {
                continue; // no cap: the opening is flush and layered
            }
            let normal = normal / normal.length();
            let origin = origin / area;
            let id = tag.to_string();
            for face in shell
                .facets()
                .iter()
                .filter(|f| shell.patch_names()[f.triangle.patch.0] == id)
            {
                // f32 STL: a tilted cap is planar to the coordinate rounding
                if face.plane.normal().dot(normal) < 1. - 1e-6
                    || face
                        .triangle
                        .vertices
                        .iter()
                        .any(|&v| (shell.vertices()[v] - origin).dot(normal).abs() > scale * 1e-6)
                {
                    return Err(invalid(
                        "scaffold opening differs from STL port plane or winding",
                    ));
                }
            }
        }
        if !yield_planes.is_empty() {
            let shell_patches: Vec<usize> = shell
                .facets()
                .iter()
                .map(|f| {
                    shell.patch_names()[f.triangle.patch.0]
                        .parse::<usize>()
                        .map(duct::patch_index)
                        .unwrap_or(0)
                })
                .collect();
            let full = duct::extrude_yielding(
                &mut mesh,
                &shell,
                &shell_patches,
                &yield_planes,
                &yielding_ids,
                &steps,
            )
            .map_err(validated)?;
            scaffold_volume = Some(full.volume());
        }
        if let Some(setup) = slab_setup.as_mut().filter(|s| !s.slabs.is_empty()) {
            let wall_tolerance = plan
                .volume_scaffold
                .as_ref()
                .map_or(0.0, |s| s.build.tolerance);
            setup.stats = duct::opening_slab::extrude(
                &mut mesh,
                &setup.field,
                &setup.slabs,
                &setup.projector,
                names.len(),
                setup.layers.from_core,
            )
            .map_err(|e| {
                setup.too_thin(wall_tolerance).map_or_else(
                    || validated(e),
                    |thin| EngineError::new(ErrorCode::InvalidArguments, thin),
                )
            })?;
            let volume_error = mesh.measurements.volume / full_aim.volume - 1.;
            if volume_error.abs() > limit {
                return Err(invalid(&format!(
                    "the mesh with its opening slabs differs from the {source_name} by {:.3}% in volume (limit {:.3}%)",
                    100. * volume_error,
                    100. * limit
                )));
            }
            scaffold_volume = Some(mesh.measurements.volume);
            lap("opening slabs");
        }
        mesh
    };
    let mut mesh = mesh;
    mesh.patches = names.clone();
    unmark_slip(&mut mesh, names.len());
    // the cell zones: each side of the interface its zone, the interface
    // welded into interior faces or kept as two patches
    let mut zone_tags = Vec::new();
    let split = match (&plan.zones, domains, &domain_labels) {
        (Some(z), _, _) => {
            let first = stl_patches + 2 * plan.shells.len();
            let sides: Vec<(usize, usize)> = (0..z.rotors.len())
                .map(|k| (first + 1 + 2 * k, first + 2 + 2 * k))
                .collect();
            Some(crate::zones::split(&mut mesh, z, &zone_regions, &sides)?)
        }
        (None, Some(d), Some(labels)) => {
            let sides: Vec<(usize, usize)> = (0..labels.sides.len())
                .map(|k| (stl_patches + 1 + 2 * k, stl_patches + 2 + 2 * k))
                .collect();
            let (split, tags) = crate::domains::split(&mut mesh, d, labels, &sides)?;
            zone_tags = tags;
            Some(split)
        }
        _ => None,
    };
    lap("zones");
    // the cells keep the numbers of their points in 32 bits
    if mesh.points.len() > duct::MOST_POINTS {
        return Err(EngineError::new(
            ErrorCode::ValidationFailed,
            format!(
                "the mesh has {} points, more than the {} its cells can number",
                mesh.points.len(),
                duct::MOST_POINTS
            ),
        ));
    }
    let shells = if scaffold_shells {
        scaffold_shell_report(&mesh, stl_patches, &shell_report)
    } else {
        // the exact cut of the finished cells (Voronoi and hex cores)
        imprint_shells(&mut mesh, &plan.shells)?
    };
    let unlayered: Vec<usize> = patches
        .iter()
        .filter(|&&p| duct::is_slip(p))
        .map(|&p| duct::patch_index(p))
        .filter(|id| !yielding_ids.contains(id))
        .collect();
    // the report names the areas of the full STL, also when yielding walls
    // were built on a shortened domain
    let mut source_areas = vec![0.; names.len()];
    let full_scale = full_source.bounds().extent().max_abs_component();
    for (f, &tag) in full_source.facets().iter().zip(&full_patches) {
        source_areas[duct::patch_index(tag) - 1] += f.normalized_area * full_scale * full_scale;
    }
    let m = &mesh.measurements;
    // the walls of the STL; shells are reported on their own
    let walls_of = |a: &[f64]| a.iter().take(stl_patches).skip(duct::WALL - 1).sum::<f64>();
    let patch_list: Vec<Value> = names
        .iter()
        .enumerate()
        .filter(|&(i, _)| source_areas.get(i).is_some_and(|&a| a > 0.) || i >= stl_patches)
        .map(|(i, (name, role))| {
            // a contact's side grows layers where a fluid meets a solid
            let contact_layers = i >= stl_patches
                && domain_labels.as_ref().is_some_and(|l| {
                    let k = (i - stl_patches) / 2;
                    l.layered
                        .get(k)
                        .is_some_and(|&(a, b)| if (i - stl_patches) % 2 == 0 { a } else { b })
                });
            let solid_only = domain_labels
                .as_ref()
                .is_some_and(|l| l.solid_only.contains(&(i + 1)));
            json!({"id": i + 1, "name": name, "role": role,
                   "layered": contact_layers
                       || (duct::is_wall(i + 1) && !unlayered.contains(&(i + 1)) && i < stl_patches && !solid_only),
                   "stl_area": source_areas.get(i).copied().unwrap_or(0.), "area": m.areas.get(i).copied().unwrap_or(0.)})
        })
        .collect();
    let mut tetrahedra = 0;
    let mut prisms = 0;
    let mut polyhedra = 0;
    // wall layer cells written as polyhedra: polygon prisms, wall columns
    let mut layer_polyhedra = 0;
    let mut face_range = [usize::MAX, 0];
    for cell in &mesh.cells {
        match &cell.element {
            duct::Element::Tet(_) => tetrahedra += 1,
            duct::Element::Wedge(_) => prisms += 1,
            duct::Element::Polyhedron(p) => {
                polyhedra += 1;
                layer_polyhedra += usize::from(cell.layer > 0);
                face_range[0] = face_range[0].min(p.faces.len());
                face_range[1] = face_range[1].max(p.faces.len());
            }
        }
    }
    let grading = grading_field
        .as_ref()
        .map(|field| grading_evidence(field, &mesh));
    let report = json!({
        "schema_version": 1,
        "grading": grading,
        "shells": shells,
        "zones": split.as_ref().filter(|_| domains.is_none()).map(|s| &s.report),
        "domains": split.as_ref().filter(|_| domains.is_some()).map(|s| &s.report),
        "swept_cells": (!swept_cells.is_empty()).then_some(&swept_cells),
        "algorithm": if voronoi.is_some() {"volume_clipped_voronoi_cvt_v1"} else if spec.core == CoreKind::HexCore {"volume_hex_core_v1"} else {"volume_median_dual_v2"},
        "source_sha256": source_digest,
        "config_sha256": digest(&(patch_map, plan))?,
        "scaffold_volume": scaffold_volume,
        "scaffold": scaffold_report,
        "stl_patch_areas": {"inlet":source_areas[0],"outlet":source_areas[1],"walls":walls_of(&source_areas)},
        "patches": patch_list,
        "source_facets": full_source.facets().len(),
        "capped_gaps": capped_gaps,
        "tetrahedra": tetrahedra,
        "polyhedra": polyhedra,
        "layer_polyhedra": layer_polyhedra,
        "core_sphericity": m.core_sphericity.map(|[min,p05,median]| json!({"minimum":min,"p05":p05,"median":median})),
        "merged_cells": m.merge.as_ref().map(|s| json!({
            "above_deg": s.above,
            "merges": s.merged,
            "cells_removed": s.removed,
            "faces_above": {"before": s.faces_above[0], "after": s.faces_above[1]},
            "worst_deg": {"before": s.worst[0], "after": s.worst[1]},
            "refused": s.refused,
            "between_layer_cells": s.between_layer_cells,
            "most_cells_per_merge": duct::MAX_MERGED_PARTS,
            "worst_left": s.left.iter().map(|(at, deg)| json!({"at": at, "deg": deg})).collect::<Vec<_>>(),
        })),
        "wall_corners": m.wall_corners.as_ref().map(|c| json!({
            "points_moved": c.points_moved,
            "put_back": c.put_back,
            "given_up": c.given_up,
        })),
        "polyhedron_face_range": (polyhedra > 0).then_some(face_range),
        "prism_core_faces":m.prism_core_faces,
        "prisms": prisms,
        "source_volume": full_source.volume(),
        "volume": m.volume,
        "minimum_cell_volume": m.minimum_volume,
        "minimum_tet_mean_ratio": (tetrahedra > 0).then_some(m.minimum_tet_mean_ratio),
        "tetrahedra_below_mean_ratio_0_1": m.tetrahedra_below_mean_ratio_0_1,
        "minimum_wedge_jacobian": m.minimum_wedge_jacobian,
        "minimum_kernel_clearance": m.minimum_kernel_clearance,
        "patch_areas": {"inlet": m.areas[0], "outlet": m.areas[1], "walls": walls_of(&m.areas)},
        "port_areas_by_layer": {"inlet": m.port_layer_areas[0], "outlet": m.port_layer_areas[1]},
        "thicknesses": steps,
        "normal_thickness_ranges": m.normal_thickness_ranges,
        "voronoi_core": voronoi.as_ref().map(voronoi_json),
        "opening_slabs": slab_setup.as_ref().map(|s| s.report(&names)),
        "generation_seconds": start.elapsed().as_secs_f64()
    });
    let mut report = report;
    if let Some(g) = &m.growth {
        report["layer_growth"] = growth_json(g, &m.solver_rules.layer_faces);
    }
    if extra.units != Units::Metres {
        report["units"] = units_report(extra.units);
    }
    let line_points = report["scaffold"]["build"]["feature_lines"]
        .as_object_mut()
        .and_then(|o| o.remove("line_points"));
    let line_points = line_points.map_or(Vec::new(), |v| crate::run_report::lines_from_json(&v));
    let line_follow = report["scaffold"]["build"]["feature_lines"]["line_follow"].as_f64();
    let line_reach = report["scaffold"]["build"]["feature_lines"]["line_reach"].as_f64();
    if let Some(o) = report["scaffold"]["build"]["feature_lines"].as_object_mut() {
        o.remove("line_follow");
        o.remove("line_reach");
    }
    let report_json = serde_json::to_vec_pretty(&report)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    lap("report");
    let generator = report["algorithm"].as_str().unwrap_or("duct").to_string();
    // each file goes to disk as it is written, hashed on the way; the
    // volume, Gmsh and patch files are written side by side while the
    // hand-off mesh is built
    let fail = crate::handoff::stream_error;
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    // the layer of every cell, for the run report: the cells themselves
    // may go into the hand-off below
    let cell_layers: Vec<usize> = mesh.cells.iter().map(|c| c.layer).collect();
    let report_bytes = &report_json;
    let metres = extra.units.metres();
    let (handoff, written) = if extra.paraview || extra.gmsh {
        let mesh_ref = &mesh;
        // the viewer files are in metres too
        let in_metres = (extra.units != Units::Metres).then(|| {
            let mut m = mesh.clone();
            m.scale(metres);
            m
        });
        let viewed = in_metres.as_ref().unwrap_or(&mesh);
        let mut files: Vec<(&str, mesh_io::Content<'_>)> = Vec::new();
        if extra.paraview {
            files.push((
                "volume.vtu",
                Box::new(move |w: &mut dyn std::io::Write| mesh_io::duct::volume(viewed, w)),
            ));
        }
        if extra.gmsh {
            files.push((
                "mesh.msh",
                Box::new(move |w: &mut dyn std::io::Write| {
                    mesh_io::duct::gmsh(viewed, mesh_io::GmshVersion::V4_1, w)
                }),
            ));
        }
        if extra.paraview {
            files.push((
                "mesh.vtm",
                Box::new(|w: &mut dyn std::io::Write| w.write_all(mesh_io::viewer::MULTIBLOCK)),
            ));
            for (i, file) in ["inlet.vtu", "outlet.vtu", "walls.vtu"]
                .into_iter()
                .enumerate()
            {
                files.push((
                    file,
                    Box::new(move |w: &mut dyn std::io::Write| {
                        mesh_io::duct::patch(viewed, i + 1, w)
                    }),
                ));
            }
        }
        files.push((
            "report.json",
            Box::new(move |w: &mut dyn std::io::Write| w.write_all(report_bytes)),
        ));
        std::thread::scope(|scope| {
            let handoff = scope.spawn(|| match &split {
                Some(s) => {
                    mesh_io::duct::handoff_zoned(mesh_ref, Some(&s.cell_zone), s.zones.clone())
                }
                None => mesh_io::duct::handoff(mesh_ref),
            });
            let written = bundle.stream_all(files);
            (handoff.join(), written)
        })
    } else {
        // Nothing else reads the mesh: the faces of its cells move into
        // the hand-off. A copy of them, as the branch above needs, is as
        // much memory again as the mesh.
        let written = bundle.stream_all(vec![(
            "report.json",
            Box::new(move |w: &mut dyn std::io::Write| w.write_all(report_bytes))
                as mesh_io::Content<'_>,
        )]);
        let handoff = match &split {
            Some(s) => mesh_io::duct::into_handoff_zoned(mesh, Some(&s.cell_zone), s.zones.clone()),
            None => mesh_io::duct::into_handoff(mesh),
        };
        (Ok(handoff), written)
    };
    // the mesh's own error first, then the file system's
    let mut handoff = handoff
        .map_err(|_| crate::handoff::export_error("the hand-off worker stopped"))?
        .map_err(crate::handoff::export_error)?;
    written.map_err(fail)?;
    if let (Some(d), Some(labels), Some(s)) = (domains, &domain_labels, &split) {
        // MD-07: kind and material tag of every zone; MD-14: the faces
        // between two zones are exactly the contacts
        handoff.zone_tags = zone_tags;
        let found: Vec<(String, String, usize, f64)> = handoff
            .contacts()
            .into_iter()
            .map(|c| {
                let [a, b] = c.zones;
                (a, b, c.faces, c.area)
            })
            .collect();
        crate::domains::check_contacts(d, labels, &s.report, &found)?;
        // MD-14: and every zone holds the volume of its body
        if !full_aim.regions.is_empty() {
            let limit =
                (plan.volume_scaffold.as_ref()).map_or(0.002, |v| v.max_relative_geometry_error);
            handoff.zone_cad_volumes.clone_from(&full_aim.regions);
            check_zone_volumes(&s.zones, &handoff.zone_volumes(), &full_aim.regions, limit)?;
        }
    } else if zones_held {
        return Err(invalid(
            "the zones of the assembly were not built, so their volumes cannot be checked against the CAD model",
        ));
    }
    lap("hand-off mesh, volume, Gmsh and patch files");
    // FE-10: the run report beside the solver mesh
    let places: Vec<crate::run_report::Place> = match &stored_marks {
        Some(m) => m
            .small
            .iter()
            .map(crate::run_report::Place::of_stored)
            .collect(),
        None => report["scaffold"]["build"]["feature_lines"]["small_features"]
            .as_array()
            .map_or(Vec::new(), |a| {
                a.iter()
                    .filter_map(crate::run_report::Place::of_report)
                    .collect()
            }),
    };
    // the hand-off keeps the cells' order unless zones renumber them
    let layers: Vec<usize> = if split.is_none() {
        cell_layers
    } else {
        Vec::new()
    };
    let run_report = crate::run_report::success(
        &mesh_io::file_digest(crate::step_input::named_by(data)),
        if stored_marks.is_some() {
            "the surface file"
        } else if report["scaffold"]["build"]["feature_lines"].is_object() {
            "automatic proposal"
        } else {
            "every edge over the feature angle"
        },
        &handoff,
        &layers,
        places,
        &line_points,
        line_follow.unwrap_or(0.0),
        line_reach.unwrap_or(0.0),
    )
    .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    // the run report above is read beside the geometry, so it has its
    // numbers; the mesh for the solver is in metres
    if extra.units != Units::Metres {
        handoff.scale(metres);
    }
    bundle
        .stream(handoff_format.file_name(), |w| {
            handoff_format.write(&handoff, &[], w)
        })
        .map_err(fail)?;
    lap("hand-off file");
    let report_name = format!(
        "{}.report.toml",
        handoff_format
            .file_name()
            .rsplit_once('.')
            .map_or(handoff_format.file_name(), |(stem, _)| stem)
    );
    bundle
        .stream(&report_name, |w| w.write_all(run_report.as_bytes()))
        .map_err(fail)?;
    lap("run report");
    let evidence = crate::handoff::evidence(&handoff, &generator, bundle.files())?;
    lap("evidence");
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    bundle.finish();
    lap("small files and finish");
    Ok(report)
}

/// The fields and plans of the opening slabs of a build.
struct SlabSetup {
    field: duct::opening_slab::FieldScaffold,
    /// The remeshed wall of the full domain and its facets' patch ids.
    wall: mesh_geometry::ClosedSurface,
    wall_patches: Vec<usize>,
    projector: duct::opening_slab::PatchProjector,
    slabs: Vec<duct::opening_slab::Slab>,
    /// Openings that keep no slab, and why.
    skipped: Vec<(usize, String)>,
    stats: Vec<duct::opening_slab::SlabStats>,
    layers: OpeningLayers,
    /// The name and the layers of each opening, by patch id.
    asked: BTreeMap<usize, (String, OnePatchLayers)>,
    seconds: f64,
}

impl SlabSetup {
    fn report(&self, names: &Patches) -> Value {
        let name = |id: usize| names.get(id - 1).map_or("", |n| n.0.as_str());
        let slabs: Vec<Value> = self
            .slabs
            .iter()
            .map(|s| {
                let id = s.potential.patch;
                let st = self.stats.iter().find(|t| t.patch == id);
                json!({
                    "name": name(id),
                    "layers": s.steps.len(),
                    "first_height": self.layers.first(&s.steps),
                    "last_height": s.steps.first().filter(|_| self.layers.from_core),
                    "growth": self.asked.get(&id).map(|(_, one)| one.growth),
                    "as_asked": self.asked.get(&id).is_some_and(|(_, one)| !one.asked.is_nothing()),
                    "opening_edge": s.potential.edge,
                    "cut_potential": s.level.cut,
                    "band_potential": s.level.band,
                    "thickness": {"minimum": s.level.thickness[0], "mean": s.level.thickness[1], "maximum": s.level.thickness[2]},
                    "thickness_ratio": s.level.ratio(),
                    "traced_thickness": st.map(|t| json!({"minimum": t.thickness[0], "maximum": t.thickness[1]})),
                    "cells": st.map_or(0, |t| t.cells),
                    "columns": st.map_or(0, |t| t.columns),
                    "columns_split": st.map_or(0, |t| t.split),
                    "potential_converged": s.potential.converged,
                })
            })
            .collect();
        let skipped: Vec<Value> = self
            .skipped
            .iter()
            .map(|(id, why)| json!({"name": name(*id), "reason": why}))
            .collect();
        json!({
            "layers": self.layers.layers,
            "growth": self.layers.growth,
            "first_at": if self.layers.from_core { "polyhedra" } else { "opening" },
            "max_thickness_ratio": self.layers.max_thickness_ratio,
            "field_scaffold_mean_edge": self.field.h(),
            "field_seconds": self.seconds,
            "slabs": slabs,
            "skipped": skipped,
        })
    }
}

/// The opening slabs of a build (`opening_layers`): one harmonic potential
/// per inlet or outlet without wall layers, on a scaffold of the full
/// domain, and the level of each slab. `None` when the partition asks for
/// none.
fn opening_slabs(
    surface: &mesh_geometry::ClosedSurface,
    patches: &[usize],
    names: &Patches,
    plan: &Partition,
    steps: &[f64],
    step: Option<ExactWall<'_>>,
) -> Result<Option<SlabSetup>, EngineError> {
    use duct::opening_slab::{FieldScaffold, PatchProjector, Slab};
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    let Some(layers) = plan.opening_layers.clone().filter(OpeningLayers::any) else {
        return Ok(None);
    };
    let sound = |one: &OnePatchLayers| {
        one.growth.is_finite()
            && one.growth > 0.0
            && one.thickness.is_none_or(|t| t.is_finite() && t > 0.0)
            && one.layers <= MAX_OPENING_LAYERS
    };
    if !(layers.max_thickness_ratio.is_finite() && layers.max_thickness_ratio >= 1.0)
        || !sound(&layers.of(""))
        || !layers.patches.values().all(sound)
    {
        return Err(invalid(&format!(
            "opening_layers needs 1 to {MAX_OPENING_LAYERS} layers, a positive growth and thickness and a thickness ratio of at least 1"
        )));
    }
    let Some(spec) = plan
        .volume_scaffold
        .as_ref()
        .filter(|s| matches!(s.core, CoreKind::MedianDual))
    else {
        return Err(invalid(
            "opening layers need the polyhedral mesher with the median dual core",
        ));
    };
    if !plan.layers_yield.is_empty() || !plan.shells.is_empty() {
        return Err(invalid(
            "opening_layers with layers_yield or shells in one build is not supported yet",
        ));
    }
    let start = Instant::now();
    let openings: Vec<usize> = (1..=names.len())
        .filter(|&id| {
            matches!(names[id - 1].1.as_str(), "inlet" | "outlet")
                && patches.contains(&(id + duct::SLIP))
        })
        .collect();
    if plan.zones.is_some() || plan.domains.is_some() {
        if openings.is_empty() {
            return Ok(None);
        }
        return Err(invalid(
            "opening layers with zones or domains in one build are not supported yet; set layers.openings.count to 0",
        ));
    }
    let mut projector = PatchProjector::new(surface, patches);
    if let Some(x) = step {
        projector = projector.on_rails(rails(x, &openings, spec.build.min_size)?, x.input.size());
    }
    let mut skipped = Vec::new();
    if openings.len() < 2 {
        if let Some(&id) = openings
            .iter()
            .find(|&&id| layers.refuses(&layers.of(&names[id - 1].0)))
        {
            return Err(EngineError::new(
                ErrorCode::InvalidArguments,
                format!(
                    "layers.openings: the layers at {} follow the flow to a second opening, and the part has only this one; set layers.openings.count to 0",
                    names[id - 1].0
                ),
            ));
        }
        for &id in &openings {
            skipped.push((
                id,
                "an opening slab needs a second opening for its potential".to_string(),
            ));
        }
    }
    let (scaffold, _, _, _) = load_scaffold(
        surface,
        patches,
        spec,
        steps.iter().sum(),
        &[],
        None,
        None,
        step,
        None,
    )?;
    let tags: Vec<usize> = scaffold.boundary.iter().map(|&(_, t)| t).collect();
    let (wall, wall_patches) = duct::opening_slab::boundary_surface(
        &scaffold.points,
        &scaffold.boundary,
        &["walls".to_string()],
    )
    .map_err(|e| invalid(&format!("opening slab: {e}")))?;
    let field = FieldScaffold::new(scaffold.points, scaffold.tetrahedra, &scaffold.boundary)
        .map_err(|e| invalid(&format!("opening slab field: {e}")))?;
    let mut slabs = Vec::new();
    let mut asked = BTreeMap::new();
    let mut too_thick = Vec::new();
    if openings.len() >= 2 {
        for &id in &openings {
            let one = layers.of(&names[id - 1].0);
            if one.layers == 0 {
                continue;
            }
            let others: Vec<usize> = openings.iter().copied().filter(|&o| o != id).collect();
            let potential = field
                .potential(&tags, id, &others)
                .map_err(|e| invalid(&format!("opening slab potential: {e}")))?;
            let first = one.thickness.unwrap_or(potential.edge);
            // a flat opening does without a slab, a curved one cannot
            let thinner = curved_slip_patch(surface, patches, &others) == Some(id);
            match fit_slab(
                &field, &projector, &layers, &one, &potential, first, thinner,
            ) {
                Ok((level, steps)) => slabs.push(Slab {
                    potential,
                    level,
                    steps,
                }),
                Err(e) if layers.refuses(&one) => {
                    too_thick.push((id, one.clone(), potential, first, e));
                }
                Err(e) => skipped.push((id, e)),
            }
            asked.insert(id, (names[id - 1].0.clone(), one));
        }
    }
    // every opening without the room is told at once, each with what fits
    // beside the slabs of the others
    let mut no_rooms = Vec::new();
    let mut beside = slabs.clone();
    for (id, one, potential, first, why) in too_thick {
        let slab = |first: f64| slab_of(&field, &projector, &layers, &one, &potential, first);
        let fits = |first: f64| {
            slab(first).is_some_and(|slab| {
                let mut all = beside.clone();
                all.push(slab);
                duct::opening_slab::shorten(&wall, &wall_patches, &field, &all, &projector).is_ok()
            })
        };
        let (message, fit) = no_room(&names[id - 1].0, &one, first, &why, &fits);
        no_rooms.push(message);
        beside.extend(fit.and_then(slab));
    }
    match no_rooms.as_slice() {
        [] => {}
        [one] => return Err(EngineError::new(ErrorCode::InvalidArguments, one)),
        all => {
            return Err(EngineError::new(
                ErrorCode::InvalidArguments,
                format!(
                    "{} openings have no room for their layers:\n- {}",
                    all.len(),
                    all.join("\n- ")
                ),
            ));
        }
    }
    Ok(Some(SlabSetup {
        field,
        wall,
        wall_patches,
        projector,
        slabs,
        skipped,
        stats: Vec::new(),
        layers,
        asked,
        seconds: start.elapsed().as_secs_f64(),
    }))
}

/// The least height of the first opening layer the engine goes down to by
/// itself where the usual one does not fit, as a part of the opening's cell
/// size.
const THINNEST_OPENING_LAYER: f64 = 0.2;

/// The level and the layer heights of the slab of one opening with a first
/// layer of height `first`; with `thinner` half of it and so on where there
/// is no room for it and the height was not set.
fn fit_slab(
    field: &duct::opening_slab::FieldScaffold,
    projector: &duct::opening_slab::PatchProjector,
    layers: &OpeningLayers,
    one: &OnePatchLayers,
    potential: &duct::opening_slab::OpeningPotential,
    first: f64,
    thinner: bool,
) -> Result<(duct::opening_slab::SlabLevel, Vec<f64>), String> {
    let least = if thinner && one.thickness.is_none() && !one.asked.thickness {
        THINNEST_OPENING_LAYER * potential.edge
    } else {
        first
    };
    let mut first = first;
    let mut why: Option<String> = None;
    loop {
        let steps = layers.steps(one, first);
        let e = match field.level(potential, steps.iter().sum(), projector) {
            Ok(level) if level.ratio() <= layers.max_thickness_ratio => return Ok((level, steps)),
            Ok(level) => {
                return Err(format!(
                    "the slab is {:.2} times thicker at its thickest than at its thinnest (limit {:.2}); the opening keeps no slab",
                    level.ratio(),
                    layers.max_thickness_ratio
                ));
            }
            Err(e) => e,
        };
        // the reason of the usual height is the one to tell
        let e = why.take().unwrap_or(e);
        first *= 0.5;
        if first < least {
            return Err(e);
        }
        why = Some(e);
    }
}

/// The slab of an opening with a first layer of height `first`, where its
/// level exists and is even enough.
fn slab_of(
    field: &duct::opening_slab::FieldScaffold,
    projector: &duct::opening_slab::PatchProjector,
    layers: &OpeningLayers,
    one: &OnePatchLayers,
    potential: &duct::opening_slab::OpeningPotential,
    first: f64,
) -> Option<duct::opening_slab::Slab> {
    let (level, steps) = fit_slab(field, projector, layers, one, potential, first, false).ok()?;
    Some(duct::opening_slab::Slab {
        potential: potential.clone(),
        level,
        steps,
    })
}

/// Why the layers asked for at an opening cannot be built, and the nearest
/// values that can: fewer layers, or a smaller first height. `fits` tells
/// whether an opening has room for a slab whose first layer has a height;
/// only the thickness of the whole slab matters for it. Also returns that
/// first height.
fn no_room(
    name: &str,
    one: &OnePatchLayers,
    first: f64,
    why: &str,
    fits: &dyn Fn(f64) -> bool,
) -> (String, Option<f64>) {
    let together = |n: usize| -> f64 { (0..n).map(|i| one.growth.powi(i as i32)).sum() };
    // the largest first height of the same layers, between `fit` and `high`
    let (mut fit, mut high) = (0.0, first);
    let mut closer = 0;
    for _ in 0..ROOM_TRIES {
        let h = if fit > 0.0 {
            closer += 1;
            0.5 * (fit + high)
        } else {
            0.5 * high
        };
        // a try takes seconds
        if closer > CLOSER_TRIES {
            break;
        }
        if fits(h) {
            fit = h;
        } else {
            high = h;
        }
    }
    let mut ways = Vec::new();
    if fit > 0.0 {
        let room = fit * together(one.layers);
        if let Some(n) = (1..one.layers).rev().find(|&n| first * together(n) <= room) {
            ways.push(format!("count {n}"));
        }
        // two digits, rounded down
        let digits = 10f64.powf(1.0 - fit.log10().floor());
        ways.push(format!("first_height {}", (fit * digits).floor() / digits));
    }
    let ways = if ways.is_empty() {
        "much thinner layers do not fit either: set its count to 0".to_string()
    } else {
        format!("what fits: {}", ways.join(", or "))
    };
    // the plain case needs no number of the engine's own
    let why = if why.contains("does not fit in front of opening") {
        "behind the layers the part must go on for twice their height"
    } else {
        why
    };
    let message = format!(
        "the opening {name} has no room for {} layers with first_height {} and growth {}, {} together ({why}); {ways}",
        one.layers,
        three(first),
        one.growth,
        three(first * together(one.layers)),
    );
    (message, (fit > 0.0).then_some(fit))
}

/// A length with three digits.
fn three(v: f64) -> f64 {
    let digits = 10f64.powf(2.0 - v.abs().max(f64::MIN_POSITIVE).log10().floor());
    (v * digits).round() / digits
}

/// First layer heights at an opening below this many times the tolerance of
/// the wall can be too thin to build.
const THIN_OPENING_LAYER: f64 = 5.0;

/// How many thicknesses are tried for the message of a slab that does not
/// fit, each half of the one before until one fits, and how many between
/// that and the last one that did not.
const ROOM_TRIES: usize = 7;
const CLOSER_TRIES: usize = 2;

impl SlabSetup {
    /// What to say of layers that could not be filled in and were asked for
    /// about as thin as the wall is followed: the way to the opening is then
    /// lost in the deviation of the wall. `None` where they are thicker.
    fn too_thin(&self, tolerance: f64) -> Option<String> {
        let (name, first) = self
            .asked
            .values()
            .filter_map(|(name, one)| Some((name, one.thickness?)))
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        (first < THIN_OPENING_LAYER * tolerance).then(|| {
            format!(
                "the first layer at the opening {name} is too thin with first_height {first}: the wall is followed to {tolerance} (advanced.tolerance), and the layers must stand clear of that; try first_height {} or more",
                three((THIN_OPENING_LAYER * tolerance).max(1.5 * first))
            )
        })
    }

    /// The wall with every slab's opening moved in to its cut and the
    /// vertices moved for each; `None` without a slab. A slab that does not
    /// fit (its band reaches a corner or another slab) is made half as
    /// thick, then left out with the reason, unless the height was set.
    fn shorten(
        &mut self,
    ) -> Result<Option<(mesh_geometry::ClosedSurface, Vec<usize>)>, EngineError> {
        while !self.slabs.is_empty() {
            let e = match duct::opening_slab::shorten(
                &self.wall,
                &self.wall_patches,
                &self.field,
                &self.slabs,
                &self.projector,
            ) {
                Ok(done) => return Ok(Some(done)),
                Err(e) => e,
            };
            let Some(k) = e.slab else {
                return Err(EngineError::new(ErrorCode::InvalidDomain, e.why));
            };
            let slab = &self.slabs[k];
            let Some((name, one)) = self.asked.get(&slab.potential.patch).cloned() else {
                return Err(EngineError::new(ErrorCode::InvalidDomain, e.why));
            };
            // the slabs that stay as they are leave this one its room
            let refuse = |why: &str| {
                let fits = |first: f64| {
                    let mut slabs = self.slabs.clone();
                    slab_of(
                        &self.field,
                        &self.projector,
                        &self.layers,
                        &one,
                        &slab.potential,
                        first,
                    )
                    .is_some_and(|slab| {
                        slabs[k] = slab;
                        duct::opening_slab::shorten(
                            &self.wall,
                            &self.wall_patches,
                            &self.field,
                            &slabs,
                            &self.projector,
                        )
                        .is_ok()
                    })
                };
                let first = one.thickness.unwrap_or(slab.potential.edge);
                EngineError::new(
                    ErrorCode::InvalidArguments,
                    no_room(&name, &one, first, why, &fits).0,
                )
            };
            if one.thickness.is_some() || one.asked.thickness {
                return Err(if self.layers.refuses(&one) {
                    refuse(&e.why)
                } else {
                    EngineError::new(ErrorCode::InvalidDomain, e.why)
                });
            }
            let first = 0.5 * self.layers.first(&slab.steps);
            let thinner = if first < THINNEST_OPENING_LAYER * slab.potential.edge {
                Err(e.why)
            } else {
                fit_slab(
                    &self.field,
                    &self.projector,
                    &self.layers,
                    &one,
                    &slab.potential,
                    first,
                    true,
                )
            };
            match thinner {
                Ok((level, steps)) => {
                    self.slabs[k].level = level;
                    self.slabs[k].steps = steps;
                }
                Err(why) if self.layers.refuses(&one) => return Err(refuse(&why)),
                Err(why) => {
                    let slab = self.slabs.remove(k);
                    self.skipped.push((slab.potential.patch, why));
                }
            }
        }
        Ok(None)
    }
}

/// Most layers of an opening slab.
pub(crate) const MAX_OPENING_LAYERS: usize = 50;

/// The polyhedral mesh (median dual with wall layers) of a closed surface
/// built in memory: patch ids 1 and 2 are planar caps, 3 and up walls. The
/// region behind the cuts of a sweep fill comes this way (MD-25). Returns
/// the mesh, the scaffold's wall and the build report.
pub(crate) fn mesh_surface(
    surface: &mesh_geometry::ClosedSurface,
    patches: &[usize],
    build: ScaffoldBuild,
    steps: &[f64],
    max_relative_geometry_error: f64,
    max_wall_deviation: Option<f64>,
) -> Result<(duct::DuctMesh, mesh_geometry::ClosedSurface, Value), EngineError> {
    let validated = |e: String| EngineError::new(ErrorCode::ValidationFailed, e);
    let spec = ScaffoldConfig {
        build,
        max_relative_geometry_error,
        max_wall_deviation,
        core: CoreKind::MedianDual,
        lloyd_iterations: None,
        wall_join: WallJoinKind::default(),
        hex_core: None,
        merge_cells_above: None,
        plain_layer_growth: false,
        keep_first_layers: 0,
        flat_wall_faces: false,
        tolerance_of: Default::default(),
    };
    let (mut input, built, _, _) = load_scaffold(
        surface,
        patches,
        &spec,
        steps.iter().sum(),
        &[],
        None,
        None,
        None,
        None,
    )?;
    // a cut's layer rows were placed by its sweep: the rims keep them
    input.fixed_rims = spec.build.fixed_caps;
    let (mesh, shell) = duct::build_volume_dual(input, steps).map_err(validated)?;
    let error = shell.volume() / surface.volume() - 1.;
    if error.abs() > max_relative_geometry_error {
        return Err(EngineError::new(
            ErrorCode::InvalidDomain,
            format!(
                "the remeshed region behind the cuts differs from its surface by {:.3}% in volume (limit {:.3}%)",
                100. * error,
                100. * max_relative_geometry_error
            ),
        ));
    }
    Ok((mesh, shell, built))
}

/// The surface and per-facet patch ids (1 inlet, 2 outlet, 3 wall) of a
/// checked STL, patch map and partition.
fn prepare(
    data: &[u8],
    patch_map: &PatchMap,
    plan: &Partition,
) -> Result<(mesh_geometry::ClosedSurface, Vec<usize>, Patches), EngineError> {
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    require_schema(plan.schema_version)?;
    if crate::surface::source_digest(data)? != plan.source_sha256 {
        return Err(invalid(
            "the partition belongs to another surface (source_sha256 differs from the input STL or surface file)",
        ));
    }
    let (surface, mut patches, names) = surface_tags(data, patch_map, &plan.no_layers)?;
    // A symmetry plane grows no layers: the wall layers run straight into
    // it, as into a wall listed under no_layers.
    let mut no_layers = plan.no_layers.clone();
    for (name, role) in &names {
        if role == "symmetry" && !no_layers.contains(name) {
            if plan.layers_yield.contains(name) {
                return Err(invalid(&format!(
                    "symmetry patch {name:?} is listed under layers_yield; a symmetry plane grows no layers"
                )));
            }
            no_layers.push(name.clone());
        }
    }
    if let Some(name) = plan.layers_yield.iter().find(|n| no_layers.contains(n)) {
        return Err(invalid(&format!(
            "patch {name:?} is listed under both no_layers and layers_yield"
        )));
    }
    for name in no_layers.iter().chain(&plan.layers_yield) {
        let ids: Vec<usize> = (1..=names.len())
            .filter(|&id| names[id - 1].0 == *name && duct::is_wall(id))
            .collect();
        if ids.is_empty() && !names.iter().any(|(n, _)| n == name) {
            return Err(invalid(&format!(
                "layers.none_on or layers.yield_on names {name}, and the part has no such patch; its patches are {}",
                names
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| patches.iter().any(|&p| duct::patch_index(p) == i + 1))
                    .map(|(_, (n, _))| n.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            )));
        }
        for p in patches.iter_mut().filter(|p| ids.contains(p)) {
            *p += duct::SLIP;
        }
    }
    // A flush opening in a wall without layers has none either.
    if !no_layers.is_empty() || !plan.layers_yield.is_empty() {
        let geometry = SurfaceGeometry::new(&surface);
        for id in duct::WALL..=names.len() {
            if names[id - 1].1 == "wall" || !patches.contains(&id) {
                continue;
            }
            let inside = geometry.edges.iter().any(|e| {
                let [f, g] = e.facets;
                (patches[f] == id && duct::is_slip(patches[g]))
                    || (patches[g] == id && duct::is_slip(patches[f]))
            });
            if inside {
                for p in patches.iter_mut().filter(|p| **p == id) {
                    *p += duct::SLIP;
                }
            }
        }
    }
    Ok((surface, patches, names))
}

/// The report entry of every shell built into the scaffold: its two
/// patches (front: the side its normal points into), the measured area of
/// each side, the shell surface and what the crack of the scaffold did.
fn scaffold_shell_report(
    mesh: &duct::DuctMesh,
    stl_patches: usize,
    shells: &[(
        ShellConfig,
        shell_surface::ShellSurfaceStats,
        duct::CrackStats,
        Option<ShellSizes>,
    )],
) -> Vec<Value> {
    let area = |id: usize| mesh.measurements.areas.get(id - 1).copied().unwrap_or(0.0);
    let polygon_area = |p: &[[f64; 3]]| {
        let v: Vec<mesh_core::geometry::Vec3> = p
            .iter()
            .map(|&[x, y, z]| mesh_core::geometry::Vec3::new(x, y, z))
            .collect();
        let mut n = mesh_core::geometry::Vec3::ZERO;
        for i in 0..v.len() {
            n = n + (v[i] - v[0]).cross(v[(i + 1) % v.len()] - v[0]);
        }
        n.length() / 2.0
    };
    shells
        .iter()
        .enumerate()
        .map(|(k, (s, st, crack, sizes))| {
            let (front, back) = (stl_patches + 1 + 2 * k, stl_patches + 2 + 2 * k);
            let faces = |id: usize| mesh.boundary.iter().filter(|f| f.patch == id).count();
            json!({
                "name": s.name,
                "method": "scaffold_baffle_v1",
                "patches": {"front": {"id": front, "name": s.name},
                            "back": {"id": back, "name": format!("{}_back", s.name)}},
                "polygon_area": polygon_area(&s.polygon),
                "surface_area": st.area,
                "front_area": area(front),
                "back_area": area(back),
                "front_faces": faces(front),
                "back_faces": faces(back),
                "shell_triangles": st.triangles,
                "free_edge_length": st.free_edge_length,
                "wall_line_length": st.wall_line_length,
                "free_edge_ends": st.free_edge_ends,
                "min_triangle_angle_degrees": st.min_angle_degrees,
                "sizes": sizes.map(|z| json!({
                    "size": z.size,
                    "size_from": if z.size_set {"set"} else {"default: max_size or narrow width / 8"},
                    "edge_size": z.edge_size,
                    "edge_size_from": if z.edge_size_set {"set"} else {"default: size / 2"},
                })),
                "achieved": {
                    "shell_edge_min": st.edge_lengths[0],
                    "shell_edge_median": st.edge_lengths[1],
                    "shell_edge_max": st.edge_lengths[2],
                    "free_edge_piece_mean": (st.free_edge_pieces > 0)
                        .then_some(st.free_edge_length / st.free_edge_pieces as f64),
                    "wall_line_splits": st.wall_line_splits,
                    "free_edge_splits": st.free_edge_splits,
                },
                "scaffold_node_copies": crack.copies,
                "free_edge_nodes": crack.single_nodes,
            })
        })
        .collect()
}

/// Cut the shells into the finished mesh, in their order; the report entry
/// of each.
fn imprint_shells(
    mesh: &mut duct::DuctMesh,
    shells: &[ShellConfig],
) -> Result<Vec<Value>, EngineError> {
    let mut out = Vec::with_capacity(shells.len());
    for s in shells {
        let shell = duct::PlanarShell {
            name: s.name.clone(),
            polygon: s
                .polygon
                .iter()
                .map(|&[x, y, z]| mesh_core::geometry::Vec3::new(x, y, z))
                .collect(),
        };
        let st = duct::imprint_planar_shell(mesh, &shell)
            .map_err(|e| EngineError::new(ErrorCode::InvalidDomain, e))?;
        out.push(json!({
            "name": s.name,
            "patches": {"front": {"id": st.patches[0], "name": s.name},
                        "back": {"id": st.patches[1], "name": format!("{}_back", s.name)}},
            "polygon_area": st.polygon_area,
            "front_area": st.front_area,
            "back_area": st.back_area,
            "front_faces": st.front_faces,
            "back_faces": st.back_faces,
            "cut_cells": st.cut_cells,
            "through_cuts": st.through_cuts,
            "snapped_vertices": st.snapped_vertices,
            "doubled_vertices": st.doubled_vertices,
        }));
    }
    Ok(out)
}

/// Drop the [`duct::SLIP`] mark of the patches without layers from the
/// boundary faces and the measured areas of a built mesh with `n` patches.
fn unmark_slip(mesh: &mut duct::DuctMesh, n: usize) {
    for face in &mut mesh.boundary {
        face.patch = duct::patch_index(face.patch);
    }
    let areas = &mut mesh.measurements.areas;
    for i in duct::SLIP..areas.len() {
        areas[i - duct::SLIP] += areas[i];
    }
    areas.truncate(n.max(duct::WALL));
}

/// Name and role of every patch id, indexed by id - 1.
type Patches = Vec<(String, String)>;

/// The surface, per-facet patch ids and patch names of a checked STL and
/// patch map: 1 the inlet cap, 2 the outlet cap, 3 and up the patches that
/// grow wall layers ([`duct::is_wall`]). An inlet or outlet whose rim is
/// flush with the wall around it (every rim edge turns by less than the
/// feature angle) cannot contract in its plane; it grows layers like the
/// wall and keeps its name and role.
fn surface_tags(
    data: &[u8],
    patch_map: &PatchMap,
    no_layers: &[String],
) -> Result<(mesh_geometry::ClosedSurface, Vec<usize>, Patches), EngineError> {
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    let source_digest = crate::surface::source_digest(data)?;
    let (map_digest, facet_count) = match patch_map {
        PatchMap::Ports(p) => {
            require_schema(p.schema_version)?;
            (&p.source_sha256, p.facet_count)
        }
        PatchMap::Map(m) => (&m.source_sha256, m.facet_count),
    };
    if source_digest != *map_digest {
        return Err(invalid(
            "patch map or partition digest differs from input STL",
        ));
    }
    let (surface, _) =
        crate::surface::import_closed_at(data, patch_map.resolution(), Some(facet_count))?;
    if surface.facets().len() != facet_count {
        return Err(invalid("expected a matching facet count"));
    }
    let (mut patches, mut names) = match patch_map {
        PatchMap::Ports(p) => (port_tags(p, facet_count)?, duct::classic_patches()),
        PatchMap::Map(m) => map_tags(m, no_layers)?,
    };
    // STEP: every CAD face goes whole to the patch most of its facets
    // carry, so a port is exactly its face (card 2026-12-11)
    if let Some(step) = crate::step_input::read(data, patch_map.resolution())? {
        step.snap(&mut patches);
    }
    let geometry = SurfaceGeometry::new(&surface);
    let limit = default_feature_angle().to_radians();
    for cap in 1..duct::WALL {
        let mut rim = 0;
        let mut flush = true;
        for e in &geometry.edges {
            let [f, g] = e.facets;
            if (patches[f] == cap) != (patches[g] == cap) {
                rim += 1;
                flush &= e.angle < limit;
            }
        }
        if rim > 0 && flush {
            names.push(names[cap - 1].clone());
            let id = names.len();
            for p in patches.iter_mut().filter(|p| **p == cap) {
                *p = id;
            }
        }
    }
    if !patches.iter().any(|&p| duct::is_wall(p)) {
        return Err(invalid("expected a wall patch"));
    }
    Ok((surface, patches, names))
}

/// What `setup` may change; lengths in model units.
#[derive(Clone, Copy, Debug)]
pub struct SetupOptions {
    /// Multiplies every derived length; below 1 is finer.
    pub size_factor: f64,
    pub layers: Option<usize>,
    pub first_thickness: Option<f64>,
    pub growth: Option<f64>,
    /// List every inlet and outlet under `no_layers`, so the wall layers
    /// run straight into them. `None`: when the map has a symmetry patch or
    /// more than one inlet or outlet, which caps cannot take.
    pub openings_without_layers: Option<bool>,
    /// Layers of the opening slabs (default 3; 0 off), used when the
    /// openings have no wall layers.
    pub opening_layers: Option<usize>,
    /// Height of the slab layer at the opening (default: the opening's
    /// cell size).
    pub opening_thickness: Option<f64>,
    /// Growth of the slab layers from the opening (default 1).
    pub opening_growth: Option<f64>,
}

impl Default for SetupOptions {
    fn default() -> Self {
        Self {
            size_factor: 1.0,
            layers: None,
            first_thickness: None,
            growth: None,
            openings_without_layers: None,
            opening_layers: None,
            opening_thickness: None,
            opening_growth: None,
        }
    }
}

/// The smallest and the largest wall size [`setup`] takes for the length
/// `h` (the equivalent radius of the smallest opening times the level's
/// factor): h / 38.5 and h / 4.17.
pub fn wall_sizes(h: f64) -> (f64, f64) {
    (h / 38.5, h / 4.17)
}

/// The partition of a polyhedral duct for an STL and its patch map: a
/// scaffold built in Rust and wall layers, every length a fixed fraction of
/// the smaller port's equivalent radius r (the fractions of the Manifold
/// fixture, r = 25: chord tolerance r/500, wall sizes r/38 to r/4, rim size
/// r/29, first layer r/312, growth 1.4, three layers), times `size_factor`.
/// Returns the partition and r.
pub fn setup(
    data: &[u8],
    patch_map: &PatchMap,
    options: SetupOptions,
) -> Result<(Partition, f64), EngineError> {
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidArguments, s);
    let k = options.size_factor;
    if !k.is_finite() || k <= 0.0 {
        return Err(invalid("size_factor must be positive"));
    }
    let openings = opening_names(patch_map);
    let slip_openings = match options.openings_without_layers {
        Some(v) => v,
        None => needs_slip_openings(patch_map) || has_curved_or_ring_opening(data, patch_map)?,
    };
    let no_layers = if slip_openings { openings } else { Vec::new() };
    let (surface, patches, names) = surface_tags(data, patch_map, &no_layers)?;
    let scale = surface.bounds().extent().max_abs_component();
    // the openings: the inlet and outlet caps, flush openings or openings
    // without layers; one that borders m symmetry planes is 1 / 2^m of the
    // whole opening, which sets the size
    let mut areas = vec![0.; names.len()];
    for (f, &tag) in surface.facets().iter().zip(&patches) {
        areas[tag - 1] += f.normalized_area * scale * scale;
    }
    let mirrors = symmetry_planes_at(&surface, &patches, &names);
    let smallest = names
        .iter()
        .zip(&areas)
        .enumerate()
        .filter(|(_, ((_, role), a))| (role == "inlet" || role == "outlet") && **a > 0.)
        .map(|(i, (_, &a))| a * f64::from(1u32 << mirrors[i].min(3)))
        .fold(f64::INFINITY, f64::min);
    // Without an opening (a closed cavity) the length is 3 V / A, the
    // radius of a sphere and half the side of a cube: the same cells across
    // the domain as across a pipe of that radius.
    let r = if smallest.is_finite() {
        (smallest / std::f64::consts::PI).sqrt()
    } else {
        let area: f64 = areas.iter().sum();
        let volume = surface.volume();
        if !(area > 0.0 && volume > 0.0) {
            return Err(invalid(
                "setup sizes the mesh from the smallest opening or the domain's volume and area; both are zero",
            ));
        }
        3.0 * volume / area
    };
    let h = r * k;
    let layers = options.layers.unwrap_or(3);
    let first_thickness = options.first_thickness.unwrap_or(h / 312.5);
    let growth = options.growth.unwrap_or(1.4);
    if layers == 0
        || !(first_thickness.is_finite() && first_thickness > 0.0)
        || !(growth.is_finite() && growth > 0.0)
    {
        return Err(invalid(
            "layers, first_thickness and growth must be positive",
        ));
    }
    // The wall cannot follow the STL more closely than the STL's own facets
    // follow the shape they were made from.
    // A STEP file's wall is remeshed onto the exact faces: no facets.
    let facet_error = if crate::step_input::is_step(data) {
        0.0
    } else {
        stl_facet_error(&surface, &patches)
    };
    let tolerance = (h / 500.0).max(1.25 * facet_error);
    let round = |v: f64| {
        let digits = 10f64.powi(3 - v.abs().log10().ceil() as i32);
        (v * digits).round() / digits
    };
    let plan = Partition {
        shells: Vec::new(),
        zones: None,
        domains: None,
        schema_version: 1,
        source_sha256: crate::surface::source_digest(data)?,
        volume_scaffold: Some(ScaffoldConfig {
            build: ScaffoldBuild {
                tolerance: round(tolerance),
                min_size: round(wall_sizes(h).0),
                max_size: round(wall_sizes(h).1),
                rate: 0.4,
                rim_size: Some(round(h / 29.4)),
                feature_angle: default_feature_angle(),
                feature_lines: false,
                iterations: default_remesh_iterations(),
                thickness: Some(ThicknessBuild {
                    across: 1.0,
                    min_size: round(h / 154.0),
                    wedge_angle: default_wedge_angle(),
                }),
                grading: None,
                fixed_caps: false,
            },
            max_relative_geometry_error: 0.002,
            max_wall_deviation: Some(round(1.5 * tolerance)),
            core: CoreKind::default(),
            lloyd_iterations: None,
            wall_join: WallJoinKind::default(),
            hex_core: None,
            merge_cells_above: None,
            plain_layer_growth: false,
            keep_first_layers: 0,
            flat_wall_faces: false,
            tolerance_of: Default::default(),
        }),
        first_thickness: round(first_thickness),
        growth,
        layers,
        no_layers,
        layers_yield: Vec::new(),
        opening_layers: slip_openings.then(|| OpeningLayers {
            // the openings of a CAD part are flat faces or caps, and its
            // edges leave little room for layers along short nozzles
            layers: options
                .opening_layers
                .unwrap_or(if crate::step_input::is_step(data) {
                    0
                } else {
                    DEFAULT_OPENING_LAYERS
                }),
            thickness: options.opening_thickness,
            growth: options
                .opening_growth
                .unwrap_or_else(default_opening_growth),
            max_thickness_ratio: default_slab_thickness_ratio(),
            from_core: false,
            asked: Asked::default(),
            patches: BTreeMap::new(),
        }),
    };
    Ok((plan, r))
}

/// The inlet and outlet patch names of a map (none for a port file).
fn opening_names(patch_map: &PatchMap) -> Vec<String> {
    use crate::patches::PatchRole;
    match patch_map {
        PatchMap::Ports(_) => Vec::new(),
        PatchMap::Map(m) => m
            .patches
            .iter()
            .filter(|p| matches!(p.role, PatchRole::Inlet | PatchRole::Outlet))
            .map(|p| p.name.clone())
            .collect(),
    }
}

/// Whether a map needs its openings without layers: a symmetry patch, or
/// more than one inlet or outlet (caps take one of each and no symmetry).
fn needs_slip_openings(patch_map: &PatchMap) -> bool {
    use crate::patches::PatchRole;
    let PatchMap::Map(m) = patch_map else {
        return false;
    };
    let count = |r: PatchRole| m.patches.iter().filter(|p| p.role == r).count();
    count(PatchRole::Symmetry) > 0 || count(PatchRole::Inlet) > 1 || count(PatchRole::Outlet) > 1
}

/// The first patch without layers (not in `except`) with two adjacent
/// facets that turn against each other.
fn curved_slip_patch(
    surface: &mesh_geometry::ClosedSurface,
    patches: &[usize],
    except: &[usize],
) -> Option<usize> {
    let geometry = SurfaceGeometry::new(surface);
    geometry.edges.iter().find_map(|e| {
        let [f, g] = e.facets;
        let id = duct::patch_index(patches[f]);
        (duct::is_slip(patches[f])
            && patches[f] == patches[g]
            && !except.contains(&id)
            && surface.facets()[f]
                .plane
                .normal()
                .dot(surface.facets()[g].plane.normal())
                < 1.0 - 1e-6)
            .then_some(id)
    })
}

/// Whether an inlet or outlet of a map is not planar (a far-field dome) or
/// has a hole in it (the ring between a pipe and its core), which a cap
/// cannot take.
fn has_curved_or_ring_opening(data: &[u8], patch_map: &PatchMap) -> Result<bool, EngineError> {
    let (surface, patches, _) = surface_tags(data, patch_map, &[])?;
    let facets = surface.facets();
    for cap in 1..duct::WALL {
        let mut first: Option<mesh_core::geometry::Vec3> = None;
        // corners - edges + facets: 1 for a disc, 0 for a ring
        let (mut corners, mut edges) = (BTreeSet::new(), BTreeSet::new());
        let mut count = 0usize;
        for (f, &p) in facets.iter().zip(&patches) {
            if p != cap {
                continue;
            }
            count += 1;
            let t = f.triangle.vertices;
            corners.extend(t);
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                edges.insert((a.min(b), a.max(b)));
            }
            let n = f.plane.normal();
            match first {
                None => first = Some(n),
                Some(m) if m.dot(n) < 1.0 - 1e-6 => return Ok(true),
                Some(_) => {}
            }
        }
        if count > 0 && corners.len() + count != edges.len() + 1 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// For every patch id - 1: the number of distinct symmetry planes it
/// shares an edge with.
fn symmetry_planes_at(
    surface: &mesh_geometry::ClosedSurface,
    patches: &[usize],
    names: &Patches,
) -> Vec<u32> {
    let geometry = SurfaceGeometry::new(surface);
    let symmetry = |t: usize| names.get(t - 1).is_some_and(|(_, r)| r == "symmetry");
    let mut planes: Vec<Vec<mesh_core::geometry::Vec3>> = vec![Vec::new(); names.len()];
    for e in &geometry.edges {
        let [f, g] = e.facets;
        for (a, b) in [(f, g), (g, f)] {
            let (ta, tb) = (duct::patch_index(patches[a]), duct::patch_index(patches[b]));
            if ta != tb && symmetry(tb) && !symmetry(ta) {
                let n = surface.facets()[b].plane.normal();
                let list = &mut planes[ta - 1];
                if !list.iter().any(|m| m.dot(n) > 1. - 1e-6) {
                    list.push(n);
                }
            }
        }
    }
    planes.iter().map(|p| p.len() as u32).collect()
}

/// The chord error of the STL's own facets on its smooth walls: where two
/// wall facets meet at a turn β below the feature angle, facets of width w
/// across the edge cut the smooth wall they came from by about β·w/8 (the
/// sagitta of a chord of length w that turns by β). The value is the
/// length-weighted 99th percentile over these edges, so a few odd facets do
/// not set it.
pub fn stl_facet_error(surface: &mesh_geometry::ClosedSurface, patches: &[usize]) -> f64 {
    let g = SurfaceGeometry::new(surface);
    let limit = default_feature_angle().to_radians();
    let mut items: Vec<(f64, f64)> = Vec::new();
    for e in &g.edges {
        let [f, k] = e.facets;
        if duct::is_cap(patches[f])
            || duct::is_cap(patches[k])
            || e.angle >= limit
            || e.angle < 1e-3
        {
            continue;
        }
        let [a, b] = e.vertices;
        let length = (g.vertices[a] - g.vertices[b]).length();
        if length <= 0.0 {
            continue;
        }
        let width = (g.areas[f] + g.areas[k]) / length;
        items.push((e.angle * width / 8.0, length));
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0));
    let total: f64 = items.iter().map(|i| i.1).sum();
    let mut seen = 0.0;
    for (error, length) in items {
        seen += length;
        if seen >= 0.99 * total {
            return error;
        }
    }
    0.0
}

/// Patch ids (1 inlet, 2 outlet, 3 wall) of a port file.
fn port_tags(map: &PortFile, facet_count: usize) -> Result<Vec<usize>, EngineError> {
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    if map.default_patch.role != "wall" || map.default_patch.name != "walls" {
        return Err(invalid("expected a walls default patch"));
    }
    let mut patches = vec![3; facet_count];
    for port in &map.ports {
        let id = match (port.name.as_str(), port.role.as_str()) {
            ("inlet", "inlet") => 1,
            ("outlet", "outlet") => 2,
            _ => return Err(invalid("expected inlet and outlet roles")),
        };
        let [a, b] = port.facet_range;
        let range = patches
            .get_mut(a..b)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| invalid("invalid port range"))?;
        for tag in range {
            if *tag != 3 {
                return Err(invalid("overlapping ports"));
            }
            *tag = id;
        }
    }
    Ok(patches)
}

/// Patch ids and names of a patch map. An inlet or outlet listed under
/// `no_layers` grows no layers: the wall layers run straight into it (as
/// into a symmetry plane), so it gets an id of the wall range, 3 and up,
/// with its role. Any other inlet is the cap 1 and any other outlet the cap
/// 2, which contract in their planes (at most one of each). Wall and
/// symmetry patches get 3, 4, ... in map order (a symmetry plane is made a
/// patch without layers by the caller). Ids without a patch keep a
/// placeholder name.
fn map_tags(
    map: &crate::patches::PatchMap,
    no_layers: &[String],
) -> Result<(Vec<usize>, Patches), EngineError> {
    use crate::patches::PatchRole;
    let bad = |s: String| EngineError::new(ErrorCode::InvalidPatchMap, s);
    if map.format != crate::patches::PATCH_MAP_FORMAT
        || !crate::patches::known_version(&map.format_version)
        || map.facet_patch.len() != map.facet_count
    {
        return Err(bad(format!(
            "expected a {} {} map with one patch per facet",
            crate::patches::PATCH_MAP_FORMAT,
            crate::patches::PATCH_MAP_FORMAT_VERSION
        )));
    }
    let mut names = duct::classic_patches();
    names.truncate(duct::WALL - 1);
    let mut tag = Vec::with_capacity(map.patches.len());
    let (mut inlets, mut outlets) = (Vec::new(), Vec::new());
    for p in &map.patches {
        let opening = matches!(p.role, PatchRole::Inlet | PatchRole::Outlet);
        tag.push(match p.role {
            _ if opening && no_layers.contains(&p.name) => {
                let role = if p.role == PatchRole::Inlet { "inlet" } else { "outlet" };
                names.push((p.name.clone(), role.into()));
                names.len()
            }
            PatchRole::Inlet => {
                inlets.push(p.name.clone());
                names[0] = (p.name.clone(), "inlet".into());
                1
            }
            PatchRole::Outlet => {
                outlets.push(p.name.clone());
                names[1] = (p.name.clone(), "outlet".into());
                2
            }
            PatchRole::Wall => {
                names.push((p.name.clone(), "wall".into()));
                names.len()
            }
            PatchRole::Symmetry => {
                names.push((p.name.clone(), "symmetry".into()));
                names.len()
            }
            other => {
                let role = match other {
                    PatchRole::Interface => "interface",
                    PatchRole::Periodic => "periodic",
                    _ => "unspecified",
                };
                return Err(bad(format!(
                    "patch {} has the role {role}; a duct takes wall, inlet, outlet and symmetry patches. Set its role (in MurmelCraft, or with patch.set_role).",
                    p.name
                )));
            }
        });
    }
    for (role, list) in [("inlet", &inlets), ("outlet", &outlets)] {
        if list.len() > 1 {
            return Err(bad(format!(
                "a duct takes at most one {role} that contracts as a cap; {} are {role}s. List them under no_layers in the partition, so the wall layers run into each of them (kofl mesh does this).",
                list.join(", ")
            )));
        }
    }
    let ids = map
        .facet_patch
        .iter()
        .enumerate()
        .map(|(f, &p)| {
            tag.get(p).copied().ok_or_else(|| {
                bad(format!(
                    "facet {f} has patch index {p}; the map has {} patches",
                    tag.len()
                ))
            })
        })
        .collect::<Result<_, _>>()?;
    Ok((ids, names))
}

/// The number of cells `generate` builds (AG-15), counted from the inputs:
/// one polyhedron per scaffold node plus one (Voronoi core) or six (median
/// dual) prisms per wall triangle of the scaffold and layer. Inputs
/// `generate` refuses are refused here too.
pub fn cell_count(
    data: &[u8],
    patch_map: &PatchMap,
    plan: &Partition,
) -> Result<usize, EngineError> {
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    let (surface, patches, names) = prepare(data, patch_map, plan)?;
    if plan.hex_cut() {
        return crate::hex_cut::cell_count(data, (&surface, &patches, &names), plan);
    }
    let layers = plan.layers;
    if layers == 0 {
        return Err(invalid(
            "layer count, growth and thickness must be positive",
        ));
    }
    let Some(config) = &plan.volume_scaffold else {
        return Err(invalid(
            "the partition has no volume_scaffold; kofl mesh writes one from the settings",
        ));
    };
    let height = if plan.growth == 1.0 {
        plan.first_thickness * layers as f64
    } else {
        plan.first_thickness * (plan.growth.powi(layers as i32) - 1.) / (plan.growth - 1.)
    };
    let (scaffold, _, hex, _) = load_scaffold(
        &surface,
        &patches,
        config,
        height,
        &[],
        None,
        None,
        None,
        None,
    )?;
    let walls = scaffold
        .boundary
        .iter()
        .filter(|(_, p)| duct::is_wall(*p))
        .count();
    // median dual: one polygon prism per sector of a wall vertex and
    // layer, one cell per scaffold node (and per cube of a hex core);
    // Voronoi core: one wedge (or
    // split-cap polyhedron) per wall triangle and layer, one cell per
    // site (the scaffold nodes the tetrahedra use). Wall columns follow
    // the built core: two per wall triangle and layer bound the
    // fixtures from above (elbow 0.8, Manifold 2.1).
    let (per_wall, core) = match config.core {
        CoreKind::HexCut => return Err(invalid("mesher.core hex_cut has no scaffold")),
        CoreKind::MedianDual | CoreKind::HexCore => {
            let (triangles, patches): (Vec<[usize; 3]>, Vec<Option<usize>>) = scaffold
                .boundary
                .iter()
                .filter(|(_, p)| duct::is_wall(*p))
                .map(|&(t, p)| (t, Some(p)))
                .unzip();
            let sectors = duct::prism_sectors(&scaffold.points, &triangles, &patches);
            let prisms = (0..sectors.len()).filter(|&i| sectors[i] == i).count();
            let cubes = hex.as_ref().map_or(0, |c| c.cubes.len());
            return prisms
                .checked_mul(layers)
                .and_then(|v| v.checked_add(scaffold.points.len() + cubes))
                .ok_or_else(|| invalid("cell count overflow"));
        }
        CoreKind::Voronoi => {
            let mut used = vec![false; scaffold.points.len()];
            for t in &scaffold.tetrahedra {
                for &n in t {
                    used[n] = true;
                }
            }
            let per_wall = match config.wall_join {
                WallJoinKind::Columns => COLUMN_CELLS_PER_WALL,
                WallJoinKind::SplitCap => 1,
            };
            (per_wall, used.iter().filter(|&&u| u).count())
        }
    };
    walls
        .checked_mul(per_wall * layers)
        .and_then(|v| v.checked_add(core))
        .ok_or_else(|| invalid("cell count overflow"))
}

/// The exact faces the wall of a STEP file is remeshed onto.
#[derive(Clone, Copy)]
struct ExactWall<'a> {
    input: &'a crate::step_input::StepInput,
    /// The patch of every facet of the start mesh, as tags.
    patches: &'a [usize],
    /// The name and role of every patch, by its id less one.
    names: &'a [(String, String)],
    /// The openings that moved in to their slab's cut, by patch id: the
    /// surface to mesh has them inside the model.
    moved: &'a [usize],
    /// The volume and the patch areas of the exact faces.
    exact: &'a WallMeasures,
    /// The solids of an assembly that are swept (MD-24).
    swept: &'a [mesh_algorithms::assembly_sweep::SweepAsk],
    /// Out: those solids as the scaffold has them.
    planned: &'a std::cell::RefCell<crate::swept_cells::Plan>,
}

/// The volume a wall encloses and the area of each of its patches, by id.
#[derive(Clone, Debug, Default)]
struct WallMeasures {
    volume: f64,
    areas: std::collections::BTreeMap<usize, f64>,
    /// Of an assembly: the volume of every region.
    regions: Vec<f64>,
}

impl WallMeasures {
    fn of(
        vertices: &[mesh_core::geometry::Vec3],
        triangles: &[[usize; 3]],
        group: &[usize],
    ) -> Self {
        let mut out = Self::default();
        for (tri, &tag) in triangles.iter().zip(group) {
            let [a, b, c] = tri.map(|i| vertices[i]);
            let n = (b - a).cross(c - a);
            out.volume += a.dot(n) / 6.0;
            *out.areas.entry(duct::patch_index(tag)).or_insert(0.0) += 0.5 * n.length();
        }
        out
    }

    /// Those of the exact faces of a STEP file, whose start mesh has the
    /// patches `patches`.
    fn exact(input: &crate::step_input::StepInput, patches: &[usize]) -> Result<Self, EngineError> {
        let (m, regions) = input.exact_with_regions()?;
        let mut out = Self {
            volume: m.volume,
            regions,
            ..Self::default()
        };
        // a face inside an assembly has no triangle in the start mesh
        let mut outer = vec![false; m.areas.len()];
        for &f in &input.wall.face_of {
            outer[f] = true;
        }
        let by_face = input.face_patches(patches);
        for ((&tag, area), _) in (by_face.iter().zip(m.areas).zip(outer)).filter(|x| x.1) {
            *out.areas.entry(duct::patch_index(tag)).or_insert(0.0) += area;
        }
        Ok(out)
    }

    /// These, plus what `wall` misses of `source`. The patches `moved` keep
    /// their area.
    fn making_up(mut self, source: &Self, wall: &Self, moved: &[usize]) -> Self {
        self.volume += source.volume - wall.volume;
        for (patch, a) in (self.areas.iter_mut()).filter(|x| !moved.contains(x.0)) {
            let of = |m: &Self| m.areas.get(patch).copied().unwrap_or(0.0);
            *a += of(source) - of(wall);
        }
        self
    }

    /// The largest relative difference of the volume and a patch area of
    /// `wall` from these.
    fn miss(&self, wall: &Self) -> f64 {
        let mut miss = if self.volume != 0.0 {
            (wall.volume / self.volume - 1.0).abs()
        } else {
            0.0
        };
        for (patch, a) in &self.areas {
            if *a > 0.0 {
                let w = wall.areas.get(patch).copied().unwrap_or(0.0);
                miss = miss.max((w / a - 1.0).abs());
            }
        }
        miss
    }

    /// The relative difference of every measure of an assembly's `wall`
    /// from these, in an order that is the same for every wall: the patch
    /// areas, the volumes of the regions. The volume inside the outer
    /// boundary is the sum of the regions' and has no measure of its own:
    /// it is within the limit when every region is.
    fn misses(&self, wall: &Self) -> Vec<(Measure, f64)> {
        let of = |a: f64, w: f64| (w / a - 1.0).abs();
        let mut out = Vec::new();
        for (patch, a) in self.areas.iter().filter(|x| *x.1 > 0.0) {
            let w = wall.areas.get(patch).copied().unwrap_or(0.0);
            out.push((Measure::Area(*patch), of(*a, w)));
        }
        for (r, (a, w)) in self.regions.iter().zip(&wall.regions).enumerate() {
            if *a > 0.0 {
                out.push((Measure::Region(r), of(*a, *w)));
            }
        }
        out
    }
}

/// Whether a wall at a finer tolerance, with the misses `now`, shrank a
/// miss of the wall before it (`was`, in the same order) that was over
/// what it may be (`allowed`). A miss over it that did not shrink by a
/// twentieth goes into `stuck`: no finer tolerance mends it, so it asks
/// for no further wall.
fn finer_wall_gained(
    was: &[(Measure, f64)],
    now: &[(Measure, f64)],
    allowed: impl Fn(Measure) -> f64,
    stuck: &mut std::collections::BTreeSet<Measure>,
) -> bool {
    let mut gained = false;
    for ((part, old), (_, new)) in was.iter().zip(now) {
        if *old > allowed(*part) && !stuck.contains(part) {
            if *new > 0.95 * old {
                stuck.insert(*part);
            } else {
                gained = true;
            }
        }
    }
    gained
}

/// The share of the geometry limit that the surface mesh of an assembly
/// may miss the volume of a region or the area of a patch by, as its
/// cells will hold them: the finished mesh has them to a hundredth of
/// the limit. (With swept solids, whose prisms the forecast does not
/// know, to a thirtieth: such an assembly gets nine tenths.)
const FORECAST_ROOM: f64 = 0.99;

/// A surface mesh of an assembly that missed its measures, kept while a
/// finer one is tried.
struct TriedWall {
    wall: crate::step_input::JoinedWall,
    finer: crate::step_input::FinerWalls,
    misses: Vec<(Measure, f64)>,
}

/// The next chord tolerance below `tolerance`: divided by √2, to three
/// digits.
fn finer_tolerance(tolerance: f64) -> f64 {
    let v = tolerance / std::f64::consts::SQRT_2;
    let digits = 10f64.powi(3 - v.log10().ceil() as i32);
    (v * digits).round() / digits
}

/// The parts of the surface the measures in `asking` are made of get the
/// next finer tolerance (each once, whatever asks for it): the faces of a
/// region for its volume, the faces of a patch for its area. A part that
/// had none of its own starts from `set`.
fn tighten(finer: &mut crate::step_input::FinerWalls, asking: &[Measure], set: f64) {
    for m in asking {
        let t = match *m {
            Measure::Region(r) => finer.regions.entry(r).or_insert(set),
            Measure::Area(p) => finer.patches.entry(p).or_insert(set),
        };
        *t = finer_tolerance(*t);
    }
}

/// One of the measures a wall is held to ([`WallMeasures`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Measure {
    /// The area of a patch, by its id.
    Area(usize),
    /// The volume of a region of an assembly, by its number.
    Region(usize),
}

/// MD-14: every zone of an assembly holds the volume of its region in the
/// CAD model (`cad`, one per zone) within `limit`. The volume inside the
/// outer boundary does not say so: a pin in a block is an eighth of the
/// two, and what its round contact loses the block gains.
fn check_zone_volumes(
    zones: &[String],
    found: &[f64],
    cad: &[f64],
    limit: f64,
) -> Result<(), EngineError> {
    let worst = (zones.iter().zip(found).zip(cad))
        .filter(|x| *x.1 > 0.0)
        .map(|((name, v), c)| (name, v / c - 1.0))
        .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
    match worst {
        Some((name, error)) if error.abs() > limit => Err(EngineError::new(
            ErrorCode::InvalidDomain,
            format!(
                "the zone {name} differs from its volume in the CAD model by {:.3}% (limit {:.3}%); a finer level or a smaller advanced.tolerance in the settings helps",
                100. * error,
                100. * limit
            ),
        )),
        _ => Ok(()),
    }
}

/// The scaffold of a polyhedral run: the STL wall remeshed onto itself to
/// the chord tolerance of `build` and tetrahedralized in Rust. Returns the
/// scaffold, the build's statistics, the hex core (when asked) and the
/// surface of each shell built into it.
#[allow(clippy::type_complexity)]
#[allow(clippy::too_many_arguments)]
fn load_scaffold(
    surface: &mesh_geometry::ClosedSurface,
    patches: &[usize],
    spec: &ScaffoldConfig,
    layer_height: f64,
    shells: &[ShellConfig],
    zones: Option<(
        &crate::zones::ZonesConfig,
        &[mesh_algorithms::revolved_surface::RevolvedRegion],
    )>,
    stored: Option<&crate::features::StoredMarks>,
    step: Option<ExactWall<'_>>,
    whole: Option<WallMeasures>,
) -> Result<
    (
        duct::Scaffold,
        Value,
        Option<HexCore>,
        Vec<shell_surface::ShellSurfaceStats>,
    ),
    EngineError,
> {
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    let validated = |e: String| EngineError::new(ErrorCode::ValidationFailed, e);
    let b = &spec.build;
    let positive = |v: f64| v.is_finite() && v > 0.0;
    if !(positive(b.tolerance)
        && positive(b.min_size)
        && positive(b.max_size)
        && b.max_size >= b.min_size
        && positive(b.rate)
        && b.rim_size.is_none_or(positive)
        && b.feature_angle > 0.0
        && b.feature_angle < 180.0
        && b.iterations <= MAX_REMESH_ITERATIONS
        && b.thickness.is_none_or(|t| {
            positive(t.across)
                && positive(t.min_size)
                && t.min_size <= b.max_size
                && t.wedge_angle > 0.0
                && t.wedge_angle < 90.0
        }))
    {
        return Err(invalid("invalid scaffold build settings"));
    }
    let field = build_field(b, surface, shells, stored)?;
    let start = Instant::now();
    if !spec.tolerance_of.is_empty() && step.is_none_or(|x| x.input.joined.is_none()) {
        return Err(invalid(
            "advanced.tolerance_of is for STEP files with several bodies: the tolerance of one body is advanced.tolerance",
        ));
    }
    if let Some(x) = step.filter(|x| x.input.joined.is_some()) {
        return load_joined(
            JoinedInput {
                step: x.input,
                surface,
                patches,
                names: x.names,
            },
            spec,
            field.as_ref(),
            SweptTry {
                asks: x.swept,
                left: (x.input.joined.iter())
                    .flat_map(|j| j.held())
                    .map(|(body, why)| json!({"body": body, "swept": false, "why": why}))
                    .collect(),
                planned: x.planned,
            },
            start,
        );
    }
    let triangles: Vec<[usize; 3]> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices)
        .collect();
    let keep: Vec<bool> = patches.iter().map(|&p| duct::is_cap(p)).collect();
    // an opening a hair out of its plane (single-precision STL export) is
    // laid flat, so the layers can treat it as the plane it stands for
    let flat = flatten_caps(surface.vertices(), &triangles, patches);
    let stl_v = flat.as_deref().unwrap_or(surface.vertices());
    // the exact faces, patches and curves of a STEP file's wall
    let exact_wall = match step {
        Some(x) => {
            let by_face = x.input.face_patches(x.patches);
            let wall = x.input.wall_for(&by_face, b.min_size)?;
            Some((x, by_face, wall))
        }
        None => None,
    };
    let on_rim = |p: mesh_core::geometry::Vec3| {
        use mesh_algorithms::remesh::Closest;
        exact_wall
            .as_ref()
            .and_then(|(_, _, w)| w.curves.closest(p))
            .map_or(p, |(q, _)| q)
    };
    // HEAL-09: the smallest cell size in gaps is the smaller of the
    // settings' and the prepared file's; zones of the file lower it there
    let gap_sizes = GapMinSize::new(b, stored);
    let gap_sizing = b.thickness.map(|t| remesh::ThicknessSizing {
        // FE-06: a gap is resolved with at least 3 cells across
        across: if b.feature_lines || stored.is_some() {
            t.across.max(GAP_CELLS)
        } else {
            t.across
        },
        min_size: gap_sizes.smallest().min(t.min_size),
        // a wedge of exactly this angle (every 45 degree bevel of a CAD
        // part) is no gap: the facets of its cone turn a little to both
        // sides of it, and only some would count
        wedge_angle: if step.is_some() {
            (t.wedge_angle - WEDGE_SLACK).max(1.0).to_radians()
        } else {
            t.wedge_angle.to_radians()
        },
    });
    // the length the wall asks for in a gap or a thin wall at a point of
    // an opening's rim: the wall remesh cannot split the rim, so the caps
    // cut it as fine as the wall will be there
    let gap_at_rim = gap_sizing.map(|t| {
        use mesh_algorithms::sizing::surface::SurfaceGeometry;
        use mesh_algorithms::sizing::thickness::OrientedSet;
        let set = OrientedSet::new(&SurfaceGeometry::from_triangles(
            stl_v.to_vec(),
            triangles.clone(),
        ));
        let reach = b.max_size * t.across;
        move |p: mesh_core::geometry::Vec3, n: mesh_core::geometry::Vec3| {
            let gap = set.thickness(p, n, n * -1.0, t.wedge_angle, reach);
            let wall = set.thickness(p, n, n, t.wedge_angle, reach);
            match gap
                .unwrap_or(f64::INFINITY)
                .min(wall.unwrap_or(f64::INFINITY))
            {
                thin if thin.is_finite() => (thin / t.across).max(t.min_size),
                _ => f64::INFINITY,
            }
        }
    });
    // planar port caps meshed in their own plane at the rim size, so
    // a cap of a few large STL triangles does not force wall slivers
    let capped = match b.rim_size {
        Some(rim) if !b.fixed_caps => {
            let background = |x: mesh_core::geometry::Vec3| {
                field
                    .as_ref()
                    .map_or(b.max_size, |f| f.size(x).min(b.max_size))
            };
            let m = mesh_algorithms::cap_mesh::mesh_caps(
                stl_v,
                &triangles,
                &keep,
                patches,
                rim,
                b.rate,
                &background,
                step.is_some().then_some(&on_rim as _),
                gap_at_rim.as_ref().map(|g| g as _),
            )
            .map_err(|e| invalid(&e))?;
            if mesh_algorithms::trace_enabled() {
                let c = m.stats;
                eprintln!(
                    "kofl trace: caps meshed in their plane: {} caps ({} fine already, {} not planar), {} rim points ({} for gaps), {} inside points, {} triangles, smallest angle {:.1} deg",
                    c.caps,
                    c.fine,
                    c.not_planar,
                    c.rim_points,
                    c.gap_rim_points,
                    c.interior_points,
                    c.cap_triangles,
                    c.min_angle_degrees
                );
            }
            Some(m)
        }
        _ => None,
    };
    let (base_v, base_t, base_keep, base_group) = match &capped {
        Some(m) => (
            m.vertices.as_slice(),
            m.triangles.as_slice(),
            m.keep.as_slice(),
            m.group.as_slice(),
        ),
        None => (stl_v, triangles.as_slice(), keep.as_slice(), patches),
    };
    // the line where each shell meets the wall, cut into the STL so
    // the remeshed wall has edges along it (SHL-01)
    let polygons: Vec<Vec<mesh_core::geometry::Vec3>> = shells
        .iter()
        .map(|s| s.polygon.iter().map(|&p| vector(p)).collect())
        .collect();
    let named: Vec<(&str, &[mesh_core::geometry::Vec3])> = shells
        .iter()
        .zip(&polygons)
        .map(|(s, p)| (s.name.as_str(), p.as_slice()))
        .collect();
    let imprinted = if shells.is_empty() {
        None
    } else {
        Some(
            shell_surface::imprint(base_v, base_t, base_keep, base_group, &named)
                .map_err(|e| invalid(&e))?,
        )
    };
    let (source_v, source_t, source_keep, source_group, lines) = match &imprinted {
        Some(i) => (
            i.vertices.as_slice(),
            i.triangles.as_slice(),
            i.keep.as_slice(),
            i.group.as_slice(),
            i.lines.as_slice(),
        ),
        None => (base_v, base_t, base_keep, base_group, &[][..]),
    };
    // a wall that misses the STL's volume or a patch area by more
    // than the build's limit is remeshed with a tighter chord
    // tolerance; the volume mesh's own check stays the judge
    let mut tolerance = b.tolerance;
    let mut misses = Vec::new();
    let options = |tolerance: f64| remesh::RemeshOptions {
        tolerance,
        min_size: b.min_size,
        max_size: b.max_size,
        rate: b.rate,
        feature_angle: b.feature_angle.to_radians(),
        iterations: b.iterations,
        rim_size: b.rim_size,
        thickness: gap_sizing,
        complex: false,
    };
    // FE-03: only the lines proposed to keep are feature lines
    let kept_lines = if b.feature_lines || stored.is_some() {
        Some(
            feature_lines(
                source_v,
                source_t,
                source_keep,
                source_group,
                &options(tolerance),
                &gap_sizes,
                stored,
            )
            .map_err(validated)?,
        )
    } else {
        None
    };
    // STP-05: on a STEP file the wall follows the CAD edges between
    // patches and the kept sharp ones (matched in space on the source,
    // whose caps may be meshed in their plane), and every vertex is
    // projected onto the exact faces and those edges' curves
    let exact = match exact_wall {
        Some((x, by_face, wall)) => {
            let ExactWall { input, moved, .. } = x;
            let tol = ON_CURVE * input.size();
            let followed =
                mesh_algorithms::exact_source::edges_along(&wall.curves, source_v, source_t, tol);
            let relaxed = mesh_algorithms::exact_source::edges_along(
                &wall.relaxed_curves,
                source_v,
                source_t,
                tol,
            );
            let ids: Vec<usize> = by_face.iter().map(|&t| duct::patch_index(t)).collect();
            let moved = (!moved.is_empty()).then(|| {
                let (walls, curves) = input.walls_without(&wall, &ids, moved);
                moved_openings(walls, curves, source_v, source_t, source_group, moved)
            });
            Some((wall, followed, relaxed, moved))
        }
        None => None,
    };
    // what the wall is to enclose: the exact faces where they are the source
    let aim = match step {
        Some(x) if x.moved.is_empty() => x.exact.clone(),
        _ => whole.unwrap_or_else(|| WallMeasures::of(source_v, source_t, source_group)),
    };
    // the volume mesh is checked again, and its walls come out a little
    // different: the exact faces leave it that room
    let allowed = spec.max_relative_geometry_error * if step.is_some() { 0.9 } else { 1.0 };
    let wall = loop {
        let wall = match &exact {
            Some((_, followed, relaxed, Some(m))) => remesh::remesh_exact(
                source_v,
                source_t,
                source_keep,
                source_group,
                options(tolerance),
                field.as_ref(),
                lines,
                Some(followed.as_slice()),
                &[],
                Some(remesh::ExactSource {
                    surface: &mesh_algorithms::exact_source::MovedSurface(m),
                    lines: &mesh_algorithms::exact_source::MovedLines(m),
                    relaxed,
                    stretch: None,
                    tolerance: None,
                }),
            ),
            Some((w, followed, relaxed, None)) => remesh::remesh_exact(
                source_v,
                source_t,
                source_keep,
                source_group,
                options(tolerance),
                field.as_ref(),
                lines,
                Some(followed.as_slice()),
                &[],
                Some(remesh::ExactSource {
                    surface: &w.faces,
                    lines: &w.curves,
                    relaxed,
                    stretch: None,
                    tolerance: None,
                }),
            ),
            None => remesh::remesh_features(
                source_v,
                source_t,
                source_keep,
                source_group,
                options(tolerance),
                field.as_ref(),
                lines,
                kept_lines.as_ref().map(|k| k.edges.as_slice()),
                kept_lines.as_ref().map_or(&[], |k| k.rings.as_slice()),
            ),
        }
        .map_err(validated)?;
        let miss = aim.miss(&WallMeasures::of(
            &wall.vertices,
            &wall.triangles,
            &wall.group,
        ));
        if mesh_algorithms::trace_enabled() {
            eprintln!(
                "kofl trace: wall at tolerance {tolerance:.3e} misses its volume or a patch area by {:.3} % (allowed {:.3} %)",
                100.0 * miss,
                100.0 * allowed
            );
        }
        if miss <= allowed || misses.len() == WALL_TOLERANCE_RETRIES {
            break wall;
        }
        misses.push(miss);
        // three digits, as the settings write it, so a build from
        // the written settings remeshes with the same tolerance
        let v = tolerance / std::f64::consts::SQRT_2;
        let digits = 10f64.powi(3 - v.log10().ceil() as i32);
        tolerance = (v * digits).round() / digits;
    };
    let remesh_seconds = start.elapsed().as_secs_f64();
    if mesh_algorithms::trace_enabled() {
        let w = wall.stats;
        eprintln!(
            "kofl trace: wall remesh {remesh_seconds:.1} s, {} rounds: {} triangles, {} sharp-edge splits, {} merges, edges {:.3e} to {:.3e}, min gap {:.3e}, min wall {:.3e}, {} thickness pieces at the floor",
            w.rounds,
            wall.triangles.len(),
            w.feature_ball_splits,
            w.feature_ball_merges,
            w.min_edge,
            w.max_edge,
            w.min_gap,
            w.min_wall,
            w.thickness_clamped
        );
    }
    // a wall edge this short cannot be followed by the volume mesh:
    // stop here with the reason instead of in a recovery that grows
    // without bound (the elbow with two-triangle square ports did)
    let extent = (surface.bounds().max() - surface.bounds().min()).max_abs_component();
    if wall.stats.min_edge < WALL_EDGE_FLOOR * extent {
        return Err(EngineError::new(
            ErrorCode::ValidationFailed,
            format!(
                "the remeshed wall has edges down to {:.2e} (model size {extent:.3}, wall sizes {} to {}), far below what the volume mesh can follow; the remesh could not reconcile the wall with a fixed edge, often a port or patch edge much longer than the wall size. Check the ports and patches, or try another level.",
                wall.stats.min_edge, b.min_size, b.max_size
            ),
        ));
    }
    let mut tags: Vec<usize> = wall.group.clone();
    let mut vertices = wall.vertices.clone();
    let mut triangles = wall.triangles.clone();
    let hex_start = Instant::now();
    let core = if spec.core == CoreKind::HexCore {
        let c = spec.hex_core.unwrap_or(HexCoreConfig {
            size_factor: None,
            margin: None,
        });
        let defaults = hexcore::HexCoreOptions::default();
        let core = hexcore::build(
            &wall.vertices,
            &wall.triangles,
            b.max_size,
            b.rate,
            field.as_ref(),
            layer_height,
            hexcore::HexCoreOptions {
                size_factor: c.size_factor.unwrap_or(defaults.size_factor),
                margin: c.margin.unwrap_or(defaults.margin),
                ..defaults
            },
        )
        .map_err(validated)?;
        let offset = vertices.len();
        vertices.extend_from_slice(&core.shell_points);
        for t in &core.shell_triangles {
            triangles.push(t.map(|v| v + offset));
            tags.push(duct::HEX);
        }
        Some(core)
    } else {
        None
    };
    let hex_seconds = hex_start.elapsed().as_secs_f64();
    let hole = core
        .as_ref()
        .map(|c| move |x: mesh_core::geometry::Vec3| c.contains(x));
    // each shell meshed in its plane at the scaffold's spacing
    let line_edges: Vec<(usize, usize)> = wall.lines.iter().map(|&(e, _)| e).collect();
    let spacing = shell_surface::Spacing::new(
        &wall.vertices,
        &wall.triangles,
        &line_edges,
        b.rate,
        b.max_size,
        field.as_ref(),
    );
    let mut shell_triangles = Vec::new();
    let mut shell_stats = Vec::new();
    for (k, polygon) in polygons.iter().enumerate() {
        let line: Vec<(usize, usize)> = wall
            .lines
            .iter()
            .filter(|&&(_, l)| l == k)
            .map(|&(e, _)| e)
            .collect();
        let m = shell_surface::mesh_shell(
            polygon,
            &wall.vertices,
            &wall.triangles,
            &line,
            &|x| spacing.at(x),
            vertices.len(),
        )
        .map_err(|e| invalid(&format!("shell {:?}: {e}", shells[k].name)))?;
        vertices.extend(m.vertices);
        split_wall_edges(&mut triangles, &mut tags, &m.wall_splits)
            .map_err(|e| invalid(&format!("shell {:?}: {e}", shells[k].name)))?;
        shell_triangles.extend(m.triangles.into_iter().map(|t| (t, k)));
        shell_stats.push(m.stats);
    }
    // each rotor's interface, a surface of revolution at the same spacing,
    // meeting the wall in the wall's points on its circle (MD-02, MD-21)
    if let Some((cfg, regions)) = zones {
        for (k, (rotor, region)) in cfg.rotors.iter().zip(regions).enumerate() {
            let fail = |e: String| invalid(&format!("rotor zone {:?}: {e}", rotor.name));
            // a shaft through the zone's top: the interface stops at the shaft
            let (trimmed, moved) =
                crate::zones::trim_axis_ends(region, &wall.vertices, &wall.triangles, &wall.group)
                    .map_err(fail)?;
            let region = &trimmed;
            if mesh_algorithms::trace_enabled() {
                for (end, r) in &moved {
                    eprintln!(
                        "kofl trace: rotor interface {:?}: profile end {end} moved out from the axis to the patch edge at r = {r:.6e}",
                        rotor.name
                    );
                }
            }
            let mut rims: [Option<Vec<(usize, mesh_core::geometry::Vec3)>>; 2] = [None, None];
            for (end, r, z) in region.open_ends() {
                rims[end] = Some(
                    crate::zones::rim_points(
                        region,
                        r,
                        z,
                        &wall.vertices,
                        &wall.triangles,
                        &wall.group,
                    )
                    .map_err(fail)?,
                );
            }
            // the wall's own curvature rule: a chord of a circle of radius
            // r deviates by h^2 / (8 r), kept below the remesh tolerance
            let size = |x: mesh_core::geometry::Vec3| {
                let (r, _, _) = region.frame.cylindrical(x);
                let chord = (8.0 * r * tolerance).sqrt();
                rotor.size.unwrap_or_else(|| spacing.at(x)).min(if r > 0.0 {
                    chord
                } else {
                    f64::INFINITY
                })
            };
            let m = mesh_algorithms::revolved_surface::mesh_revolved(
                region,
                &size,
                [rims[0].as_deref(), rims[1].as_deref()],
                vertices.len(),
            )
            .map_err(fail)?;
            if mesh_algorithms::trace_enabled() {
                let st = m.stats;
                eprintln!(
                    "kofl trace: rotor interface {:?}: {} rings, {} triangles, {}..{} points per ring, edges {:.3e}..{:.3e}, area {:.6e} (exact {:.6e})",
                    rotor.name,
                    st.rings,
                    st.triangles,
                    st.ring_points[0],
                    st.ring_points[1],
                    st.edge_lengths[0],
                    st.edge_lengths[1],
                    st.area,
                    st.exact_area
                );
            }
            vertices.extend(m.vertices);
            shell_triangles.extend(m.triangles.into_iter().map(|t| (t, shells.len() + k)));
        }
    }
    let (mut scaffold, st) = scaffold_build::build_with_shells(
        &vertices,
        &triangles,
        &tags,
        &shell_triangles,
        scaffold_build::ScaffoldOptions {
            max_size: b.max_size,
            rate: b.rate,
            max_points: MAX_SCAFFOLD_POINTS,
            ..Default::default()
        },
        field.as_ref(),
        hole.as_ref()
            .map(|h| h as &dyn Fn(mesh_core::geometry::Vec3) -> bool),
    )
    .map_err(validated)?;
    // the wall corners of the cells go onto the exact faces of a STEP part
    // (not where an opening moved in: its cut is no CAD face)
    let wall_corners = match &exact {
        Some((w, _, _, None)) if !spec.flat_wall_faces && spec.core != CoreKind::Voronoi => {
            let on_faces: Vec<[usize; 3]> = scaffold
                .boundary
                .iter()
                .filter(|(_, tag)| duct::is_wall(*tag))
                .map(|(t, _)| *t)
                .collect();
            Some(lift_wall(&mut scaffold, &w.faces, &w.curves, &on_faces))
        }
        _ => None,
    };
    // FE-06: the layers on a narrow ring fill at most `RING_SHARE` of its
    // width, and grow back to their height along the wall
    let mut ring_limited = 0usize;
    if let Some(k) = kept_lines.as_ref().filter(|k| !k.rings.is_empty())
        && layer_height > 0.0
    {
        scaffold.layer_limit = ring_layer_limit(&k.rings, &scaffold.points, layer_height);
        let mut on_wall = vec![false; scaffold.points.len()];
        for (t, tag) in &scaffold.boundary {
            if duct::is_wall(*tag) {
                for &n in t {
                    on_wall[n] = true;
                }
            }
        }
        ring_limited = (0..scaffold.points.len())
            .filter(|&n| on_wall[n] && scaffold.layer_limit[n] < 1.0)
            .count();
    }
    let w = wall.stats;
    let hex_report = core.as_ref().map(|c| {
                json!({
                    "cubes": c.stats.cubes,
                    "cube_sizes": c.stats.sizes.iter().map(|(e, n)| json!({"edge": e, "count": n})).collect::<Vec<_>>(),
                    "removed_for_manifold_shell": c.stats.removed_for_manifold,
                    "shell_triangles": c.stats.shell_triangles,
                    "octree_seconds": hex_seconds,
                })
            });
    let mut report = json!({
            "hex_core": hex_report,
            "settings": b,
            "wall_triangles": tags.iter().filter(|&&t| duct::is_wall(t)).count(),
            "feature_edges": w.feature_edges,
            "feature_corners": w.corners,
            "wall_edge_range": [w.min_edge, w.max_edge],
            "deviation_splits": w.deviation_splits,
            "remesh_rounds": w.rounds,
            "short_edges": w.short_edges,
            "released_corners": w.released_corners,
            "sharp_edge_splits": w.feature_ball_splits,
            "min_gap": w.min_gap.is_finite().then_some(w.min_gap),
            "min_wall": w.min_wall.is_finite().then_some(w.min_wall),
            "thickness_clamped": w.thickness_clamped,
            "surface_points": st.surface_points,
            "recovery_points": st.recovery_points,
            "recovery_flips": st.recovery_flips,
            "flat_wall_tetrahedra": st.flat_wall_tetrahedra,
            "turned_inner_diagonals": st.turned_inner_diagonals,
            "interior_points": st.interior_points,
            "refused_points": st.refused,
            "encroached_points": st.encroached,
            "tetrahedra": st.tetrahedra,
            "remesh_seconds": remesh_seconds,
            "tetrahedralize_seconds": start.elapsed().as_secs_f64() - remesh_seconds,
    });
    if let Some(k) = &kept_lines {
        report["feature_lines"] = k.report.clone();
        report["feature_lines"]["layers_limited_at_rings"] = json!(ring_limited);
        // FE-10: the lines travel with the report to the run report, which
        // checks them against the mesh's boundary (taken out again before
        // report.json is written)
        report["feature_lines"]["line_points"] = crate::run_report::lines_to_json(&k.lines);
        report["feature_lines"]["line_follow"] = json!(2.0 * tolerance);
        report["feature_lines"]["line_reach"] = json!(b.max_size);
    }
    if let Some(c) = wall_corners {
        report["wall_corners"] = c;
    }
    if !misses.is_empty() {
        report["wall_tolerance"] = json!({
            "set": b.tolerance,
            "used": tolerance,
            "misses": misses,
            "limit": spec.max_relative_geometry_error,
            "why": format!(
                "the wall at tolerance {} missed the {} by {:.3}% (limit {:.3}%), so it was remeshed at tolerance {} (divided by √2 {})",
                b.tolerance,
                if step.is_some() { "CAD faces" } else { "STL" },
                100. * misses[0],
                100. * spec.max_relative_geometry_error,
                tolerance,
                if misses.len() > 1 { "twice" } else { "once" }
            ),
        });
    }
    Ok((scaffold, report, core, shell_stats))
}

/// The assembly [`load_joined`] meshes.
#[derive(Clone, Copy)]
struct JoinedInput<'a> {
    step: &'a crate::step_input::StepInput,
    /// Its start mesh, with the patch of every facet as tags.
    surface: &'a mesh_geometry::ClosedSurface,
    patches: &'a [usize],
    /// The name and role of every patch, by its id less one.
    names: &'a [(String, String)],
}

/// The swept solids of one try of [`load_joined`].
struct SweptTry<'a> {
    /// The solids to sweep.
    asks: &'a [mesh_algorithms::assembly_sweep::SweepAsk],
    /// The solids asked for that are not swept, as rows of the report.
    left: Vec<Value>,
    /// Out: the swept solids as the scaffold has them.
    planned: &'a std::cell::RefCell<crate::swept_cells::Plan>,
}

/// The scaffold of a STEP assembly (MD-10, MD-21): the one surface mesh of
/// its joined bodies is the boundary (its outer faces) and the inner
/// surfaces (the faces between two regions), each meshed once on its exact
/// CAD face. No wall is remeshed from the start mesh.
fn load_joined(
    input: JoinedInput<'_>,
    spec: &ScaffoldConfig,
    field: Option<&mesh_algorithms::sizing::SizeField>,
    sweep: SweptTry,
    start: Instant,
) -> Result<
    (
        duct::Scaffold,
        Value,
        Option<HexCore>,
        Vec<shell_surface::ShellSurfaceStats>,
    ),
    EngineError,
> {
    let SweptTry {
        asks: swept,
        left: released,
        planned: planned_out,
    } = sweep;
    let JoinedInput {
        step: x,
        surface,
        patches,
        names,
    } = input;
    let invalid = |s: &str| EngineError::new(ErrorCode::InvalidDomain, s);
    let validated = |e: String| EngineError::new(ErrorCode::ValidationFailed, e);
    let b = &spec.build;
    if spec.core != CoreKind::MedianDual {
        return Err(invalid(
            "a STEP file with several bodies needs the median dual core (mesher.core median_dual)",
        ));
    }
    let by_face = x.face_patches(patches);
    let options = |tolerance: f64| remesh::RemeshOptions {
        tolerance,
        min_size: b.min_size,
        max_size: b.max_size,
        rate: b.rate,
        feature_angle: b.feature_angle.to_radians(),
        iterations: b.iterations,
        rim_size: None,
        thickness: None,
        complex: true,
    };
    // a patch of the outer boundary that misses the area of its exact
    // faces by more than the build's limit is meshed again with a
    // tighter chord tolerance on its faces, and so are the faces of a
    // region whose cells will miss its volume by more; the other faces
    // keep their triangles
    let aim = WallMeasures::exact(x, patches)?;
    // the volume mesh is checked again; the areas and volumes judged
    // here are the ones its cells will hold, so they need next to no
    // room, unless solids are swept
    let room = if swept.is_empty() { FORECAST_ROOM } else { 0.9 };
    let allowed = room * spec.max_relative_geometry_error;
    let tolerance = b.tolerance;
    let tags: BTreeSet<usize> = by_face.iter().map(|&t| duct::patch_index(t)).collect();
    let patch_name = |id: usize| {
        id.checked_sub(1)
            .and_then(|i| names.get(i))
            .map(|n| n.0.as_str())
    };
    let zone_names: Vec<&str> = (x.joined.iter())
        .flat_map(|j| j.regions.iter().map(|r| r.name.as_str()))
        .collect();
    // what the settings ask for by name: such a zone or patch keeps its
    // tolerance whatever it misses, so that a build from the settings a
    // build wrote gives the same surface mesh
    let mut finer = crate::step_input::FinerWalls::default();
    let mut stuck: BTreeSet<Measure> = Default::default();
    for (name, &t) in &spec.tolerance_of {
        let zone = zone_names.iter().position(|n| n == name);
        let patch = tags
            .iter()
            .copied()
            .find(|&id| patch_name(id) == Some(name));
        if zone.is_none() && patch.is_none() {
            let patches: Vec<&str> = tags.iter().filter_map(|&id| patch_name(id)).collect();
            return Err(invalid(&format!(
                "advanced.tolerance_of names {name}, which is no zone ({}) and no patch ({}) of this model",
                zone_names.join(", "),
                patches.join(", ")
            )));
        }
        finer.regions.extend(zone.map(|r| (r, t)));
        finer.patches.extend(patch.map(|p| (p, t)));
        stuck.extend(zone.map(Measure::Region));
        stuck.extend(patch.map(Measure::Area));
    }
    let mut misses = Vec::new();
    let mut first_miss: Option<Measure> = None;
    let mut before: Option<TriedWall> = None;
    let wall = loop {
        let Some(wall) = x.joined_wall(&by_face, options(tolerance), &finer, field, swept)? else {
            return Err(invalid("the STEP file is no assembly"));
        };
        // what the cells will hold: the forecast of the patch areas and
        // of the volumes of the regions (with flat wall faces, what the
        // triangles hold)
        let flat = WallMeasures::of(&wall.vertices, &wall.hull, &wall.tags);
        let found = if spec.flat_wall_faces {
            WallMeasures {
                regions: wall.flat_volumes.clone(),
                ..flat.clone()
            }
        } else {
            WallMeasures {
                regions: wall.volumes.clone(),
                areas: wall.areas.clone(),
                ..flat.clone()
            }
        };
        let parts = aim.misses(&found);
        if mesh_algorithms::trace_enabled() {
            let miss = parts.iter().map(|x| x.1).fold(0.0, f64::max);
            eprintln!(
                "kofl trace: joined wall at tolerance {tolerance:.3e} (finer: regions {:?}, patches {:?}; {} boundary and {} inner triangles) misses a patch area or the volume of a region by {:.3} % at most",
                finer.regions,
                finer.patches,
                wall.hull.len(),
                wall.inner.len(),
                100.0 * miss
            );
            for (part, miss) in parts.iter().filter(|x| x.1 > allowed) {
                eprintln!(
                    "kofl trace:   {part:?} misses by {:.3} % (allowed {:.3} %)",
                    100.0 * miss,
                    100.0 * allowed
                );
            }
            for (id, a) in &aim.areas {
                eprintln!(
                    "kofl trace:   patch {}: exact {a:.6e}, flat {:+.3} %, cells {:+.3} %",
                    patch_name(*id).unwrap_or("?"),
                    100.0 * (flat.areas.get(id).copied().unwrap_or(0.0) / a - 1.0),
                    100.0 * (found.areas.get(id).copied().unwrap_or(0.0) / a - 1.0)
                );
            }
            for (r, (a, w)) in aim.regions.iter().zip(&found.regions).enumerate() {
                eprintln!(
                    "kofl trace:   region {}: volume {w:.6e}, exact {a:.6e}, {:+.3} %",
                    x.joined.as_ref().map_or("", |j| j.regions[r].name.as_str()),
                    100.0 * (w / a - 1.0)
                );
            }
        }
        // a miss that a finer tolerance does not shrink is no chord error
        // of the wall (the rim of a round cap keeps its points where its
        // chords are within the tolerance already): it is left out from
        // here on, and where nothing over the limit shrank the wall
        // before stands
        if let Some(last) = before.take()
            && !finer_wall_gained(&last.misses, &parts, |_| allowed, &mut stuck)
        {
            misses.pop();
            finer = last.finer;
            break last.wall;
        }
        // the measures over what they may miss, the furthest first: the
        // parts of the surface they are made of are meshed finer, the
        // rest keeps its triangles
        let over = |x: &(Measure, f64)| x.1 / allowed;
        let mut asking: Vec<(Measure, f64)> = (parts.iter())
            .filter(|x| !stuck.contains(&x.0) && over(x) > 1.0)
            .copied()
            .collect();
        asking.sort_by(|a, b| over(b).total_cmp(&over(a)));
        let Some(worst) = asking.first().copied() else {
            break wall;
        };
        if misses.len() == WALL_TOLERANCE_RETRIES {
            break wall;
        }
        misses.push(worst.1);
        first_miss.get_or_insert(worst.0);
        before = Some(TriedWall {
            wall,
            finer: finer.clone(),
            misses: parts,
        });
        let asking: Vec<Measure> = asking.iter().map(|x| x.0).collect();
        tighten(&mut finer, &asking, tolerance);
    };
    let remesh_seconds = start.elapsed().as_secs_f64();
    let w = wall.stats;
    if mesh_algorithms::trace_enabled() {
        eprintln!(
            "kofl trace: surface of the joined bodies {remesh_seconds:.1} s, {} rounds: {} boundary and {} inner triangles, edges {:.3e} to {:.3e}",
            w.rounds,
            wall.hull.len(),
            wall.inner.len(),
            w.min_edge,
            w.max_edge,
        );
    }
    let extent = (surface.bounds().max() - surface.bounds().min()).max_abs_component();
    if w.min_edge < WALL_EDGE_FLOOR * extent {
        return Err(validated(format!(
            "the surface mesh of the joined bodies has edges down to {:.2e} (model size {extent:.3}, sizes {} to {}), far below what the volume mesh can follow",
            w.min_edge, b.min_size, b.max_size
        )));
    }
    // MD-24: the swept solids, which the scaffold keeps as sweeps
    let asked: Vec<(usize, usize)> = (x.joined.iter())
        .flat_map(|j| {
            (swept.iter().zip(&wall.swept))
                .enumerate()
                .filter_map(move |(i, (ask, built))| {
                    let region = j.region_of(mesh_geometry::assembly::Side::Body(ask.body))?;
                    built.is_ok().then_some((i, region))
                })
        })
        .collect();
    let mirrors: Vec<scaffold_build::Mirror> = (asked.iter())
        .filter_map(|&(i, _)| wall.swept[i].as_ref().ok())
        .map(|s| scaffold_build::Mirror {
            start: s.master_triangles.clone(),
            far: s.far.clone(),
            columns: s.columns.clone(),
            rim: s.rim.clone(),
            layers: s.layers,
        })
        .collect();
    let (mut scaffold, st, mirrored) = scaffold_build::build_with_mirrors(
        &wall.vertices,
        &wall.hull,
        &wall.tags,
        scaffold_build::Inner {
            shells: &wall.inner,
            mirrors: &mirrors,
        },
        scaffold_build::ScaffoldOptions {
            max_size: b.max_size,
            rate: b.rate,
            max_points: MAX_SCAFFOLD_POINTS,
            ..Default::default()
        },
        field,
        None,
    )
    .map_err(validated)?;
    scaffold.region_points.clone_from(&wall.alone);
    // One the scaffold could not keep is built again without its sweep.
    let mut plan = crate::swept_cells::Plan::default();
    let mut kept_sizes: std::collections::BTreeMap<usize, (usize, usize)> = Default::default();
    if let Some(j) = x.joined.as_ref().filter(|_| !swept.is_empty()) {
        let solids: Vec<(usize, &scaffold_build::Mirrored)> = (asked.iter().zip(&mirrored))
            .map(|(&(_, region), m)| (region, m))
            .collect();
        let planned = crate::swept_cells::plan(&scaffold, &j.pairs, &solids);
        let changed = (planned.iter().zip(&asked))
            .find_map(|(p, &(i, _))| p.as_ref().err().map(|why| (i, why.clone())));
        if let Some((i, why)) = changed {
            let mut fewer = swept.to_vec();
            let ask = fewer.remove(i);
            let mut released = released;
            released.push(json!({
                "body": x.brep.bodies.get(ask.body).map_or("?", |b| b.name.as_str()),
                "swept": false,
                "why": format!("{why}, so it is filled with polyhedral cells"),
            }));
            return load_joined(
                input,
                spec,
                field,
                SweptTry {
                    asks: &fewer,
                    left: released,
                    planned: planned_out,
                },
                start,
            );
        }
        for (p, &(i, _)) in planned.iter().zip(&asked) {
            if let Ok(p) = p {
                kept_sizes.insert(i, (p.start.len(), p.strips.len() / p.layers.max(1)));
            }
        }
        plan.solids = planned.into_iter().flatten().collect();
        let regions: std::collections::HashSet<usize> =
            plan.solids.iter().map(|s| s.region).collect();
        plan.between = (j.pairs.iter().enumerate())
            .filter(|(_, (a, b))| regions.contains(a) && regions.contains(b))
            .map(|(k, _)| k)
            .collect();
    }
    // the wall corners of the cells go onto the exact faces: every
    // triangle of the surface mesh, outside and inside, lies on one
    let wall_corners = (!spec.flat_wall_faces).then(|| {
        let on_faces: Vec<[usize; 3]> = scaffold
            .boundary
            .iter()
            .chain(&scaffold.shells)
            .map(|(t, _)| *t)
            .collect();
        lift_wall(
            &mut scaffold,
            &wall.exact.faces,
            &wall.exact.curves,
            &on_faces,
        )
    });
    let mut report = json!({
        "settings": b,
        "wall_triangles": wall.tags.iter().filter(|&&t| duct::is_wall(t)).count(),
        "inner_triangles": wall.inner.len(),
        "feature_edges": w.feature_edges,
        "feature_corners": w.corners,
        "wall_edge_range": [w.min_edge, w.max_edge],
        "deviation_splits": w.deviation_splits,
        "remesh_rounds": w.rounds,
        "short_edges": w.short_edges,
        "surface_points": st.surface_points,
        "recovery_points": st.recovery_points,
        "recovery_flips": st.recovery_flips,
        "flat_wall_tetrahedra": st.flat_wall_tetrahedra,
        "turned_inner_diagonals": st.turned_inner_diagonals,
        "mirrored_splits": st.mirrored_splits,
        "mirrored_flips": st.mirrored_flips,
        "turned_ties": st.turned_ties,
        "interior_points": st.interior_points,
        "refused_points": st.refused,
        "encroached_points": st.encroached,
        "tetrahedra": st.tetrahedra,
        "remesh_seconds": remesh_seconds,
        "tetrahedralize_seconds": start.elapsed().as_secs_f64() - remesh_seconds,
    });
    if let Some(c) = wall_corners {
        report["wall_corners"] = c;
    }
    if !plan.solids.is_empty() {
        crate::swept_cells::straighten_strips(&mut scaffold, &plan.solids);
        plan.points = scaffold.points.clone();
        plan.edges = scaffold.lift.edges.clone();
        plan.faces = scaffold.lift.faces.clone();
    }
    *planned_out.borrow_mut() = plan;
    if !swept.is_empty() || !released.is_empty() {
        let name = |b: usize| x.brep.bodies.get(b).map_or("?", |b| b.name.as_str());
        let mut rows: Vec<Value> = (swept.iter().zip(&wall.swept))
            .enumerate()
            .map(|(i, (ask, built))| match built {
                Ok(s) => {
                    let mut row = json!({
                        "body": name(ask.body),
                        "swept": true,
                        "layers": s.layers,
                        "from": if s.master == 0 { "start" } else { "far" },
                        "start_triangles": kept_sizes.get(&i).map_or(s.master_triangles.len(), |k| k.0),
                        "rim_edges": kept_sizes.get(&i).map_or(s.rim.len(), |k| k.1),
                        "neighbour_points_moved": s.moved,
                        "neighbour_triangles_fanned": s.fanned,
                        "neighbour_edges_flipped": s.flipped,
                    });
                    if let Some(Some([along, round])) = wall.start_edges.get(i) {
                        row["start_edges"] = json!({"along_axis": along, "round_axis": round});
                    }
                    row
                }
                Err(why) => json!({"body": name(ask.body), "swept": false, "why": why}),
            })
            .collect();
        rows.extend(released);
        report["swept_surfaces"] = json!(rows);
    }
    if !misses.is_empty() {
        // the zones and patches with a tolerance of their own, by name
        let by_name: std::collections::BTreeMap<&str, f64> = (finer.regions.iter())
            .filter_map(|(&r, &t)| Some((*zone_names.get(r)?, t)))
            .chain((finer.patches.iter()).filter_map(|(&p, &t)| Some((patch_name(p)?, t))))
            .fold(Default::default(), |mut all, (name, t)| {
                let had = all.entry(name).or_insert(t);
                *had = had.min(t);
                all
            });
        let (who, what) = match first_miss {
            Some(Measure::Region(r)) => (
                format!("the zone {}", zone_names.get(r).unwrap_or(&"?")),
                "would miss the volume of its body in the STEP file",
            ),
            Some(Measure::Area(p)) => (
                format!("the patch {}", patch_name(p).unwrap_or("?")),
                "would miss the area of its faces in the STEP file",
            ),
            None => ("the surface".into(), "missed the STEP file"),
        };
        let mut parts: Vec<&str> = by_name.keys().copied().collect();
        let more = parts.len().saturating_sub(4);
        parts.truncate(4);
        let smallest = finer.smallest().unwrap_or(tolerance);
        report["wall_tolerance"] = json!({
            "set": tolerance,
            "used": smallest,
            "finer": by_name,
            "misses": misses,
            "limit": spec.max_relative_geometry_error,
            "why": format!(
                "{who} at tolerance {tolerance} {what} by {:.3}% (limit {:.3}%, of which the surface mesh may use {:.3}%), so the faces of {}{} were meshed again, down to tolerance {smallest} (divided by √2 {}); all other faces keep {tolerance}",
                100. * misses[0],
                100. * spec.max_relative_geometry_error,
                100. * allowed,
                parts.join(", "),
                if more > 0 { format!(" and {more} more") } else { String::new() },
                if misses.len() > 1 { "twice" } else { "once" }
            ),
        });
    }
    Ok((scaffold, report, None, Vec::new()))
}

use crate::step_input::END_ON_CURVE;

/// Give `scaffold` the moves of its wall corners onto the exact `faces`
/// and `curves` ([`duct::WallLift`]) for `triangles`, its surface
/// triangles that lie on them. Returns the report entry.
fn lift_wall(
    scaffold: &mut duct::Scaffold,
    faces: &mesh_algorithms::exact_source::ExactFaces,
    curves: &mesh_algorithms::exact_source::ExactCurves,
    triangles: &[[usize; 3]],
) -> Value {
    let start = Instant::now();
    let (lift, st) = mesh_algorithms::exact_source::wall_lift(
        faces,
        curves,
        &scaffold.points,
        triangles,
        END_ON_CURVE,
    );
    scaffold.lift = lift;
    if mesh_algorithms::trace_enabled() {
        eprintln!(
            "kofl trace: wall corners onto the exact faces: {} of {} move ({} onto edge curves, {} kept as too far), largest {:.3e}, mean {:.3e}, {:.1} s",
            st.moved,
            st.corners,
            st.on_curves,
            st.kept,
            st.largest,
            st.mean,
            start.elapsed().as_secs_f64()
        );
    }
    json!({
        "on": "the exact faces and edge curves of the STEP file",
        "corners": st.corners,
        "moved": st.moved,
        "moved_onto_edge_curves": st.on_curves,
        "kept_too_far": st.kept,
        "largest_move": st.largest,
        "mean_move": st.mean,
        "seconds": start.elapsed().as_secs_f64(),
    })
}

/// Split the wall triangles at the wall-line edges a shell split: each
/// triangle on such an edge becomes a fan from its third corner through
/// the new points (in order from the edge's first vertex). The points lie
/// on the edges, so the wall keeps its shape.
fn split_wall_edges(
    triangles: &mut Vec<[usize; 3]>,
    tags: &mut Vec<usize>,
    splits: &[((usize, usize), Vec<usize>)],
) -> Result<(), String> {
    if splits.is_empty() {
        return Ok(());
    }
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut on: std::collections::HashMap<(usize, usize), Vec<usize>> =
        std::collections::HashMap::new();
    for ((a, b), _) in splits {
        on.insert(key(*a, *b), Vec::new());
    }
    for (f, t) in triangles.iter().enumerate() {
        for i in 0..3 {
            if let Some(list) = on.get_mut(&key(t[i], t[(i + 1) % 3])) {
                list.push(f);
            }
        }
    }
    for ((a, b), points) in splits {
        let faces = on[&key(*a, *b)].clone();
        if faces.len() != 2 {
            return Err(format!(
                "a split wall-line edge has {} wall triangles, not two",
                faces.len()
            ));
        }
        for f in faces {
            let t = triangles[f];
            let Some(i) = (0..3).find(|&i| key(t[i], t[(i + 1) % 3]) == key(*a, *b)) else {
                return Err("a split wall-line edge was split twice".into());
            };
            let (u, w, apex) = (t[i], t[(i + 1) % 3], t[(i + 2) % 3]);
            let mut chain = vec![u];
            if u == *a {
                chain.extend(points.iter().copied());
            } else {
                chain.extend(points.iter().rev().copied());
            }
            chain.push(w);
            triangles[f] = [chain[0], chain[1], apex];
            let mut pieces = vec![f];
            for pair in chain[1..].windows(2) {
                pieces.push(triangles.len());
                triangles.push([pair[0], pair[1], apex]);
                tags.push(tags[f]);
            }
            // another split edge of the same triangle (at a corner of the
            // line) now lies on one of the pieces
            for &g in &pieces[1..] {
                let tg = triangles[g];
                for i in 0..3 {
                    if let Some(list) = on.get_mut(&key(tg[i], tg[(i + 1) % 3])) {
                        for h in list.iter_mut() {
                            if *h == f {
                                *h = g;
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// Largest distance from its plane, relative to its size, up to which an
/// opening is laid flat instead of refused.
const CAP_FLATTEN: f64 = 1e-4;

/// The vertices with every opening that is a hair out of plane (more than
/// the layers accept, less than [`CAP_FLATTEN`] of its size) projected onto
/// its mean plane; `None` when no opening needs it.
fn flatten_caps(
    vertices: &[mesh_core::geometry::Vec3],
    triangles: &[[usize; 3]],
    patches: &[usize],
) -> Option<Vec<mesh_core::geometry::Vec3>> {
    use mesh_core::geometry::Vec3;
    let mut caps: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for (t, &p) in patches.iter().enumerate() {
        if duct::is_cap(p) {
            caps.entry(p).or_default().push(t);
        }
    }
    let mut out: Option<Vec<Vec3>> = None;
    for facets in caps.values() {
        let mut normal = Vec3::ZERO;
        let mut centre = Vec3::ZERO;
        let mut area = 0.0;
        for &t in facets {
            let [a, b, c] = triangles[t].map(|v| vertices[v]);
            let n = (b - a).cross(c - a);
            normal = normal + n;
            centre = centre + (a + b + c) * (n.length() / 3.0);
            area += n.length();
        }
        if area <= 0.0 || normal.length() <= 0.0 {
            continue;
        }
        let normal = normal / normal.length();
        let centre = centre / area;
        let mut off: f64 = 0.0;
        let mut size: f64 = 0.0;
        for &t in facets {
            for v in triangles[t] {
                let r = vertices[v] - centre;
                off = off.max(r.dot(normal).abs());
                size = size.max(r.length());
            }
        }
        if off == 0.0 || off > CAP_FLATTEN * size {
            continue;
        }
        let moved = out.get_or_insert_with(|| vertices.to_vec());
        for &t in facets {
            for v in triangles[t] {
                let r = vertices[v] - centre;
                moved[v] = vertices[v] - normal * r.dot(normal);
            }
        }
    }
    out
}

/// The size field of a built scaffold: the grading's datum objects and
/// regions and each shell's own sizes (its polygon and free edges, see
/// [`ShellConfig::sizes`]); `None` when neither asks for anything.
fn build_field(
    b: &ScaffoldBuild,
    surface: &mesh_geometry::ClosedSurface,
    shells: &[ShellConfig],
    stored: Option<&crate::features::StoredMarks>,
) -> Result<Option<mesh_algorithms::sizing::SizeField>, EngineError> {
    use mesh_algorithms::sizing::{
        Frame, Shape, SizeField, SizeSource, SourceKind, surface::WeightedSet,
    };
    let grading = b.grading.as_ref().map(|g| g.field(b)).transpose()?;
    let resolved = stored.map_or(&[][..], |m| m.resolved.as_slice());
    if shells.is_empty() && resolved.is_empty() {
        return Ok(grading);
    }
    let invalid = |m: String| EngineError::new(ErrorCode::InvalidArguments, m);
    let (lo, hi) = (surface.bounds().min(), surface.bounds().max());
    let triangles: Vec<[usize; 3]> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices)
        .collect();
    let mut min_size = grading.as_ref().map_or(b.min_size, |g| g.min_size());
    let mut sources: Vec<SizeSource> = grading
        .as_ref()
        .map(|g| g.sources().to_vec())
        .unwrap_or_default();
    for s in shells {
        let sizes = s.sizes(b, lo, hi)?;
        if sizes.size >= b.max_size && sizes.edge_size >= b.max_size {
            continue;
        }
        let polygon: Vec<mesh_core::geometry::Vec3> =
            s.polygon.iter().map(|&p| vector(p)).collect();
        let items = shell_surface::size_items(
            &polygon,
            sizes.size,
            sizes.edge_size,
            surface.vertices(),
            &triangles,
        )
        .map_err(|e| invalid(format!("shell {}: {e}", s.name)))?;
        let set = WeightedSet::new(items);
        let size = set.smallest().unwrap_or(b.max_size);
        min_size = min_size.min(size);
        sources.push(SizeSource {
            name: format!("shell:{}", s.name),
            kind: SourceKind::Shell,
            shape: Shape::Weighted(std::sync::Arc::new(set)),
            frame: Frame::GLOBAL,
            size,
            distance: 0.0,
            growth: None,
        });
    }
    // HEAL-09: a thin gap or wall a person set to resolve with their own
    // cell size gets it over the box of its walls
    for (k, r) in resolved.iter().enumerate() {
        let size = r.cell_size.min(b.max_size);
        min_size = min_size.min(size);
        sources.push(SizeSource {
            name: format!("small feature by hand {}", k + 1),
            kind: SourceKind::Datum,
            shape: Shape::Box {
                min: vector(r.lo),
                max: vector(r.hi),
            },
            frame: Frame::GLOBAL,
            size,
            distance: size,
            growth: None,
        });
    }
    if sources.is_empty() {
        return Ok(None);
    }
    SizeField::new(sources, min_size, b.max_size, 1.0 + b.rate)
        .map(Some)
        .map_err(|e| EngineError::new(ErrorCode::InvalidSizeField, format!("{e:?}")))
}

/// The largest sampled distance from the scaffold wall to the STL wall and
/// from the STL wall to the scaffold wall (each facet at its centroid,
/// edge midpoints and three interior points).
fn wall_deviation(
    surface: &mesh_geometry::ClosedSurface,
    patches: &[usize],
    scaffold: &duct::Scaffold,
) -> [f64; 2] {
    use mesh_algorithms::sizing::surface::Primitive;
    let stl: Vec<[mesh_core::geometry::Vec3; 3]> = surface
        .facets()
        .iter()
        .zip(patches)
        .filter(|(_, p)| !duct::is_cap(**p))
        .map(|(f, _)| f.triangle.vertices.map(|v| surface.vertices()[v]))
        .collect();
    let wall: Vec<[mesh_core::geometry::Vec3; 3]> = scaffold
        .boundary
        .iter()
        .filter(|(_, p)| !duct::is_cap(*p) && !duct::is_hex(*p))
        .map(|(t, _)| t.map(|v| scaffold.points[v]))
        .collect();
    let one_way = |from: &[[mesh_core::geometry::Vec3; 3]],
                   to: &[[mesh_core::geometry::Vec3; 3]]| {
        let set = remesh::ClosestSet::new(to.iter().map(|&t| Primitive::Triangle(t)).collect());
        from.iter()
            .flat_map(|&t| remesh::samples(t))
            .map(|x| set.closest(x).map_or(f64::INFINITY, |(_, d)| d))
            .fold(0.0, f64::max)
    };
    [one_way(&wall, &stl), one_way(&stl, &wall)]
}

/// The exact faces of every patch of a STEP file and the curves its wall
/// follows, without the rims of the openings `openings` (patch ids).
fn rails(
    x: ExactWall<'_>,
    openings: &[usize],
    cell: f64,
) -> Result<mesh_algorithms::exact_source::Rails, EngineError> {
    let by_face = x.input.face_patches(x.patches);
    let wall = x.input.wall_for(&by_face, cell)?;
    let ids: Vec<usize> = by_face.iter().map(|&t| duct::patch_index(t)).collect();
    let mut faces = std::collections::HashMap::new();
    for &id in &ids {
        faces
            .entry(id)
            .or_insert_with(|| x.input.faces_of(|f| ids[f] == id));
    }
    let (_, curves) = x.input.walls_without(&wall, &ids, openings);
    Ok(mesh_algorithms::exact_source::Rails {
        faces,
        curves,
        tol: ON_CURVE * x.input.size(),
    })
}

/// A point this close to a curve of a STEP file lies on it, as a part of
/// the model's size.
const ON_CURVE: f64 = 1e-7;

/// The openings of `moved` (patch ids) in a surface whose slabs took them in,
/// with the walls they stand on.
fn moved_openings(
    walls: mesh_algorithms::exact_source::ExactFaces,
    curves: mesh_algorithms::exact_source::ExactCurves,
    vertices: &[mesh_core::geometry::Vec3],
    triangles: &[[usize; 3]],
    group: &[usize],
    moved: &[usize],
) -> mesh_algorithms::exact_source::MovedOpenings {
    use mesh_algorithms::sizing::surface::Primitive;
    let of = |f: usize| duct::patch_index(group[f]);
    let mut ahead = std::collections::HashMap::new();
    for (f, t) in triangles.iter().enumerate() {
        for i in 0..3 {
            ahead.insert((t[i], t[(i + 1) % 3]), f);
        }
    }
    let mut openings = Vec::new();
    let mut rims = Vec::new();
    for (f, t) in triangles
        .iter()
        .enumerate()
        .filter(|(f, _)| moved.contains(&of(*f)))
    {
        openings.push(Primitive::Triangle(t.map(|v| vertices[v])));
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            if ahead.get(&(b, a)).is_some_and(|&g| of(g) != of(f)) {
                rims.push(Primitive::Segment([vertices[a], vertices[b]]));
            }
        }
    }
    mesh_algorithms::exact_source::MovedOpenings {
        walls,
        openings: remesh::ClosestSet::new(openings),
        curves,
        rims: remesh::ClosestSet::new(rims),
    }
}

/// The largest sampled distance from the scaffold's walls to the exact faces
/// where the openings `moved` have left them.
fn to_exact_walls(
    step: &crate::step_input::StepInput,
    scaffold: &duct::Scaffold,
    moved: &[usize],
) -> f64 {
    use mesh_algorithms::remesh::Closest;
    scaffold
        .boundary
        .iter()
        .filter(|(_, p)| !duct::is_hex(*p) && !moved.contains(&duct::patch_index(*p)))
        .flat_map(|(t, _)| remesh::samples(t.map(|v| scaffold.points[v])))
        .map(|x| step.wall.faces.closest(x).map_or(f64::INFINITY, |(_, d)| d))
        .fold(0.0, f64::max)
}

/// [`wall_deviation`] of a STEP file's wall: from the scaffold wall to
/// the exact faces, and from points sampled on the exact faces to the
/// scaffold wall (caps included: they are CAD faces too).
fn exact_wall_deviation(
    step: &crate::step_input::StepInput,
    scaffold: &duct::Scaffold,
) -> [f64; 2] {
    use mesh_algorithms::remesh::Closest;
    use mesh_algorithms::sizing::surface::Primitive;
    let wall: Vec<[mesh_core::geometry::Vec3; 3]> = scaffold
        .boundary
        .iter()
        .filter(|(_, p)| !duct::is_hex(*p))
        .map(|(t, _)| t.map(|v| scaffold.points[v]))
        .collect();
    let to_faces = wall
        .iter()
        .flat_map(|&t| remesh::samples(t))
        .map(|x| step.wall.faces.closest(x).map_or(f64::INFINITY, |(_, d)| d))
        .fold(0.0, f64::max);
    let set = remesh::ClosestSet::new(wall.iter().map(|&t| Primitive::Triangle(t)).collect());
    let to_wall = crate::step_input::face_samples(step)
        .into_iter()
        .map(|x| set.closest(x).map_or(f64::INFINITY, |(_, d)| d))
        .fold(0.0, f64::max);
    [to_faces, to_wall]
}

/// The `layer_growth` of the report (BL-12): how the wall layers grew and
/// how skewed the faces between their cells are.
fn growth_json(g: &duct::LayerGrowth, faces: &duct::LayerFaces) -> serde_json::Value {
    let angles = |a: &duct::Angles| {
        json!({
            "faces": a.count(),
            "mean": a.mean(),
            "p99": a.p99(),
            "worst": a.worst,
            "above_70": a.from(70),
        })
    };
    json!({
        "method": if g.smooth { "smooth_field_v1" } else { "wall_normals_v1" },
        "wall_vertices": g.vertices,
        "squeezed": g.squeezed,
        "sliding": g.sliding,
        "mean_share": g.mean_share,
        "least_share": g.least_share,
        "kept_first": g.kept_first,
        "first_thinner": g.first_thinner,
        "least_first_share": g.least_first_share,
        "largest_step": g.largest_step,
        "non_orthogonality": {"beside": angles(&faces.beside), "over": angles(&faces.over)},
    })
}

fn keeps_none(n: &usize) -> bool {
    *n == 0
}

fn voronoi_json(v: &duct::VoronoiStats) -> Value {
    let mut out = json!({
        "sites": v.sites,
        "core_cells": v.core_cells,
        "split_sites": v.split_sites,
        "empty_sites": v.empty_sites,
        "pieces": v.pieces,
        "lloyd_iterations": v.lloyd_iterations,
        "last_relative_shift": v.last_relative_shift,
        "merged_core_faces": v.merged_core_faces,
        "wall_join": match v.wall_join {
            duct::WallJoin::Columns => "columns",
            duct::WallJoin::SplitCap => "split_cap",
        },
    });
    let extra = json!({
        "reentrant_splits": v.reentrant_splits,
        "torn_contacts": v.torn_contacts,
        "wall_seeds": v.wall_seeds,
        "seed_flips": v.seed_flips,
        "unseeded_wall_triangles": v.unseeded_wall_triangles,
        "reassigned_pieces": v.reassigned_pieces,
        "detached_pieces": v.detached_pieces,
        "added_sites": v.added_sites,
        "merged_slivers": v.merged_slivers,
        "retries": v.retries,
        "whole_wall_triangles": v.whole_wall_triangles,
        "split_wall_triangles": v.split_wall_triangles,
        "layer_pieces": v.layer_pieces,
        "layer_columns": v.layer_columns,
        "merged_column_units": v.merged_column_units,
        "split_columns": v.split_columns,
        "absorbed_columns": v.absorbed_columns,
        "collapsed_pieces": v.collapsed_pieces,
        "welded_vertices": v.welded_vertices,
        "merged_films": v.merged_films,
        "turned_wall_rings": v.turned_wall_rings,
        "merged_wall_rings": v.merged_wall_rings,
    });
    if let (Some(o), Value::Object(e)) = (out.as_object_mut(), extra) {
        o.extend(e);
    }
    out
}

/// GRD-08 for the duct path: per grading source, the core cells (no layer cell)
/// whose centroid lies in its zone (within its distance; inside a region)
/// where it sets the size, and their achieved cbrt(volume); with the median
/// of the other core cells for contrast.
fn grading_evidence(field: &mesh_algorithms::sizing::SizeField, mesh: &duct::DuctMesh) -> Value {
    let Ok(h) = mesh_io::duct::handoff(mesh) else {
        return json!({"error": "the mesh has no hand-off form; sizes not measured"});
    };
    let cells = h.cell_volumes();
    let core: Vec<(f64, mesh_core::geometry::Vec3)> = if cells.len() == mesh.cells.len() {
        cells
            .into_iter()
            .zip(&mesh.cells)
            .filter(|(_, c)| c.layer == 0)
            .map(|(m, _)| m)
            .collect()
    } else {
        cells
    };
    let quantiles = |mut v: Vec<f64>| {
        if v.is_empty() {
            return Value::Null;
        }
        v.sort_by(f64::total_cmp);
        let q = |p: f64| v[((v.len() - 1) as f64 * p).round() as usize];
        json!({"min": v[0], "p10": q(0.1), "median": q(0.5), "p90": q(0.9), "max": v[v.len() - 1]})
    };
    let mut claimed = vec![false; core.len()];
    let sources: Vec<Value> = field
        .sources()
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let mut sizes = Vec::new();
            for (k, &(v, c)) in core.iter().enumerate() {
                let near = field.source_distance(i, c) <= s.distance;
                let governs = field.source_size(i, c) <= field.size(c) * (1.0 + 1e-9);
                if near && governs {
                    sizes.push(v.max(0.0).cbrt());
                    claimed[k] = true;
                }
            }
            json!({
                "name": s.name, "kind": s.kind.name(), "target_size": s.size,
                "cells": sizes.len(), "achieved": quantiles(sizes),
            })
        })
        .collect();
    let others = core
        .iter()
        .zip(&claimed)
        .filter(|(_, c)| !**c)
        .map(|(&(v, _), _)| v.max(0.0).cbrt())
        .collect();
    json!({
        "method": "datum_region_size_field_on_scaffold_v1",
        "size_measure": "cbrt(cell volume), core cells only",
        "sources": sources,
        "other_core_cells": quantiles(others),
    })
}

impl Partition {
    /// The grading sources of the build, by name (GRD-08).
    pub fn grading(&self) -> Option<&Grading> {
        self.volume_scaffold
            .as_ref()
            .map(|s| &s.build)
            .and_then(|b| b.grading.as_ref())
    }

    /// Add the zero-thickness shell `shell` (SHL-01), checked as
    /// [`check_shell`] checks it.
    pub fn add_shell(&mut self, shell: ShellConfig) -> Result<(), EngineError> {
        check_shell(&self.shells, &shell)?;
        self.shells.push(shell);
        Ok(())
    }

    /// Each shell with the sizes a build would use (the defaults filled in
    /// when the partition has a Rust-built scaffold; `lo`, `hi` bound the
    /// STL).
    pub fn shell_sizes(
        &self,
        lo: mesh_core::geometry::Vec3,
        hi: mesh_core::geometry::Vec3,
    ) -> Result<Vec<Option<ShellSizes>>, EngineError> {
        let build = self.volume_scaffold.as_ref().map(|s| &s.build);
        self.shells
            .iter()
            .map(|s| build.map(|b| s.sizes(b, lo, hi)).transpose())
            .collect()
    }

    /// The shells as `shell.list` shows them: name, sides, polygon and its
    /// area, and the sizes; with the partition's STL (`stl`) the default
    /// sizes are filled in as a build would choose them.
    pub fn shell_listing(&self, stl: Option<&[u8]>) -> Result<Value, EngineError> {
        let sizes = match stl {
            Some(data) => {
                let (surface, digest) = crate::surface::import_closed(data, None)?;
                if digest != self.source_sha256 {
                    return Err(EngineError::new(
                        ErrorCode::InvalidDomain,
                        "the STL or surface file differs from the partition's source",
                    ));
                }
                self.shell_sizes(surface.bounds().min(), surface.bounds().max())?
            }
            None => vec![None; self.shells.len()],
        };
        Ok(list_shells(&self.shells, sizes))
    }
}

/// The share of the layer height that each point may take beside narrow
/// rings (FE-06): `RING_SHARE` of the ring's width at its lines, growing back
/// at `RING_GROWTH` per length up to the full height (1).
fn ring_layer_limit(
    rings: &[([mesh_core::geometry::Vec3; 2], f64)],
    points: &[mesh_core::geometry::Vec3],
    layer_height: f64,
) -> Vec<f64> {
    use mesh_algorithms::sizing::surface::{Primitive, Weighted, WeightedSet};
    let set = WeightedSet::new(
        rings
            .iter()
            .map(|&(segment, width)| Weighted {
                primitive: Primitive::Segment(segment),
                size: RING_SHARE * width,
                reach: 0.0,
            })
            .collect(),
    );
    points
        .iter()
        .map(|&p| set.envelope(p, RING_GROWTH, 0.0, layer_height) / layer_height)
        .collect()
}

#[cfg(test)]
mod ring_taper_tests {
    use super::*;
    use mesh_core::geometry::Vec3;

    #[test]
    fn layers_taper_to_a_few_percent_of_the_ring_width_at_its_lines() {
        let ring = ([Vec3::new(0.0, 0.0, 0.0), Vec3::new(10.0, 0.0, 0.0)], 0.5);
        let points = [
            Vec3::new(5.0, 0.0, 0.0),
            Vec3::new(5.0, 1.0, 0.0),
            Vec3::new(5.0, 20.0, 0.0),
        ];
        let limit = ring_layer_limit(&[ring], &points, 1.0);
        assert!((limit[0] - 0.025).abs() < 1e-9, "{limit:?}");
        assert!(limit[1] > limit[0] && limit[1] < 1.0, "{limit:?}");
        assert!((limit[2] - 1.0).abs() < 1e-9, "{limit:?}");
    }
}

#[cfg(test)]
mod gap_min_size_tests {
    use super::*;

    /// HEAL-07, HEAL-09: the smaller of the settings' and the file's
    /// smallest gap cell wins, a zone lowers it where it lies, and a
    /// difference is named in the report.
    #[test]
    fn the_smaller_smallest_size_wins_and_zones_lower_it_locally() {
        let b: ScaffoldBuild = serde_json::from_value(json!({
            "tolerance": 0.01, "min_size": 0.01, "max_size": 1.0, "rate": 0.3,
            "thickness": {"across": 3.0, "min_size": 0.09}
        }))
        .unwrap();
        let none = GapMinSize::new(&b, None);
        assert_eq!(none.used, 0.09);
        assert!(none.report().get("warning").is_none());
        let marks = crate::features::StoredMarks {
            min_size: Some(0.05),
            min_size_zones: vec![mesh_features::SizeZone {
                shape: mesh_features::ZoneShape::Ball {
                    centre: [0.0; 3],
                    radius: 1.0,
                },
                min_size: 0.02,
            }],
            ..Default::default()
        };
        let g = GapMinSize::new(&b, Some(&marks));
        assert_eq!(g.used, 0.05);
        assert_eq!(g.smallest(), 0.02);
        assert_eq!(g.at([0.5, 0.0, 0.0]), 0.02);
        assert_eq!(g.at([5.0, 0.0, 0.0]), 0.05);
        assert!(g.report()["warning"].as_str().unwrap().contains("0.05"));
        let larger = crate::features::StoredMarks {
            min_size: Some(0.2),
            ..Default::default()
        };
        assert_eq!(GapMinSize::new(&b, Some(&larger)).used, 0.09);
    }
}

#[cfg(test)]
mod zone_volume_tests {
    use super::*;

    /// Invariant (MD-14): a zone whose cells miss the volume of its body
    /// by more than the limit is refused by name with the difference, the
    /// worst zone first; a zone within the limit and a zone without a
    /// body (CAD volume 0) pass. Breaks when the check takes the volumes
    /// of all zones together (a pin loses what its block gains) or the
    /// absolute difference. The tests on whole assemblies pass through
    /// this check and never see it refuse.
    #[test]
    fn a_zone_off_its_cad_volume_is_refused_by_name() {
        let zones: Vec<String> = ["block", "pin", "gap"].map(String::from).to_vec();
        let cad = [10.0, 1.0, 0.0];
        assert!(check_zone_volumes(&zones, &[10.004, 0.9985, 0.3], &cad, 2e-3).is_ok());
        let e = check_zone_volumes(&zones, &[10.004, 0.996, 0.3], &cad, 2e-3).unwrap_err();
        assert!(
            e.message
                .starts_with("the zone pin differs from its volume in the CAD model by -0.400%"),
            "{}",
            e.message
        );
        assert!(e.message.contains("(limit 0.200%)"), "{}", e.message);
        // together the two hold their volume
        assert!((10.004f64 + 0.996 - 11.0).abs() < 1e-12);
    }

    /// Invariant (MD-14): a measure that asks tightens the tolerance of
    /// its own part of the surface, one step of √2 from where that part
    /// stands, and nothing else: a zone and a patch that ask at the first
    /// surface go from the tolerance of all to 0.707 of it, the zone that
    /// asks again goes on to half, and the patch stays. Breaks when a
    /// second ask starts again from the tolerance of all (the pin would
    /// never get below 0.707), or when every part in the table is
    /// tightened with the one that asks. The builds that try twice (the
    /// pin, the valve) show the end of it, not the steps.
    #[test]
    fn what_asks_gets_the_next_finer_tolerance_and_nothing_else_does() {
        let mut finer = crate::step_input::FinerWalls::default();
        assert_eq!(finer.smallest(), None);
        tighten(&mut finer, &[Measure::Region(1), Measure::Area(4)], 4.41e-5);
        assert_eq!(finer.regions, [(1, 3.12e-5)].into());
        assert_eq!(finer.patches, [(4, 3.12e-5)].into());
        tighten(&mut finer, &[Measure::Region(1)], 4.41e-5);
        assert_eq!(finer.regions, [(1, 2.21e-5)].into());
        assert_eq!(finer.patches, [(4, 3.12e-5)].into());
        assert_eq!(finer.smallest(), Some(2.21e-5));
    }

    /// Invariant: the surface of an assembly is meshed finer as long as
    /// that shrinks a miss over its allowance, whatever else stands
    /// still: the area of a small round cap that keeps its rim points at
    /// any tolerance does not stop the finer wall that a zone's volume
    /// asks for, and does not ask for one alone. Breaks when the largest
    /// miss of all decides (the cap's, which never shrinks: the first
    /// wall stood and the zone stayed off), or when a miss that cannot
    /// shrink is tried at every tolerance. No fixture has both a cap that
    /// stands still and a zone over its allowance.
    #[test]
    fn a_miss_that_stands_still_neither_stops_nor_asks_for_a_finer_wall() {
        let allowed = |m: Measure| {
            if matches!(m, Measure::Region(_)) {
                2e-3
            } else {
                1.8e-3
            }
        };
        let was = [
            (Measure::Area(1), 1e-4),
            (Measure::Area(2), 5.5e-3),
            (Measure::Region(1), 3.7e-3),
        ];
        let shrank = [
            (Measure::Area(1), 1e-4),
            (Measure::Area(2), 5.5e-3),
            (Measure::Region(1), 2.1e-3),
        ];
        let mut stuck = std::collections::BTreeSet::new();
        assert!(finer_wall_gained(&was, &shrank, allowed, &mut stuck));
        assert_eq!(stuck.into_iter().collect::<Vec<_>>(), [Measure::Area(2)]);
        // the cap alone: nothing gained, the wall before stands
        let mut stuck = std::collections::BTreeSet::new();
        let cap = [(Measure::Area(2), 5.5e-3), (Measure::Region(1), 1.5e-3)];
        assert!(!finer_wall_gained(&cap, &cap, allowed, &mut stuck));
        // and once it is known to stand still, a later wall is judged by
        // the rest
        let later = [(Measure::Area(2), 5.5e-3), (Measure::Region(1), 2.5e-3)];
        let after = [(Measure::Area(2), 5.5e-3), (Measure::Region(1), 2.45e-3)];
        assert!(!finer_wall_gained(&later, &after, allowed, &mut stuck));
        assert_eq!(stuck.len(), 2);
    }
}
